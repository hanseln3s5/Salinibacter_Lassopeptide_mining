#!/usr/bin/env python3
"""
11_tabla_bgcs.py - Catalogo unificado de clusteres biosinteticos.

Reune en UNA tabla todo lo necesario para priorizar y para la memoria:
  - identificacion: genoma, cepa, region, contig, coordenadas, longitud
  - clase de producto predicha por antiSMASH (lassopeptide, terpene, NRPS, ...)
  - contig_edge: ¿la region toca el borde de un contig? Este campo es decisivo:
    un BGC en el borde esta probablemente truncado, y BGC Atlas advierte que los
    clusteres "sin familia" suelen ser fragmentos, no quimica nueva. Afirmar
    novedad sobre un cluster de borde es el error mas comun en este tipo de
    trabajos, asi que la columna se arrastra hasta el final del analisis.
  - mejor coincidencia de KnownClusterBlast/MIBiG y su porcentaje de similitud
    -> base cuantitativa para la novedad
  - familia de clusteres (GCF) asignada por BiG-SCAPE y si su familia contiene
    alguna referencia de MIBiG
  - genes del operon RiPP detectados por anotacion (precursor, peptidasa B,
    ciclasa C, transportador D) -> integridad del operon
  - concordancia con DeepBGC (deteccion ortogonal)

Uso:
  python 11_tabla_bgcs.py --antismash results/04_antismash \
      --bigscape results/05_bigscape/salida \
      --deepbgc results/04b_deepbgc/deepbgc_todos.tsv \
      --metadata results/tables/tabla_S2_taxonomia_ani.tsv \
      --out results/06_priorizacion/catalogo_bgcs.tsv \
      --resumen results/tables/tabla_S4_resumen_bgcs.tsv
"""

import argparse
import csv
import glob
import json
import os
import re
import sys
from collections import Counter, defaultdict

# Palabras clave con las que se reconoce cada pieza del operon de un lassopeptido
# en los productos de la anotacion (Prokka/antiSMASH). Se busca de forma laxa
# porque la nomenclatura varia (mcjB/C/D, lasB/C/D, peptidasa C39, etc.).
PATRONES_OPERON = {
    "precursor": r"lasso.*precursor|precursor.*peptide|propeptide",
    "peptidasa_B": r"transglutaminase|peptidase.*C39|cysteine.*peptidase|mcjB|lasB",
    "ciclasa_C": r"asparagine synth|lasso.*cyclase|mcjC|lasC|ATP-grasp",
    "transportador_D": r"ABC transporter|mcjD|lasD|efflux",
    "RRE": r"RiPP recognition|RRE|PqqD",
    "isopeptidasa": r"isopeptidase",
}


# Subcarpetas de results/04_antismash que no corresponden a un genoma
DIRS_NO_GENOMA = {"regiones_gbk", "json"}

def leer_regiones_gbk(dir_antismash):
    """Extrae la informacion de cada region a partir de los .gbk de antiSMASH.

    Se usa el GenBank de region (no el JSON) como fuente principal porque su
    formato es estable entre versiones de antiSMASH y contiene las qualifiers
    'product' y 'contig_edge' que necesitamos.
    """
    try:
        from Bio import SeqIO
    except ImportError:
        sys.exit("[ERROR] Se necesita Biopython. Ejecutalo en un entorno que lo tenga "
                 "(p. ej. micromamba run -n lassoml python ...)")

    regiones = []
    patrones = {k: re.compile(v, re.I) for k, v in PATRONES_OPERON.items()}

    for gbk in sorted(glob.glob(os.path.join(dir_antismash, "*", "*region*.gbk"))):
        genoma = os.path.basename(os.path.dirname(gbk))
        # Carpetas auxiliares del paso 08 que NO son genomas: regiones_gbk es una
        # copia plana de todas las regiones (entrada de BiG-SCAPE); contarla
        # duplicaba cada region en el catalogo con genoma "regiones_gbk".
        if genoma in DIRS_NO_GENOMA:
            continue
        region_id = os.path.basename(gbk).replace(".gbk", "")
        for rec in SeqIO.parse(gbk, "genbank"):
            info = {
                "genoma": genoma,
                "region": region_id,
                "contig": rec.id,
                "longitud_region_pb": len(rec.seq),
                "productos": "",
                "contig_edge": "",
                "n_genes": 0,
                "mejor_hit_conocido": "",
                "similitud_conocido_pct": "",
                "mibig_hit": "",
            }
            genes_operon = {k: 0 for k in patrones}

            for feat in rec.features:
                q = feat.qualifiers
                if feat.type == "region":
                    # product puede ser una lista (clusteres hibridos)
                    info["productos"] = ";".join(q.get("product", []))
                    info["contig_edge"] = (q.get("contig_edge", ["False"])[0])
                    # Coordenadas absolutas en el contig original
                    info["inicio"] = int(feat.location.start) + 1
                    info["fin"] = int(feat.location.end)
                elif feat.type == "CDS":
                    info["n_genes"] += 1
                    texto = " ".join(q.get("product", []) + q.get("gene", []) +
                                     q.get("gene_functions", []) + q.get("note", []))
                    for clave, rx in patrones.items():
                        if rx.search(texto):
                            genes_operon[clave] += 1

            for k, v in genes_operon.items():
                info[f"gen_{k}"] = v
            # Integridad del operon RiPP: cuantas de las 4 piezas canonicas estan
            info["piezas_operon_presentes"] = sum(
                1 for k in ("precursor", "peptidasa_B", "ciclasa_C", "transportador_D")
                if genes_operon[k] > 0)
            regiones.append(info)
    return regiones


def leer_knownclusterblast(dir_antismash, regiones):
    """Anade la mejor coincidencia de KnownClusterBlast (MIBiG) por region.

    Primero se intenta el JSON de antiSMASH (estructura exacta y porcentaje de
    genes compartidos); si no se puede interpretar, se recurre a los ficheros de
    texto de knownclusterblast, cuyo formato es muy estable.
    """
    por_region = {(r["genoma"], r["region"]): r for r in regiones}

    # --- via 1: ficheros de texto knownclusterblast/<contig>_c<N>.txt
    for txt in glob.glob(os.path.join(dir_antismash, "*", "knownclusterblast", "*.txt")):
        genoma = txt.split(os.sep)[-3]
        contenido = open(txt, errors="ignore").read()
        # El bloque "Significant hits" lista los BGC de MIBiG ordenados
        m = re.search(r"Significant hits:\s*\n(.+?)(\n\n|\Z)", contenido, re.S)
        if not m:
            continue
        primera = m.group(1).strip().splitlines()[0]
        # formato: "1. BGC0000513_c1\tmicrocin J25 biosynthetic gene cluster"
        mm = re.match(r"\s*1\.\s*(\S+)\s+(.*)", primera)
        if not mm:
            continue
        bgc_id, descripcion = mm.group(1), mm.group(2).strip()
        # Porcentaje de genes del cluster conocido con homologo en la consulta
        pct = ""
        m2 = re.search(r"Number of proteins with BLAST hits to this cluster:\s*(\d+)"
                       r".*?Cumulative BLAST score", contenido, re.S)
        total = re.search(rf"{re.escape(bgc_id)}.*?(\d+)\s+total genes", contenido, re.S)
        if m2 and total and int(total.group(1)):
            pct = round(100 * int(m2.group(1)) / int(total.group(1)), 1)

        # Asociar a LA region concreta a la que pertenece este fichero.
        #
        # FALLO CORREGIDO EL 2026-11-26. Antes se derivaba solo el numero de
        # region del nombre del fichero ("..._c1.txt" -> "region001") y se
        # asignaba a toda region de ese genoma cuyo nombre CONTUVIERA ese
        # sufijo. Como el identificador de region es "<contig>.region<NNN>" y
        # casi todos los contigs tienen una region001, la coincidencia de un
        # contig se copiaba a la region001 de TODOS los demas contigs del mismo
        # genoma. Ademas, si el nombre no encajaba con el patron, el sufijo
        # quedaba vacio y la condicion `not sufijo` era cierta para todas las
        # regiones del genoma.
        #
        # Efecto medido: 27 regiones aparecian con coincidencia en MIBiG cuando
        # solo 8 la tienen de verdad, y la MISMA entrada (BGC0001575.4,
        # plantazolicina) salia asignada a terpenos, T3PKS, lassopeptidos y
        # RiPP a la vez, que es biologicamente imposible. La puntuacion de
        # priorizacion no se vio afectada porque las copias espureas no llevaban
        # porcentaje de similitud, pero la tabla del catalogo si.
        #
        # Ahora la clave se construye con el CONTIG y el numero de region, que
        # es exactamente el identificador de la region.
        base = os.path.basename(txt).replace(".txt", "")
        m3 = re.match(r"(?P<contig>.+)_c(?P<n>\d+)$", base)
        if not m3:
            continue
        clave = (genoma, f"{m3.group('contig')}.region{int(m3.group('n')):03d}")
        r = por_region.get(clave)
        if r is not None and not r["mejor_hit_conocido"]:
            r["mejor_hit_conocido"] = f"{bgc_id} ({descripcion})"
            r["similitud_conocido_pct"] = pct
            r["mibig_hit"] = bgc_id if bgc_id.startswith("BGC") else ""

    # --- via 2: JSON (si esta disponible aporta el campo de similitud directo)
    for js in glob.glob(os.path.join(dir_antismash, "*", "*.json")):
        genoma = os.path.basename(os.path.dirname(js))
        try:
            with open(js) as fh:
                datos = json.load(fh)
        except (json.JSONDecodeError, OSError):
            continue
        for rec in datos.get("records", []):
            mod = rec.get("modules", {}).get("antismash.modules.clusterblast", {})
            for nombre, bloque in (("knowncluster", mod.get("knowncluster", {})),):
                for res in bloque.get("results", []) if isinstance(bloque, dict) else []:
                    reg_n = res.get("region_number")
                    hits = res.get("ranking", [])
                    if not (reg_n and hits):
                        continue
                    ref = hits[0][0]
                    score = hits[0][1]
                    clave = (genoma, f"{rec.get('id','')}.region{int(reg_n):03d}")
                    r = por_region.get(clave)
                    if r and not r["similitud_conocido_pct"]:
                        r["mejor_hit_conocido"] = (
                            f"{ref.get('accession','')} ({ref.get('description','')})")
                        r["mibig_hit"] = ref.get("accession", "")
                        hits_g = score.get("hits")
                        total_g = len(ref.get("tags", [])) or None
                        if hits_g and total_g:
                            r["similitud_conocido_pct"] = round(100 * hits_g / total_g, 1)
    return regiones


def leer_bigscape(dir_bigscape, regiones, corte="0.3"):
    """Asigna a cada region su GCF de BiG-SCAPE y marca si la familia contiene
    alguna referencia de MIBiG (en ese caso el cluster NO es novedoso).

    Formato de BiG-SCAPE 2: output_files/<run>_c<corte>/<clase>/<clase>_clustering_c<corte>.tsv
    con columnas Record, GBK, Record_Type, Record_Number, CC, Family. El nombre
    del corte se escribe sin ceros finales ("c0.3", no "c0.30"). Se usa un unico
    corte (el estandar, 0,3) y, si hay varias ejecuciones, la mas reciente.
    """
    if not dir_bigscape or not os.path.isdir(dir_bigscape):
        return regiones
    etiqueta = "c" + format(float(corte), "g")
    runs = sorted(glob.glob(os.path.join(dir_bigscape, "output_files", f"*_{etiqueta}")))
    if not runs:
        print(f"[AVISO] no encuentro la salida de BiG-SCAPE para el corte {etiqueta}")
        return regiones
    ficheros = sorted(glob.glob(os.path.join(runs[-1], "*", f"*_clustering_{etiqueta}.tsv")))
    if not ficheros:
        print(f"[AVISO] no hay ficheros de clustering en {runs[-1]}")
        return regiones

    familias_de = defaultdict(set)   # una region hibrida puede caer en varias clases
    miembros = defaultdict(set)
    for f in ficheros:
        with open(f, newline="") as fh:
            for fila in csv.DictReader(fh, delimiter="\t"):
                bgc, fam = fila.get("GBK", ""), fila.get("Family", "")
                if not bgc or not fam:
                    continue
                familias_de[bgc].add(fam)
                miembros[fam].add(bgc)

    # Una familia es "conocida" si alguno de sus miembros es una entrada MIBiG
    fam_con_mibig = {fam for fam, ms in miembros.items()
                     if any(re.match(r"BGC\d{7}", m) for m in ms)}

    n_asig = 0
    for r in regiones:
        fams = sorted(familias_de.get(r["region"], ()))
        r["GCF"] = ";".join(fams)
        r["n_miembros_GCF"] = ";".join(
            str(sum(1 for m in miembros[f] if not re.match(r"BGC\d{7}", m)))
            for f in fams)
        r["GCF_contiene_MIBiG"] = ("si" if any(f in fam_con_mibig for f in fams)
                                   else ("no" if fams else ""))
        n_asig += bool(fams)
    print(f"[INFO] BiG-SCAPE {etiqueta} ({os.path.basename(runs[-1])}): "
          f"{n_asig}/{len(regiones)} regiones con GCF, "
          f"{len({f for r in regiones for f in r['GCF'].split(';') if f})} familias, "
          f"{len(fam_con_mibig)} familias con referencia MIBiG")
    return regiones


def leer_deepbgc(ruta, regiones):
    """Marca si la region solapa con un candidato de DeepBGC (deteccion ortogonal).
    Dos regiones se consideran coincidentes si comparten contig y se solapan."""
    if not ruta or not os.path.exists(ruta):
        for r in regiones:
            r["detectado_deepbgc"] = ""
        return regiones
    cands = defaultdict(list)
    with open(ruta, newline="") as fh:
        for fila in csv.DictReader(fh, delimiter="\t"):
            try:
                cands[(fila["genoma"], fila.get("sequence_id", ""))].append(
                    (int(float(fila["nucl_start"])), int(float(fila["nucl_end"]))))
            except (KeyError, ValueError):
                continue
    for r in regiones:
        solapa = any(not (fin < r.get("inicio", 0) or ini > r.get("fin", 0))
                     for ini, fin in cands.get((r["genoma"], r["contig"]), []))
        r["detectado_deepbgc"] = "si" if solapa else "no"
    return regiones


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--antismash", required=True)
    ap.add_argument("--bigscape", default=None)
    ap.add_argument("--gcf-cutoff", default="0.3",
                    help="corte de BiG-SCAPE que define las GCF (por defecto 0.3)")
    ap.add_argument("--deepbgc", default=None)
    ap.add_argument("--metadata", default=None, help="tabla S2 (cepa, accession)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--resumen", required=True)
    args = ap.parse_args()

    regiones = leer_regiones_gbk(args.antismash)
    if not regiones:
        sys.exit(f"[ERROR] no hay regiones .gbk en {args.antismash}")
    print(f"[INFO] regiones leidas: {len(regiones)}")

    regiones = leer_knownclusterblast(args.antismash, regiones)
    regiones = leer_bigscape(args.bigscape, regiones, args.gcf_cutoff)
    regiones = leer_deepbgc(args.deepbgc, regiones)

    # Metadatos de cepa para que la tabla sea legible en la memoria
    meta = {}
    if args.metadata and os.path.exists(args.metadata):
        with open(args.metadata, newline="") as fh:
            for fila in csv.DictReader(fh, delimiter="\t"):
                meta[fila["genoma"]] = fila
    for r in regiones:
        m = meta.get(r["genoma"], {})
        r["accession"] = m.get("accession", "")
        r["cepa"] = m.get("cepa", "")

    cols = ["genoma", "accession", "cepa", "region", "contig", "inicio", "fin",
            "longitud_region_pb", "productos", "contig_edge", "n_genes",
            "mejor_hit_conocido", "similitud_conocido_pct", "mibig_hit",
            "GCF", "n_miembros_GCF", "GCF_contiene_MIBiG", "detectado_deepbgc",
            "piezas_operon_presentes", "gen_precursor", "gen_peptidasa_B",
            "gen_ciclasa_C", "gen_transportador_D", "gen_RRE", "gen_isopeptidasa"]

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in sorted(regiones, key=lambda x: (x["genoma"], x["region"])):
            w.writerow(r)

    # --------------------------------------------------- tabla resumen por clase
    # Es la tabla de Resultados que responde "¿cuantos BGC y de que tipo?"
    clases = Counter()
    clases_borde = Counter()
    genomas = set()
    for r in regiones:
        genomas.add(r["genoma"])
        for p in (r["productos"] or "desconocido").split(";"):
            clases[p] += 1
            if str(r["contig_edge"]).lower().startswith("t"):
                clases_borde[p] += 1

    with open(args.resumen, "w") as fh:
        fh.write("clase_producto\tn_regiones\tn_en_borde_de_contig\t"
                 "pct_en_borde\tmedia_por_genoma\n")
        for clase, n in clases.most_common():
            borde = clases_borde[clase]
            fh.write(f"{clase}\t{n}\t{borde}\t{100*borde/n:.1f}\t"
                     f"{n/len(genomas):.2f}\n")
        fh.write(f"TOTAL\t{sum(clases.values())}\t{sum(clases_borde.values())}\t"
                 f"{100*sum(clases_borde.values())/max(1,sum(clases.values())):.1f}\t"
                 f"{sum(clases.values())/len(genomas):.2f}\n")

    n_lasso = sum(1 for r in regiones if "lasso" in (r["productos"] or "").lower())
    print(f"[OK] catalogo -> {args.out}")
    print(f"[OK] resumen  -> {args.resumen}")
    print(f"[INFO] {len(genomas)} genomas | {len(regiones)} regiones | "
          f"{n_lasso} con senal de lassopeptido")


if __name__ == "__main__":
    main()
