#!/usr/bin/env python3
"""
buscar_precursores.py - Busqueda exhaustiva de precursores de lassopeptido en
las regiones biosinteticas priorizadas.

Por que no basta con las CDS anotadas: Prokka/Prodigal descartan ORF por debajo
de ~90-120 nt, mientras que un precursor de lassopeptido suele tener 40-60 aa
(120-180 nt) y, con frecuencia, solapa con otros genes. El resultado es que el
gen mas importante del cluster es justamente el que falta en el GenBank.

Que hace este script:
 1. Extrae las proteinas ya anotadas de cada region (para RREFinder y contexto).
 2. Traduce la region en los 6 marcos y enumera TODOS los ORF de 25-120 aa
    (ATG/GTG/TTG como inicio, los tres codones de parada).
 3. Puntua cada ORF con los rasgos descritos para precursores de lassopeptido
    (Maksimov et al., 2012; Kretsch et al., 2023; Barrett y Mitchell, 2024):
      + motivo YxxP en la region lider (sitio de union al RRE)   -> +2
      + Thr en la posicion -2 respecto al corte                  -> +2
      + nucleo que empieza por Gly o Cys (habitual)              -> +1
      + Asp o Glu en la posicion 7, 8 o 9 del nucleo (cierre del
        macrolactama; es el rasgo definitorio de la topologia)   -> +3
      + longitud del nucleo dentro del rango esperado            -> +2
      + Gly8/Ala6 (marcadores alternativos sin YxxP)             -> +1
      - presencia de muchos residuos cargados consecutivos       -> -1
 4. Propone el sitio de corte y el peptido nucleo, con la posicion del residuo
    de cierre y el tamano del anillo -> entrada directa del modelado 3D.

Salidas:
  <outdir>/proteinas_regiones.faa        proteinas anotadas de las regiones
  <outdir>/orfs/<region>_orfs.faa        todos los ORF cortos encontrados
  <outdir>/precursores_candidatos.faa    los que superan el umbral de puntuacion
  <tabla>                                tabla detallada con nucleo y anillo
"""

import argparse
import glob
import os
import re

CODON_INICIO = {"ATG", "GTG", "TTG"}
CODON_PARADA = {"TAA", "TAG", "TGA"}

TABLA = {  # tabla de traduccion estandar (codigo 11, bacterias)
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L",
    "CTA": "L", "CTG": "L", "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "TCT": "S", "TCC": "S",
    "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A",
    "GCA": "A", "GCG": "A", "TAT": "Y", "TAC": "Y", "CAT": "H", "CAC": "H",
    "CAA": "Q", "CAG": "Q", "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "TGT": "C", "TGC": "C",
    "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R", "AGT": "S",
    "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G",
    "GGG": "G", "TAA": "*", "TAG": "*", "TGA": "*",
}


def traducir(adn):
    """Traduce una cadena de ADN a proteina (codones incompletos -> 'X')."""
    return "".join(TABLA.get(adn[i:i + 3].upper(), "X") for i in range(0, len(adn) - 2, 3))


def complemento_inverso(s):
    comp = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
    return s.translate(comp)[::-1]


def orfs(seq, min_aa=25, max_aa=120):
    """Enumera ORF en los 6 marcos. Devuelve (proteina, hebra, inicio, fin).

    No se aplica el filtro de longitud habitual de los predictores de genes:
    precisamente los ORF cortos son los que interesan aqui.
    """
    encontrados = []
    for hebra, s in (("+", seq), ("-", complemento_inverso(seq))):
        for marco in range(3):
            i = marco
            while i < len(s) - 2:
                if s[i:i + 3].upper() in CODON_INICIO:
                    j = i
                    while j < len(s) - 2:
                        if s[j:j + 3].upper() in CODON_PARADA:
                            prot = traducir(s[i:j])
                            if min_aa <= len(prot) <= max_aa and "*" not in prot:
                                encontrados.append((prot, hebra, i, j + 3))
                            break
                        j += 3
                i += 3
    # Eliminar duplicados exactos de proteina conservando el ORF mas corto
    unicos, vistos = [], set()
    for prot, hebra, ini, fin in sorted(encontrados, key=lambda x: len(x[0])):
        if prot in vistos:
            continue
        vistos.add(prot)
        unicos.append((prot, hebra, ini, fin))
    return unicos


def analizar_precursor(prot, core_min, core_max, anillo_min, anillo_max):
    """Puntua un ORF como posible precursor y propone el nucleo.

    Devuelve un diccionario con la puntuacion, el sitio de corte propuesto, el
    nucleo, la posicion del residuo de cierre (Asp/Glu) y el tamano del anillo.
    """
    mejor = None
    # Se prueban todos los sitios de corte compatibles con que el nucleo tenga
    # una longitud dentro del rango esperado para lassopeptidos.
    for corte in range(10, len(prot) - core_min + 1):
        core = prot[corte:]
        if not (core_min <= len(core) <= core_max):
            continue

        puntos, notas = 0, []
        lider = prot[:corte]

        # Motivo YxxP en la region lider: union al RRE (~70 % de los clusteres)
        if re.search(r"Y..P", lider):
            puntos += 2; notas.append("YxxP")
        # Thr en la posicion -2 del sitio de corte: requisito del procesamiento
        if corte >= 2 and prot[corte - 2] == "T":
            puntos += 2; notas.append("Thr-2")
        # El nucleo suele empezar por Gly (mayoritario) o Cys
        if core[0] in "GC":
            puntos += 1; notas.append(f"core_inicia_{core[0]}")
        # Marcadores alternativos cuando no hay YxxP (RRE fusionado a peptidasa)
        if len(core) >= 8 and core[7] == "G":
            puntos += 1; notas.append("Gly8")
        if len(core) >= 6 and core[5] == "A":
            puntos += 1; notas.append("Ala6")

        # Residuo de cierre del macrolactama: Asp/Glu en posicion 7, 8 o 9
        cierre, anillo = None, None
        for p in range(anillo_min, anillo_max + 1):
            if len(core) >= p and core[p - 1] in "DE":
                cierre, anillo = p, p
                puntos += 3
                notas.append(f"{core[p-1]}{p}")
                break
        # Longitud del nucleo en rango (ya garantizada) -> se premia explicitamente
        puntos += 2; notas.append("core_en_rango")

        # Penalizacion: nucleos con tramos largos de carga no forman lazos estables
        if re.search(r"[KRDE]{5,}", core):
            puntos -= 1; notas.append("exceso_carga")

        # Solo tiene sentido como lassopeptido si hay residuo de cierre
        if cierre is None:
            continue
        cand = {"puntuacion": puntos, "sitio_corte": corte,
                "secuencia_lider": lider, "secuencia_core": core,
                "residuo_cierre": core[cierre - 1], "posicion_cierre": cierre,
                "tamano_anillo": anillo, "longitud_core": len(core),
                "longitud_cola": len(core) - anillo,
                "rasgos": ",".join(notas)}
        if mejor is None or cand["puntuacion"] > mejor["puntuacion"]:
            mejor = cand
    return mejor


def leer_region(gbk):
    """Lee un GenBank de region: devuelve (secuencia, [(id, proteina)])."""
    from Bio import SeqIO
    seqs, prots = [], []
    for rec in SeqIO.parse(gbk, "genbank"):
        seqs.append(str(rec.seq))
        for feat in rec.features:
            if feat.type == "CDS" and "translation" in feat.qualifiers:
                etiqueta = (feat.qualifiers.get("locus_tag", ["sin_tag"])[0])
                producto = feat.qualifiers.get("product", [""])[0]
                prots.append((f"{etiqueta} {producto}",
                              feat.qualifiers["translation"][0]))
    return "".join(seqs), prots


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--regiones", required=True, help="directorio con los .gbk de region")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--tabla", required=True)
    ap.add_argument("--core-min", type=int, default=15)
    ap.add_argument("--core-max", type=int, default=26)
    ap.add_argument("--anillo-min", type=int, default=7)
    ap.add_argument("--anillo-max", type=int, default=9)
    ap.add_argument("--umbral", type=int, default=7,
                    help="puntuacion minima para considerar precursor candidato")
    args = ap.parse_args()

    os.makedirs(os.path.join(args.outdir, "orfs"), exist_ok=True)
    gbks = sorted(glob.glob(os.path.join(args.regiones, "*.gbk")))
    if not gbks:
        raise SystemExit(f"[ERROR] sin .gbk en {args.regiones}")

    faa_prot = open(os.path.join(args.outdir, "proteinas_regiones.faa"), "w")
    faa_cand = open(os.path.join(args.outdir, "precursores_candidatos.faa"), "w")
    filas = []

    for gbk in gbks:
        region = os.path.basename(gbk).replace(".gbk", "")
        seq, prots = leer_region(gbk)

        # Proteinas anotadas (entrada de RREFinder y del analisis de contexto)
        for cab, p in prots:
            faa_prot.write(f">{region}|{cab}\n{p}\n")

        lista = orfs(seq, 25, 120)
        with open(os.path.join(args.outdir, "orfs", f"{region}_orfs.faa"), "w") as fo:
            for k, (prot, hebra, ini, fin) in enumerate(lista, start=1):
                fo.write(f">{region}_orf{k} hebra={hebra} {ini}-{fin}\n{prot}\n")

        # Se analizan tanto los ORF nuevos como las proteinas cortas ya anotadas
        candidatos = [(f"{region}_orf{k}", prot, hebra, ini, fin)
                      for k, (prot, hebra, ini, fin) in enumerate(lista, start=1)]
        candidatos += [(f"{region}|{cab.split()[0]}", p, "anotada", "", "")
                       for cab, p in prots if 25 <= len(p) <= 120]

        for nombre, prot, hebra, ini, fin in candidatos:
            res = analizar_precursor(prot, args.core_min, args.core_max,
                                     args.anillo_min, args.anillo_max)
            if not res or res["puntuacion"] < args.umbral:
                continue
            res.update({"region": region, "orf": nombre, "hebra": hebra,
                        "inicio": ini, "fin": fin, "precursor_completo": prot,
                        "longitud_precursor": len(prot)})
            filas.append(res)
            faa_cand.write(f">{nombre} score={res['puntuacion']} "
                           f"core={res['secuencia_core']}\n{prot}\n")

    faa_prot.close(); faa_cand.close()

    # Un candidato por region (el de mayor puntuacion) ademas de la tabla completa
    filas.sort(key=lambda r: (r["region"], -r["puntuacion"]))
    cols = ["region", "orf", "hebra", "inicio", "fin", "puntuacion",
            "longitud_precursor", "sitio_corte", "secuencia_lider", "secuencia_core",
            "longitud_core", "residuo_cierre", "posicion_cierre", "tamano_anillo",
            "longitud_cola", "rasgos", "precursor_completo"]
    os.makedirs(os.path.dirname(args.tabla) or ".", exist_ok=True)
    with open(args.tabla, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in filas:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")

    mejores = {}
    for r in filas:
        if r["region"] not in mejores:
            mejores[r["region"]] = r
    with open(os.path.join(args.outdir, "mejor_precursor_por_region.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in mejores.values():
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")

    print(f"[OK] regiones analizadas: {len(gbks)}")
    print(f"[OK] precursores candidatos (score >= {args.umbral}): {len(filas)} "
          f"en {len(mejores)} regiones")
    print(f"[OK] tabla -> {args.tabla}")


if __name__ == "__main__":
    main()
