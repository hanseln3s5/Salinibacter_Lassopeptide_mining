#!/usr/bin/env python3
"""
anotar_cepas.py - Resuelve el nombre de cepa de cada genoma y lo anade a las
                  tablas del trabajo.

Motivacion: identificar los genomas solo por su numero de acceso (GCF_000013045.1)
obliga a consultar el NCBI para saber de que aislado se habla. Las cepas de
Salinibacter ruber tienen nombres cortos y reconocibles en la bibliografia
(M8, M31/DSM 13855, P13, SP3012, CM07...), de modo que llevarlos a las tablas
hace los resultados legibles sin perder la trazabilidad del acceso.

Todo se resuelve con informacion YA DESCARGADA; no se consulta la red.
Orden de prioridad de las fuentes:
  1. 'dryrun_*.tsv' de ncbi-genome-download, que trae accesion, organismo y
     cepa tal como los declara el NCBI (tercera columna).
  2. La cabecera del propio FASTA, cuando el NCBI declara la cepa como 'na':
     los ensamblados de proyectos recientes llevan ahi 'isolate CM07' o
     'strain SP3012'.
  3. El nombre del organismo, del que se extrae el sufijo que sigue a
     'Salinibacter ruber' cuando lo hay.
Si ninguna fuente da un nombre, la cepa queda como 'sin_nombre' y se registra
asi de forma explicita, en lugar de dejar la celda vacia.

Salidas:
  * results/tables/tabla_S0_cepas.tsv  -> correspondencia completa
  * columnas 'organismo' y 'cepa' rellenadas en las tablas que se le indiquen

Uso:
  python anotar_cepas.py                        # mapa + tablas (raiz deducida)
  python anotar_cepas.py --solo-mapa            # solo el mapa
  python anotar_cepas.py --proyecto /otra/raiz  # otra raiz de proyecto
"""
import argparse
import csv
import os
import re
import shutil
import sys

ACC = re.compile(r"GC[AF]_\d+\.\d+")


def leer_dryrun(meta):
    """Lee los TSV de dry-run: accesion <tab> organismo <tab> cepa."""
    datos = {}
    for nombre in sorted(os.listdir(meta)):
        if not nombre.startswith("dryrun_") or not nombre.endswith(".tsv"):
            continue
        for linea in open(os.path.join(meta, nombre)):
            p = linea.rstrip("\n").split("\t")
            if p and ACC.fullmatch(p[0]):
                org = p[1] if len(p) > 1 else ""
                cepa = p[2] if len(p) > 2 else ""
                # RefSeq (GCF) tiene prioridad sobre GenBank (GCA) si ambos
                # describen el mismo ensamblado, pero aqui las claves son
                # accesiones distintas, de modo que se guardan las dos.
                datos[p[0]] = (org.strip(), cepa.strip())
    return datos


# ---------------------------------------------------------------- la especie
# El nombre de la especie se toma del entorno: config.sh exporta TAXON_ESPECIE,
# de modo que estas dos expresiones regulares se adaptan solas a otra bacteria
# y no hay que venir a editarlas aqui.
ESPECIE = os.environ.get("TAXON_ESPECIE", "Salinibacter ruber")
_GENERO, _, _EPITETO = ESPECIE.partition(" ")

# "Salinibacter ruber CM07" -> CM07
RE_ESPECIE_CEPA = (rf"{re.escape(_GENERO)}\s+{re.escape(_EPITETO)}"
                   rf"\s+([A-Za-z0-9][\w.\-]*)")
# "Salinibacter ruber DSM 13855" o "Salinibacterium sp. XYZ" -> lo que sigue.
# El \w* tras el genero recoge los nombres emparentados (Salinibacter ->
# Salinibacterium) y "sp." cubre los ensamblados sin epiteto asignado.
RE_ORGANISMO_CEPA = (rf"{re.escape(_GENERO)}\w*\s+"
                     rf"(?:{re.escape(_EPITETO)}|sp\.)\s+(.+)")


def cepa_de_cabecera(ruta_fasta):
    """Extrae 'isolate X' o 'strain X' de la primera cabecera del FASTA."""
    try:
        with open(ruta_fasta) as fh:
            cab = fh.readline().strip()
    except OSError:
        return ""
    # Ejemplos reales:
    #   >CAJOYF010000001.1 Salinibacter ruber isolate CM07 genome assembly, ...
    #   >NC_007677.1 Salinibacter ruber DSM 13855, complete sequence
    m = re.search(r"\b(?:isolate|strain)\s+([A-Za-z0-9][\w.\-]*)", cab)
    if m:
        return m.group(1)
    m = re.search(RE_ESPECIE_CEPA, cab)
    if m and m.group(1).lower() not in ("genome", "isolate", "strain", "complete"):
        return m.group(1)
    return ""


def limpiar(valor):
    """Normaliza los valores que el NCBI usa para 'sin dato'."""
    v = (valor or "").replace("strain=", "").strip()
    return "" if v.lower() in ("na", "n/a", "none", "-", "") else v


def construir_mapa(proyecto):
    meta = os.path.join(proyecto, "data/metadata")
    dirs_fasta = [os.path.join(proyecto, "data", d)
                  for d in ("genomes_fasta", "genomes_qc", "genomes_final")]
    dry = leer_dryrun(meta)

    # Se recorre el conjunto mas amplio de genomas disponibles en disco, de modo
    # que el mapa sirva tanto para los 85 finales como para los descartados.
    ficheros = {}
    for d in dirs_fasta:
        if not os.path.isdir(d):
            continue
        for f in os.listdir(d):
            if f.endswith(".fna"):
                ficheros.setdefault(f[:-4], os.path.join(d, f))

    filas = []
    for genoma, ruta in sorted(ficheros.items()):
        acc = genoma.split("__")[0]
        org, cepa = dry.get(acc, ("", ""))
        org, cepa = limpiar(org), limpiar(cepa)
        fuente = "ncbi_dryrun"
        if not cepa:
            cepa = limpiar(cepa_de_cabecera(ruta))
            fuente = "cabecera_fasta" if cepa else "sin_fuente"
        if not cepa and org:
            # ultimo recurso: lo que siga al nombre de la especie en el organismo
            m = re.match(RE_ORGANISMO_CEPA, org)
            if m:
                cepa, fuente = m.group(1).strip(), "organismo_ncbi"
        if not cepa:
            cepa, fuente = "sin_nombre", "sin_fuente"
        # Varias cepas llevan dos designaciones ("DSM 13855; M31"): se conserva
        # la cadena completa, que es la que permite reconocerlas en la
        # bibliografia, y se guarda aparte la forma corta para las figuras.
        corta = re.split(r"\s*;\s*", cepa)[-1] if ";" in cepa else cepa
        filas.append({"genoma": genoma, "accession": acc,
                      "organismo": org or "Salinibacter ruber",
                      "cepa": cepa, "cepa_corta": corta, "fuente_cepa": fuente})
    return filas


def escribir_mapa(filas, destino):
    campos = ["genoma", "accession", "organismo", "cepa", "cepa_corta", "fuente_cepa"]
    with open(destino, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=campos, delimiter="\t",
                           extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(filas)


def anotar_tabla(ruta, mapa):
    """Rellena o anade las columnas 'organismo' y 'cepa' de una tabla TSV.

    El fichero se reescribe de forma atomica (se escribe un .tmp y se renombra)
    para no dejar la tabla a medias si algo falla, que es la norma del proyecto.
    """
    if not os.path.isfile(ruta):
        return f"ausente: {os.path.basename(ruta)}"
    with open(ruta, newline="") as fh:
        filas = list(csv.DictReader(fh, delimiter="\t"))
    if not filas:
        return f"vacia: {os.path.basename(ruta)}"

    campos = list(filas[0].keys())
    clave = "genoma" if "genoma" in campos else ("accession" if "accession" in campos else None)
    if clave is None:
        return f"sin columna de genoma: {os.path.basename(ruta)}"

    # Las columnas de organismo y cepa se colocan juntas y justo detras de los
    # identificadores (genoma y, si existe, accession), que es donde se esperan
    # leer. Se reordenan aunque ya existiesen, para que todas las tablas del
    # trabajo presenten las mismas columnas en el mismo sitio.
    campos = [c for c in campos if c not in ("organismo", "cepa")]
    anclas = [campos.index(c) for c in ("genoma", "accession") if c in campos]
    pos = max(anclas) + 1
    campos[pos:pos] = ["organismo", "cepa"]

    por_genoma = {f["genoma"]: f for f in mapa}
    por_acc = {f["accession"]: f for f in mapa}
    resueltas = 0
    for fila in filas:
        ref = por_genoma.get(fila.get("genoma", "")) or por_acc.get(fila.get("accession", ""))
        if ref is None:
            fila.setdefault("cepa", "")
            fila.setdefault("organismo", "")
            continue
        fila["cepa"] = ref["cepa"]
        fila["organismo"] = ref["organismo"]
        resueltas += 1

    tmp = ruta + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=campos, delimiter="\t",
                           extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(filas)
    shutil.copymode(ruta, tmp)
    os.replace(tmp, ruta)
    return f"{os.path.basename(ruta)}: {resueltas}/{len(filas)} filas con cepa"


def main():
    ap = argparse.ArgumentParser()
    # Por defecto, la raiz del proyecto se deduce de donde esta este fichero
    # ($PROJ/scripts/utils/), o se toma de la variable PROJ si esta definida,
    # de modo que el script funciona al mover el directorio a otro sitio.
    raiz_por_defecto = os.environ.get(
        "PROJ", os.path.dirname(os.path.dirname(os.path.dirname(
            os.path.abspath(__file__)))))
    ap.add_argument("--proyecto", default=raiz_por_defecto)
    ap.add_argument("--solo-mapa", action="store_true")
    ap.add_argument("--tablas", nargs="*", default=None,
                    help="tablas a anotar; por defecto, las del flujo que llevan genoma")
    a = ap.parse_args()

    tablas_dir = os.path.join(a.proyecto, "results/tables")
    mapa = construir_mapa(a.proyecto)
    if not mapa:
        sys.exit("No se encontro ningun genoma en data/; nada que anotar.")

    destino = os.path.join(tablas_dir, "tabla_S0_cepas.tsv")
    escribir_mapa(mapa, destino)
    con_nombre = sum(1 for f in mapa if f["cepa"] != "sin_nombre")
    print(f"[OK] mapa de cepas -> {destino}")
    print(f"     {len(mapa)} genomas | {con_nombre} con nombre de cepa "
          f"| {len(mapa) - con_nombre} sin nombre")
    fuentes = {}
    for f in mapa:
        fuentes[f["fuente_cepa"]] = fuentes.get(f["fuente_cepa"], 0) + 1
    print("     fuentes: " + ", ".join(f"{k}={v}" for k, v in sorted(fuentes.items())))

    if a.solo_mapa:
        return

    por_defecto = ["tabla_S1_genomas_seleccionados.tsv",
                   "tabla_S2_taxonomia_ani.tsv",
                   "tabla_S3_anotacion_prokka.tsv"]
    for nombre in (a.tablas if a.tablas is not None else por_defecto):
        ruta = nombre if os.path.isabs(nombre) else os.path.join(tablas_dir, nombre)
        print("[OK]", anotar_tabla(ruta, mapa))


if __name__ == "__main__":
    main()
