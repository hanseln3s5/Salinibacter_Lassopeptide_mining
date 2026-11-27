#!/usr/bin/env python3
"""
seleccionar_genomas.py - Aplica los criterios de calidad y construye el conjunto
de trabajo de genomas, dejando constancia explicita de por que se descarta cada
genoma (exigencia de transparencia para la publicacion: el lector debe poder
reconstruir el conjunto exacto a partir de la tabla de descartes).

Criterios (todos configurables desde scripts/config.sh):
  - n_contigs      <= --max-contigs
  - N50            >= --min-n50
  - longitud total entre --min-len y --max-len
  - completitud    >= --min-completitud     (CheckM2, si esta disponible)
  - contaminacion  <= --max-contaminacion   (CheckM2, si esta disponible)

Si tras el filtrado quedan mas genomas que --n-objetivo, se ordenan por una
puntuacion de calidad (completitud - 5*contaminacion, y a igualdad N50 mayor y
menos contigs) y se conservan los mejores. El genoma de referencia indicado con
--referencia se conserva siempre, por ser la cepa tipo.

Salidas:
  - tabla TSV con el conjunto seleccionado (lista para la memoria)
  - tabla TSV de descartados con el motivo
  - copias (hard link cuando es posible, para no duplicar disco) de los FASTA
    seleccionados en el directorio de salida
"""

import argparse
import csv
import os
import shutil


def leer_tsv(ruta, clave):
    """Lee un TSV con cabecera y lo indexa por la columna `clave`.
    Devuelve {} si el fichero no existe: asi los pasos opcionales (CheckM2,
    metadatos) no rompen el flujo cuando no se han ejecutado."""
    datos = {}
    if not ruta or not os.path.exists(ruta):
        return datos
    with open(ruta, newline="") as fh:
        for fila in csv.DictReader(fh, delimiter="\t"):
            k = fila.get(clave, "")
            if k:
                datos[k] = fila
    return datos


def num(x, defecto=None):
    """Convierte a float tolerando celdas vacias o no numericas."""
    try:
        return float(x)
    except (TypeError, ValueError):
        return defecto


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stats", required=True)
    ap.add_argument("--checkm2", default=None)
    ap.add_argument("--metadata", default=None)
    ap.add_argument("--genomes", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--tabla", required=True)
    ap.add_argument("--descartados", required=True)
    ap.add_argument("--max-contigs", type=int, default=500)
    ap.add_argument("--min-n50", type=int, default=20000)
    ap.add_argument("--min-len", type=int, default=2_500_000)
    ap.add_argument("--max-len", type=int, default=5_000_000)
    ap.add_argument("--min-completitud", type=float, default=90.0)
    ap.add_argument("--max-contaminacion", type=float, default=5.0)
    ap.add_argument("--n-objetivo", type=int, default=85)
    ap.add_argument("--referencia", default="")
    args = ap.parse_args()

    stats = leer_tsv(args.stats, "genoma")
    # CheckM2 nombra la columna "Name" con el nombre de fichero sin extension
    checkm = leer_tsv(args.checkm2, "Name")
    meta = leer_tsv(args.metadata, "assembly_accession")

    aprobados, descartados = [], []

    for genoma, s in stats.items():
        acc = s["accession"]
        n_contigs = int(num(s["n_contigs"], 0))
        n50 = int(num(s["N50"], 0))
        total = int(num(s["longitud_total"], 0))

        c = checkm.get(genoma, {})
        completitud = num(c.get("Completeness"), None)
        contaminacion = num(c.get("Contamination"), None)

        m = meta.get(acc, {})
        registro = {
            "genoma": genoma,
            "accession": acc,
            "organismo": m.get("organism_name", ""),
            "cepa": (m.get("infraspecific_name", "") or "").replace("strain=", ""),
            "nivel_ensamblado": m.get("assembly_level", ""),
            "n_contigs": n_contigs,
            "longitud_total": total,
            "N50": n50,
            "GC_pct": s.get("GC_pct", ""),
            "completitud": "" if completitud is None else completitud,
            "contaminacion": "" if contaminacion is None else contaminacion,
        }

        # Se acumulan TODOS los motivos de descarte, no solo el primero: resulta
        # mucho mas informativo al describir el conjunto de datos.
        motivos = []
        if n_contigs > args.max_contigs:
            motivos.append(f"contigs>{args.max_contigs}")
        if n50 < args.min_n50:
            motivos.append(f"N50<{args.min_n50}")
        if not (args.min_len <= total <= args.max_len):
            motivos.append("longitud_fuera_de_rango")
        if completitud is not None and completitud < args.min_completitud:
            motivos.append(f"completitud<{args.min_completitud}")
        if contaminacion is not None and contaminacion > args.max_contaminacion:
            motivos.append(f"contaminacion>{args.max_contaminacion}")

        # La cepa tipo (referencia) se mantiene siempre: es el ancla de
        # comparacion de todo el analisis pangenomico y de BGCs.
        if args.referencia and acc.startswith(args.referencia):
            motivos = []
            registro["nota"] = "genoma de referencia (cepa tipo): inclusion forzada"

        if motivos:
            registro["motivo_descarte"] = ";".join(motivos)
            descartados.append(registro)
        else:
            # Puntuacion de calidad: prioriza genomas completos y poco
            # contaminados; si no hay CheckM2, 100 es un valor neutro.
            comp = 100.0 if completitud is None else completitud
            cont = 0.0 if contaminacion is None else contaminacion
            registro["_score"] = comp - 5 * cont
            aprobados.append(registro)

    # Orden: mejor calidad -> N50 mayor -> menos contigs
    aprobados.sort(key=lambda r: (-r["_score"], -r["N50"], r["n_contigs"]))

    # --n-objetivo 0 significa "sin tope": se conservan todos los aprobados
    if args.n_objetivo and args.n_objetivo > 0 and len(aprobados) > args.n_objetivo:
        sobrantes = aprobados[args.n_objetivo:]
        for r in sobrantes:
            r["motivo_descarte"] = "excede_n_objetivo (menor calidad relativa)"
        descartados.extend(sobrantes)
        aprobados = aprobados[:args.n_objetivo]

    os.makedirs(args.outdir, exist_ok=True)
    # El directorio debe contener solo los genomas aprobados en ESTA ejecucion
    aprobados_set = {r["genoma"] for r in aprobados}
    retirados = 0
    for f in os.listdir(args.outdir):
        if f.endswith(".fna") and f[:-4] not in aprobados_set:
            os.remove(os.path.join(args.outdir, f))
            retirados += 1
    if retirados:
        print(f"[INFO] retirados {retirados} genomas que ya no superan el QC")

    for r in aprobados:
        origen = os.path.join(args.genomes, r["genoma"] + ".fna")
        destino = os.path.join(args.outdir, r["genoma"] + ".fna")
        if os.path.exists(destino):
            continue
        try:
            os.link(origen, destino)      # hard link: 0 bytes extra de disco
        except OSError:
            shutil.copy2(origen, destino)  # si no es posible (otro sistema de ficheros)

    cols = ["genoma", "accession", "organismo", "cepa", "nivel_ensamblado", "n_contigs",
            "longitud_total", "N50", "GC_pct", "completitud", "contaminacion", "nota"]

    def escribir(ruta, filas, extra=()):
        with open(ruta, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols + list(extra),
                               delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(filas)

    escribir(args.tabla, aprobados)
    escribir(args.descartados, descartados, extra=("motivo_descarte",))

    print(f"[OK] seleccionados: {len(aprobados)} | descartados: {len(descartados)}")
    print(f"     {args.tabla}\n     {args.descartados}")


if __name__ == "__main__":
    main()
