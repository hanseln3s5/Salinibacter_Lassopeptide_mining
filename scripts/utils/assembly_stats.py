#!/usr/bin/env python3
"""
assembly_stats.py - Metricas de calidad de ensamblado para cada genoma FASTA.

Calcula, por genoma: numero de contigs, longitud total, contig mayor, N50, L50,
N90, %GC, numero de bases ambiguas (N) y numero de contigs >= 20 kb (relevante
porque un BGC de lassopeptido mide ~10-25 kb y necesita caber completo en un
contig para poder afirmar que el operon esta integro).

Uso:
  python assembly_stats.py --indir data/genomes_fasta --out results/01_qc/estadisticas_ensamblados.tsv
"""

import argparse
import glob
import gzip
import os


def abrir(ruta):
    """Abre el FASTA en texto, comprimido (.gz) o sin comprimir, indistintamente."""
    return gzip.open(ruta, "rt") if ruta.endswith(".gz") else open(ruta)


def leer_longitudes(ruta):
    """Devuelve (lista de longitudes de contig, nº de G+C, nº de N).

    Se recorre el fichero una sola vez y en streaming: no se carga el genoma en
    memoria, de forma que el script escala sin problema a cientos de genomas.
    """
    longitudes, gc, ns, actual = [], 0, 0, 0
    with abrir(ruta) as fh:
        for linea in fh:
            if linea.startswith(">"):
                # Cabecera: se cierra el contig anterior (si habia) y se reinicia
                if actual:
                    longitudes.append(actual)
                actual = 0
                continue
            s = linea.strip().upper()
            actual += len(s)
            gc += s.count("G") + s.count("C")
            ns += s.count("N")
    if actual:                      # no olvidar el ultimo contig del fichero
        longitudes.append(actual)
    return longitudes, gc, ns


def nx_lx(longitudes, fraccion):
    """N50/L50 generalizados: longitud (Nx) y nº de contigs (Lx) necesarios para
    cubrir `fraccion` del ensamblado, ordenando los contigs de mayor a menor."""
    total = sum(longitudes)
    objetivo = total * fraccion
    acumulado = 0
    for i, L in enumerate(sorted(longitudes, reverse=True), start=1):
        acumulado += L
        if acumulado >= objetivo:
            return L, i
    return 0, 0


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--indir", required=True, help="directorio con los FASTA")
    ap.add_argument("--out", required=True, help="tabla TSV de salida")
    ap.add_argument("--ext", default=".fna", help="extension de los FASTA")
    args = ap.parse_args()

    ficheros = sorted(
        glob.glob(os.path.join(args.indir, f"*{args.ext}"))
        + glob.glob(os.path.join(args.indir, f"*{args.ext}.gz"))
    )
    if not ficheros:
        raise SystemExit(f"[ERROR] No hay ficheros *{args.ext} en {args.indir}")

    columnas = ["genoma", "accession", "n_contigs", "longitud_total", "contig_mayor",
                "N50", "L50", "N90", "GC_pct", "n_bases_N", "contigs_mayores_20kb"]

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w") as out:
        out.write("\t".join(columnas) + "\n")
        for f in ficheros:
            nombre = os.path.basename(f).replace(".gz", "").replace(args.ext, "")
            # El nombre de fichero es <accession>__<cepa>: la accesion es la clave
            # que permite cruzar esta tabla con los metadatos de NCBI y CheckM2.
            accession = nombre.split("__")[0]
            L, gc, ns = leer_longitudes(f)
            total = sum(L)
            n50, l50 = nx_lx(L, 0.50)
            n90, _ = nx_lx(L, 0.90)
            fila = [nombre, accession, len(L), total, max(L) if L else 0, n50, l50, n90,
                    round(100 * gc / total, 2) if total else 0, ns,
                    sum(1 for x in L if x >= 20000)]
            out.write("\t".join(map(str, fila)) + "\n")

    print(f"[OK] {len(ficheros)} genomas analizados -> {args.out}")


if __name__ == "__main__":
    main()
