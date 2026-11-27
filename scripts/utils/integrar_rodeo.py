#!/usr/bin/env python3
"""
integrar_rodeo.py - Incorpora los resultados de RODEO 2.0 a la tabla de
precursores generada localmente.

Sirve igual para los resultados de la ejecucion LOCAL de RODEO (paso 13b, que es
la via usada en el TFM) y para un ZIP descargado del webserver: en ambos casos
lee el `main_co_occur.csv` / `main_results.csv` que RODEO escribe.

RODEO aporta tres cosas que el analisis propio no puede dar por si solo:
  1. confirmacion del marco de lectura del precursor (encuentra ORF que los
     predictores de genes descartan por longitud minima),
  2. una puntuacion de clasificador entrenado sobre precursores curados, y
  3. su prediccion del sitio de corte y del peptido nucleo.

El script cruza por secuencia del nucleo y, si no coincide exactamente, por
solapamiento de subcadena, y anade las columnas de RODEO con el prefijo
`rodeo_`. Las discrepancias entre la prediccion propia y la de RODEO NO se
ocultan: se marcan en la columna `concordancia_rodeo`, porque son justamente lo
que hay que discutir en la memoria.
"""

import argparse
import csv
import glob
import os


def cargar_rodeo(directorio):
    """Lee los CSV/TSV que devuelve RODEO y extrae, por fila, la secuencia del
    nucleo, la puntuacion y el resto de campos disponibles."""
    filas = []
    for f in (glob.glob(os.path.join(directorio, "**", "*.csv"), recursive=True) +
              glob.glob(os.path.join(directorio, "**", "*.tsv"), recursive=True)):
        delim = "\t" if f.endswith(".tsv") else ","
        try:
            with open(f, newline="", errors="ignore") as fh:
                for fila in csv.DictReader(fh, delimiter=delim):
                    # Nombres de columna habituales en las salidas de RODEO
                    # Nombres reales de las columnas de RODEO 2 en
                    # lasso/lasso_features.csv: Accession_id, Genus/Species,
                    # Leader, Core, Start, End, Total Score, Valid Precursor...
                    core = (fila.get("Core") or fila.get("Core sequence") or
                            fila.get("core") or fila.get("core_sequence") or "")
                    if not core:
                        continue
                    filas.append({
                        "rodeo_core": core.strip().upper(),
                        "rodeo_score": (fila.get("Total Score") or fila.get("Score") or
                                        fila.get("score") or ""),
                        "rodeo_leader": (fila.get("Leader") or
                                         fila.get("Leader sequence") or
                                         fila.get("leader") or ""),
                        "rodeo_valido": (fila.get("Valid Precursor") or ""),
                        "rodeo_masa_Da": (fila.get("Calcd. Lasso Mass (Da)") or ""),
                        "rodeo_accession": (fila.get("Accession_id") or
                                            fila.get("Accession") or
                                            fila.get("accession") or ""),
                        "rodeo_fichero": os.path.relpath(f, directorio),
                    })
        except (OSError, csv.Error):
            continue
    return filas


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rodeo", required=True, help="directorio con los resultados descargados")
    ap.add_argument("--precursores", required=True, help="tabla S5 generada localmente")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    rodeo = cargar_rodeo(args.rodeo)
    print(f"[INFO] registros de RODEO leidos: {len(rodeo)}")

    with open(args.precursores, newline="") as fh:
        lector = csv.DictReader(fh, delimiter="\t")
        filas = list(lector)
        cols = list(lector.fieldnames)

    nuevas = ["rodeo_core", "rodeo_score", "rodeo_valido", "rodeo_masa_Da",
              "rodeo_leader", "rodeo_accession", "concordancia_rodeo"]
    coincidencias = 0
    for r in filas:
        core = (r.get("secuencia_core") or "").upper()
        hit = next((x for x in rodeo if x["rodeo_core"] == core), None)
        if hit is None:
            # Coincidencia laxa: uno contenido en el otro (sitio de corte distinto)
            hit = next((x for x in rodeo
                        if core and (core in x["rodeo_core"] or x["rodeo_core"] in core)),
                       None)
            concordancia = "parcial (sitio de corte distinto)" if hit else "sin coincidencia"
        else:
            concordancia = "exacta"
        if hit:
            coincidencias += 1
            for k in ("rodeo_core", "rodeo_score", "rodeo_valido", "rodeo_masa_Da",
                      "rodeo_leader", "rodeo_accession"):
                r[k] = hit[k]
        r["concordancia_rodeo"] = concordancia

    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols + nuevas, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader(); w.writerows(filas)

    print(f"[OK] {coincidencias}/{len(filas)} precursores con respaldo de RODEO")
    print(f"[OK] {args.out}")


if __name__ == "__main__":
    main()
