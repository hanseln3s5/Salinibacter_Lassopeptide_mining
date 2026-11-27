#!/usr/bin/env python3
"""
resumir_lassopred.py - Reune en una sola tabla las anotaciones que produce
LassoPred para cada candidato (ficheros summary.csv de cada ejecucion).

Lo que interesa recoger, porque es lo que se interpreta en Resultados:
  - longitudes predichas de anillo, bucle y cola
  - posicion del enlace isopeptidico y residuo de cierre (Asp o Glu)
  - residuos que LassoPred identifica como tapones estericos (plugs), que son
    los que mecanicamente impiden el desenhebrado
  - direccion de plegado usada (right / left) y numero de modelo (min1-min3)

La tabla resultante se cruza despues con la validacion geometrica propia
(paso 15): LassoPred propone la topologia y nuestra validacion la comprueba de
forma independiente, lo que evita apoyarse en una sola herramienta.
"""

import argparse
import csv
import glob
import os
import re


def leer_summary(ruta):
    """Lee un summary.csv de LassoPred. El formato ha variado entre versiones,
    de modo que se recogen todas las columnas y se normalizan los nombres."""
    filas = []
    with open(ruta, newline="", errors="ignore") as fh:
        for fila in csv.DictReader(fh):
            # Normalizacion: minusculas y sin espacios, para localizar campos
            norm = {(k or "").strip().lower().replace(" ", "_"): (v or "").strip()
                    for k, v in fila.items()}
            filas.append(norm)
    return filas


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lassopred", required=True,
                    help="directorio results/08_modelos_3d/lassopred")
    ap.add_argument("--candidatos", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    # Secuencia del nucleo y region de cada candidato, para que la tabla final
    # pueda leerse sin tener que abrir otros ficheros
    cands = {}
    with open(args.candidatos, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            cands[r["candidato"]] = r

    sumarios = sorted(glob.glob(os.path.join(args.lassopred, "**", "summary.csv"),
                                recursive=True))
    if not sumarios:
        print(f"[AVISO] no hay summary.csv en {args.lassopred}")

    filas = []
    for s in sumarios:
        # La ruta es .../lassopred/<candidato>_<direccion>/<etiqueta>_<fecha>/...
        rel = os.path.relpath(s, args.lassopred)
        etiqueta = rel.split(os.sep)[0]
        m = re.match(r"(.+)_(right|left)$", etiqueta)
        cand, direccion = (m.group(1), m.group(2)) if m else (etiqueta, "")
        info = cands.get(cand, {})

        for i, f in enumerate(leer_summary(s), start=1):
            fila = {
                "candidato": cand,
                "region": info.get("region", ""),
                "nucleo": info.get("core", ""),
                "longitud_nucleo": info.get("longitud_core", ""),
                "direccion_plegado": direccion,
                "modelo": f.get("structure") or f.get("name") or f"min{i}",
                # Los nombres de campo se buscan con varias alternativas porque
                # cambian entre versiones de LassoPred
                "anillo_len": (f.get("ring_length") or f.get("ring_len") or
                               f.get("ring") or ""),
                "bucle_len": (f.get("loop_length") or f.get("loop_len") or
                              f.get("loop") or ""),
                "cola_len": (f.get("tail_length") or f.get("tail_len") or
                             f.get("tail") or ""),
                "posicion_isopeptido": (f.get("iso_position") or f.get("iso_pos") or
                                        f.get("isopeptide_position") or ""),
                "residuo_cierre": (f.get("iso_residue") or f.get("iso_aa") or ""),
                "tapones": (f.get("plug") or f.get("plugs") or
                            f.get("plug_residues") or ""),
                "ruta_summary": rel,
            }
            # La cola se DEDUCE: el summary.csv de LassoPred solo trae "Ring
            # Length" y "Loop Length", de modo que 'cola_len' quedaba vacia en
            # las 18 filas y el panel D de la Fig. 7 dibujaba una barra de
            # altura cero rotulada "Cola". Por definicion del lazopeptido el
            # nucleo se reparte en anillo + bucle + cola, asi que la cola es el
            # resto. Solo se calcula cuando los tres valores son numeros, para
            # no inventar un cero cuando falte alguno.
            if not fila["cola_len"]:
                try:
                    resto = (int(fila["longitud_nucleo"]) - int(fila["anillo_len"])
                             - int(fila["bucle_len"]))
                    fila["cola_len"] = str(resto) if resto >= 0 else ""
                except (TypeError, ValueError):
                    pass

            # Modelos .pdb asociados a esta ejecucion
            carpeta = os.path.dirname(s)
            pdbs = sorted(glob.glob(os.path.join(carpeta, "min[0-9].pdb")))
            fila["modelos_pdb"] = ",".join(os.path.basename(p) for p in pdbs)
            filas.append(fila)

    cols = ["candidato", "region", "nucleo", "longitud_nucleo", "direccion_plegado",
            "modelo", "anillo_len", "bucle_len", "cola_len", "posicion_isopeptido",
            "residuo_cierre", "tapones", "modelos_pdb", "ruta_summary"]
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader(); w.writerows(filas)

    print(f"[OK] {len(filas)} anotaciones de LassoPred -> {args.out}")


if __name__ == "__main__":
    main()
