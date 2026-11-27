#!/usr/bin/env python3
"""
residuos_interfaz.py - Deriva los residuos activos y pasivos para las
restricciones ambiguas de interaccion (AIR) de HADDOCK a partir de un complejo
experimental.

Idea: en lugar de adivinar donde se une el peptido, se toma la interfaz REAL de
la estructura cristalografica/crio-EM (los residuos del enzima a menos de
--corte angstroms del peptido). Esto ancla el docking en evidencia experimental
y es lo que permite usar la misma definicion de sitio en las tres ejecuciones
(control positivo, candidato y control negativo), de modo que sus puntuaciones
sean comparables.

Salida: TSV con cadena, numero de residuo, nombre, distancia minima y si se
clasifica como activo (contacto directo) o pasivo (segunda capa, < corte + 4 A).
"""

import argparse
import math

NUCLEOTIDOS = {"DA", "DT", "DG", "DC", "A", "U", "G", "C"}
DESCARTAR = {"HOH", "DOD", "GOL", "EDO", "SO4", "PO4", "ACT", "PEG"}


def leer_atomos(ruta):
    atomos = []
    for l in open(ruta, errors="ignore"):
        if not l.startswith(("ATOM", "HETATM")):
            continue
        res = l[17:20].strip()
        if res in DESCARTAR:
            continue
        try:
            atomos.append({
                "cadena": l[21], "res": res, "num": l[22:27].strip(),
                "nucleico": res in NUCLEOTIDOS,
                "xyz": (float(l[30:38]), float(l[38:46]), float(l[46:54])),
            })
        except ValueError:
            continue
    return atomos


def dist(a, b):
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pdb", required=True)
    ap.add_argument("--cadena-ligando", default="auto")
    ap.add_argument("--corte", type=float, default=5.0,
                    help="distancia maxima para considerar contacto directo (A)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    atomos = leer_atomos(args.pdb)

    # Cadena del peptido: la proteica con menos residuos
    por_cadena = {}
    for a in atomos:
        if a["nucleico"]:
            continue
        por_cadena.setdefault(a["cadena"], set()).add(a["num"])
    if args.cadena_ligando != "auto":
        cad_lig = args.cadena_ligando
    else:
        cad_lig = min(por_cadena, key=lambda c: len(por_cadena[c]))
    print(f"[INFO] cadena del ligando: {cad_lig} ({len(por_cadena[cad_lig])} residuos)")

    lig = [a for a in atomos if a["cadena"] == cad_lig]
    rec = [a for a in atomos if a["cadena"] != cad_lig]

    # Distancia minima de cada residuo del receptor al ligando
    minimas = {}
    for a in rec:
        clave = (a["cadena"], a["num"], a["res"])
        mejor = minimas.get(clave, 1e9)
        for b in lig:
            d = dist(a["xyz"], b["xyz"])
            if d < mejor:
                mejor = d
        minimas[clave] = mejor

    activos = pasivos = 0
    with open(args.out, "w") as fh:
        fh.write("cadena\tnum_residuo\tresiduo\tdistancia_min_A\tclase\n")
        for (cad, num, res), d in sorted(minimas.items(), key=lambda x: x[1]):
            if d <= args.corte:
                clase = "activo"; activos += 1
            elif d <= args.corte + 4:
                clase = "pasivo"; pasivos += 1
            else:
                continue
            fh.write(f"{cad}\t{num}\t{res}\t{d:.2f}\t{clase}\n")

    print(f"[OK] {activos} residuos activos y {pasivos} pasivos -> {args.out}")
    print("[INFO] en el formulario de HADDOCK se pegan los numeros de la columna "
          "num_residuo de los 'activo' (por cadena)")


if __name__ == "__main__":
    main()
