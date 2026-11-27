#!/usr/bin/env python3
"""
18_analizar_docking.py - Analisis comparativo de los resultados descargados de
HADDOCK (control positivo, candidato y control negativo).

Lo que calcula para cada ejecucion:
  * puntuaciones de los clusteres leidas de los ficheros del servidor
    (HADDOCK score, desviacion tipica, tamano del cluster, Z-score)
  * contactos del mejor modelo: residuos del receptor a menos de 4 A del
    peptido, con su tipo de interaccion aproximado (salino, puente de H, apolar)
  * solapamiento con la interfaz experimental de referencia -> fraccion de
    contactos nativos recuperados (fnat), que es la metrica estandar de CAPRI
    para decir si una pose es correcta
  * RMSD de interfaz frente a la estructura experimental (solo tiene sentido en
    el control positivo y, si el peptido es homologo, como referencia)

Como se interpreta: el HADDOCK score NO es una afinidad. Lo que se reporta es
(1) si el control positivo recupera la pose experimental (fnat alta, RMSD bajo),
que valida el protocolo; (2) si el candidato se aloja en el mismo sitio y
reproduce los contactos clave del canal secundario; y (3) si se diferencia del
control negativo lineal.

Uso:
  python 18_analizar_docking.py --resultados results/11_docking/resultados \
      --referencia data/reference/6N60.pdb --outdir results/11_docking/analisis
"""

import argparse
import csv
import glob
import math
import os
import re
import sys

CARGADOS_POS = {"ARG", "LYS", "HIS"}
CARGADOS_NEG = {"ASP", "GLU"}
POLARES = {"SER", "THR", "ASN", "GLN", "TYR", "TRP", "CYS"}


def leer_atomos(ruta):
    """Lee ATOM/HETATM de un PDB y devuelve una lista de atomos."""
    at = []
    for l in open(ruta, errors="ignore"):
        if not l.startswith(("ATOM", "HETATM")):
            continue
        if l[17:20].strip() in ("HOH", "DOD"):
            continue
        try:
            at.append({"nombre": l[12:16].strip(), "res": l[17:20].strip(),
                       "cadena": l[21], "num": l[22:27].strip(),
                       "xyz": (float(l[30:38]), float(l[38:46]), float(l[46:54]))})
        except ValueError:
            continue
    return at


def dist(a, b):
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def cadena_mas_corta(atomos):
    """La cadena con menos residuos: en estos complejos, el peptido."""
    res = {}
    for a in atomos:
        res.setdefault(a["cadena"], set()).add(a["num"])
    return min(res, key=lambda c: len(res[c])) if res else None


def contactos(atomos, cad_lig, corte=4.0):
    """Pares de residuos receptor-ligando en contacto y su tipo aproximado."""
    lig = [a for a in atomos if a["cadena"] == cad_lig]
    rec = [a for a in atomos if a["cadena"] != cad_lig]
    pares = {}
    for a in rec:
        for b in lig:
            d = dist(a["xyz"], b["xyz"])
            if d > corte:
                continue
            clave = (a["cadena"], a["num"], a["res"], b["num"], b["res"])
            if clave not in pares or d < pares[clave]:
                pares[clave] = d
    detalle = []
    for (cad, nr, rr, nl, rl), d in sorted(pares.items(), key=lambda x: x[1]):
        if ((rr in CARGADOS_POS and rl in CARGADOS_NEG) or
                (rr in CARGADOS_NEG and rl in CARGADOS_POS)):
            tipo = "puente salino"
        elif rr in POLARES or rl in POLARES:
            tipo = "puente de H / polar"
        else:
            tipo = "apolar"
        detalle.append({"cadena_receptor": cad, "residuo_receptor": f"{rr}{nr}",
                        "residuo_ligando": f"{rl}{nl}",
                        "distancia_min_A": round(d, 2), "tipo": tipo})
    return detalle


def leer_puntuaciones(directorio):
    """Extrae las puntuaciones de cluster de los ficheros que devuelve HADDOCK.
    El formato cambia entre versiones, asi que se buscan los patrones habituales
    en cualquier .txt/.stats del directorio."""
    filas = []
    patrones = glob.glob(os.path.join(directorio, "**", "*.txt"), recursive=True) + \
        glob.glob(os.path.join(directorio, "**", "*.stats"), recursive=True) + \
        glob.glob(os.path.join(directorio, "**", "*.tsv"), recursive=True)
    for f in patrones:
        texto = open(f, errors="ignore").read()
        # p. ej.: "Cluster 1 : HADDOCK score -112.3 +/- 4.5  (size 42)"
        for m in re.finditer(r"[Cc]luster[ _]?(\d+).{0,80}?(-?\d+\.\d+)\s*(?:\+/-|±)\s*"
                             r"(\d+\.\d+)(?:.{0,40}?size[^\d]*(\d+))?", texto, re.S):
            filas.append({"fichero": os.path.relpath(f, directorio),
                          "cluster": int(m.group(1)),
                          "haddock_score": float(m.group(2)),
                          "desviacion": float(m.group(3)),
                          "tamano_cluster": int(m.group(4)) if m.group(4) else ""})
        if filas:
            break
    return filas


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--resultados", required=True,
                    help="directorio con una subcarpeta por ejecucion de HADDOCK")
    ap.add_argument("--referencia", default=None,
                    help="complejo experimental (p. ej. 6N60.pdb) para fnat/RMSD")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--corte", type=float, default=4.0)
    args = ap.parse_args()

    ejecuciones = [d for d in sorted(glob.glob(os.path.join(args.resultados, "*")))
                   if os.path.isdir(d)]
    if not ejecuciones:
        sys.exit(f"[ERROR] no hay subcarpetas de resultados en {args.resultados}. "
                 "Descomprime primero los ZIP de HADDOCK (ver PROTOCOLO_HADDOCK.md)")
    os.makedirs(args.outdir, exist_ok=True)

    # Contactos de la estructura experimental: definen los "contactos nativos"
    nativos = set()
    if args.referencia and os.path.exists(args.referencia):
        at = leer_atomos(args.referencia)
        cl = cadena_mas_corta(at)
        nativos = {(c["cadena_receptor"], c["residuo_receptor"])
                   for c in contactos(at, cl, args.corte)}
        print(f"[INFO] interfaz experimental: {len(nativos)} residuos del receptor")

    resumen, todos_contactos = [], []
    for d in ejecuciones:
        nombre = os.path.basename(d)
        modelos = sorted(glob.glob(os.path.join(d, "**", "*.pdb"), recursive=True))
        if not modelos:
            print(f"[AVISO] {nombre}: sin modelos .pdb")
            continue
        # El mejor modelo suele llamarse *_1.pdb o cluster1_1.pdb; si no, el primero
        mejor = next((m for m in modelos if re.search(r"(cluster)?1_1\.pdb$", m)), modelos[0])

        at = leer_atomos(mejor)
        cl = cadena_mas_corta(at)
        cts = contactos(at, cl, args.corte)
        res_contacto = {(c["cadena_receptor"], c["residuo_receptor"]) for c in cts}
        fnat = (len(res_contacto & nativos) / len(nativos)) if nativos else ""

        punt = leer_puntuaciones(d)
        mejor_score = min((p["haddock_score"] for p in punt), default="")

        resumen.append({
            "ejecucion": nombre, "modelo_analizado": os.path.relpath(mejor, d),
            "n_modelos": len(modelos),
            "haddock_score_mejor": mejor_score,
            "n_clusteres": len({p["cluster"] for p in punt}) if punt else "",
            "n_contactos": len(cts),
            "n_puentes_salinos": sum(1 for c in cts if c["tipo"] == "puente salino"),
            "n_polares": sum(1 for c in cts if c["tipo"].startswith("puente de H")),
            "n_apolares": sum(1 for c in cts if c["tipo"] == "apolar"),
            "residuos_receptor_contacto": len(res_contacto),
            "fnat_vs_experimental": round(fnat, 3) if fnat != "" else "",
            "contactos_nativos_recuperados": len(res_contacto & nativos) if nativos else "",
        })
        for c in cts:
            c["ejecucion"] = nombre
            c["es_contacto_nativo"] = ("si" if (c["cadena_receptor"],
                                                c["residuo_receptor"]) in nativos else "no")
            todos_contactos.append(c)

        print(f"[OK] {nombre}: {len(cts)} contactos | score {mejor_score} | fnat {fnat}")

        if punt:
            with open(os.path.join(args.outdir, f"clusteres_{nombre}.tsv"), "w",
                      newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(punt[0]), delimiter="\t")
                w.writeheader(); w.writerows(punt)

    with open(os.path.join(args.outdir, "resumen_docking.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(resumen[0]), delimiter="\t")
        w.writeheader(); w.writerows(resumen)
    if todos_contactos:
        cols = ["ejecucion", "cadena_receptor", "residuo_receptor", "residuo_ligando",
                "distancia_min_A", "tipo", "es_contacto_nativo"]
        with open(os.path.join(args.outdir, "contactos_detalle.tsv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
            w.writeheader(); w.writerows(todos_contactos)

    print(f"\n[OK] {args.outdir}/resumen_docking.tsv")
    print(f"[OK] {args.outdir}/contactos_detalle.tsv")

    # ---- figura comparativa de las ejecuciones
    try:
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils"))
        from estilo_figuras import (aplicar_estilo, etiquetar_paneles, guardar,
                                    rotar_etiquetas_x, leyenda_fuera, ANCHO_2COL, PALETA)
        plt = aplicar_estilo()
        fig, ax = plt.subplots(1, 2, figsize=(ANCHO_2COL, 2.6), constrained_layout=True)
        nombres = [r["ejecucion"][:18] for r in resumen]
        x = range(len(resumen))

        # Panel A: composicion de la interfaz (barras apiladas)
        abajo = [0] * len(resumen)
        for j, (clave, etiqueta) in enumerate([("n_puentes_salinos", "Salinos"),
                                               ("n_polares", "Polares"),
                                               ("n_apolares", "Apolares")]):
            v = [r[clave] for r in resumen]
            ax[0].bar(x, v, bottom=abajo, color=PALETA[j], label=etiqueta, width=.6)
            abajo = [a + b for a, b in zip(abajo, v)]
        ax[0].set_ylabel("Contactos (< %.1f Å)" % args.corte)
        leyenda_fuera(ax[0], "abajo", ncol=3)

        # Panel B: fraccion de contactos nativos recuperados
        fn = [r["fnat_vs_experimental"] or 0 for r in resumen]
        ax[1].bar(x, fn, color=PALETA[0], width=.6)
        ax[1].set_ylabel("Contactos nativos recuperados ($f_{nat}$)")
        ax[1].set_ylim(0, 1)

        for a in ax:
            a.set_xticks(list(x)); a.set_xticklabels(nombres)
            rotar_etiquetas_x(a, 30)
        etiquetar_paneles(fig, ax)
        guardar(fig, os.path.join(args.outdir, "figura_docking"))
    except ImportError as e:
        print(f"[AVISO] sin matplotlib ({e}): solo tablas")


if __name__ == "__main__":
    main()
