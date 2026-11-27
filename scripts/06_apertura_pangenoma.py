#!/usr/bin/env python3
"""
06_apertura_pangenoma.py - Curvas de rarefaccion y cuantificacion estadistica
del grado de apertura del pangenoma de la especie analizada
(en este TFM, Salinibacter ruber).

¿Que anade respecto a "dibujar la curva"? La memoria afirma que el pangenoma de
S. ruber es abierto. Afirmarlo a partir de una curva dibujada es descriptivo; lo
que se hace aqui es cuantificarlo con dos modelos clasicos y dar intervalos de
confianza, de modo que la afirmacion sea contrastable y publicable:

  1. Rarefaccion por remuestreo: para cada tamano de muestra n = 1..N se toman
     --permutaciones ordenes aleatorios de genomas y se calcula el tamano del
     pangenoma (union de clusteres de genes) y del genoma nucleo (interseccion).
     Se reportan mediana e intervalo de percentiles 2,5-97,5.

  2. Ley de Heaps (Tettelin et al., 2005): n_nuevos(n) = k * n^(-alpha).
     alpha < 1  -> pangenoma ABIERTO (cada genoma nuevo sigue aportando genes)
     alpha > 1  -> pangenoma CERRADO
     Equivalentemente, tamano del pangenoma ~ k * n^gamma con gamma = 1 - alpha.

  3. Ajuste exponencial del genoma nucleo: core(n) = A * exp(-n/tau) + C,
     donde C estima el tamano asintotico del nucleo.

Entrada: matriz de presencia/ausencia de clusteres de genes. Admite
  - el resumen de anvi'o  (results/03_pangenome/resumen/*gene_clusters_summary.txt[.gz])
  - o cualquier TSV con columnas gene_cluster_id / genome_name
  - o una matriz binaria (filas = clusteres, columnas = genomas)

Uso:
  python 06_apertura_pangenoma.py \
      --resumen results/03_pangenome/resumen/*gene_clusters_summary.txt.gz \
      --outdir  results/03_pangenome/apertura --permutaciones 100 --semilla 2026
"""

import argparse
import csv
import gzip
import os
import random
import sys


def abrir(ruta):
    return gzip.open(ruta, "rt") if ruta.endswith(".gz") else open(ruta)


def cargar_presencia(ruta):
    """Devuelve {genoma: set(clusteres)} a partir del resumen de anvi'o o de un
    TSV largo equivalente. Se detectan los nombres de columna habituales."""
    pres = {}
    with abrir(ruta) as fh:
        lector = csv.DictReader(fh, delimiter="\t")
        campos = lector.fieldnames or []
        col_gc = next((c for c in campos if c in
                       ("gene_cluster_id", "gene_cluster", "cluster_id")), None)
        col_gen = next((c for c in campos if c in
                        ("genome_name", "genome", "sample_id")), None)
        if not (col_gc and col_gen):
            raise SystemExit("[ERROR] No encuentro las columnas de cluster y genoma "
                             f"en {ruta}. Columnas vistas: {campos[:10]}")
        for fila in lector:
            # Una fila por gen: el mismo cluster aparece en varios genomas
            pres.setdefault(fila[col_gen], set()).add(fila[col_gc])
    return pres


def cargar_matriz(ruta):
    """Alternativa: matriz binaria filas=clusteres, columnas=genomas."""
    pres = {}
    with abrir(ruta) as fh:
        lector = csv.reader(fh, delimiter="\t")
        cabecera = next(lector)
        genomas = cabecera[1:]
        for g in genomas:
            pres[g] = set()
        for fila in lector:
            gc = fila[0]
            for g, v in zip(genomas, fila[1:]):
                try:
                    presente = float(v) > 0
                except ValueError:
                    presente = bool(v.strip())
                if presente:
                    pres[g].add(gc)
    return pres


def rarefaccion(pres, permutaciones, semilla):
    """Remuestreo sin reemplazo del orden de los genomas.
    Devuelve, por tamano de muestra n: listas de tamanos de pangenoma, de nucleo
    y de genes nuevos aportados por el genoma n-esimo."""
    rng = random.Random(semilla)
    genomas = sorted(pres)
    N = len(genomas)
    pan = {n: [] for n in range(1, N + 1)}
    core = {n: [] for n in range(1, N + 1)}
    nuevos = {n: [] for n in range(1, N + 1)}

    for _ in range(permutaciones):
        orden = genomas[:]
        rng.shuffle(orden)
        acum_union, acum_inter = set(), None
        for n, g in enumerate(orden, start=1):
            antes = len(acum_union)
            acum_union |= pres[g]
            acum_inter = set(pres[g]) if acum_inter is None else (acum_inter & pres[g])
            pan[n].append(len(acum_union))
            core[n].append(len(acum_inter))
            nuevos[n].append(len(acum_union) - antes)
    return pan, core, nuevos


def percentil(valores, p):
    """Percentil por interpolacion lineal (evita depender de numpy/scipy)."""
    if not valores:
        return 0.0
    v = sorted(valores)
    k = (len(v) - 1) * p
    f, c = int(k), min(int(k) + 1, len(v) - 1)
    return v[f] + (v[c] - v[f]) * (k - f)


def ajuste_potencia(xs, ys):
    """Regresion lineal de log(y) sobre log(x): y = k * x^b.
    Devuelve (k, b, R2). Se usa para la ley de Heaps y para pan(n) ~ k*n^gamma."""
    import math
    pares = [(math.log(x), math.log(y)) for x, y in zip(xs, ys) if x > 0 and y > 0]
    if len(pares) < 3:
        return float("nan"), float("nan"), float("nan")
    n = len(pares)
    sx = sum(p[0] for p in pares); sy = sum(p[1] for p in pares)
    sxx = sum(p[0] ** 2 for p in pares); sxy = sum(p[0] * p[1] for p in pares)
    denom = n * sxx - sx * sx
    if denom == 0:
        return float("nan"), float("nan"), float("nan")
    b = (n * sxy - sx * sy) / denom
    a = (sy - b * sx) / n
    my = sy / n
    sst = sum((p[1] - my) ** 2 for p in pares)
    sse = sum((p[1] - (a + b * p[0])) ** 2 for p in pares)
    r2 = 1 - sse / sst if sst else float("nan")
    return math.exp(a), b, r2


def ajuste_core_exponencial(xs, ys):
    """core(n) = A*exp(-n/tau) + C ajustado por busqueda en rejilla sobre tau
    (lineal en A y C dado tau). Devuelve (A, tau, C, R2)."""
    import math
    mejor = (float("nan"),) * 4
    mejor_sse = float("inf")
    for tau in [t / 10 for t in range(5, 2001)]:
        e = [math.exp(-x / tau) for x in xs]
        n = len(xs)
        se = sum(e); see = sum(v * v for v in e)
        sy = sum(ys); sey = sum(v * y for v, y in zip(e, ys))
        den = n * see - se * se
        if abs(den) < 1e-12:
            continue
        A = (n * sey - se * sy) / den
        C = (sy - A * se) / n
        sse = sum((y - (A * v + C)) ** 2 for v, y in zip(e, ys))
        if sse < mejor_sse:
            my = sy / n
            sst = sum((y - my) ** 2 for y in ys)
            mejor_sse = sse
            mejor = (A, tau, C, 1 - sse / sst if sst else float("nan"))
    return mejor


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--resumen", help="resumen de anvi'o o TSV largo cluster/genoma")
    ap.add_argument("--matriz", help="alternativa: matriz binaria clusteres x genomas")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--permutaciones", type=int, default=100)
    ap.add_argument("--semilla", type=int, default=2026)
    args = ap.parse_args()

    if not (args.resumen or args.matriz):
        sys.exit("[ERROR] indica --resumen o --matriz")

    pres = cargar_presencia(args.resumen) if args.resumen else cargar_matriz(args.matriz)
    N = len(pres)
    if N < 3:
        sys.exit(f"[ERROR] solo {N} genomas: la curva de rarefaccion no es informativa")
    os.makedirs(args.outdir, exist_ok=True)
    print(f"[INFO] {N} genomas | {len(set().union(*pres.values()))} clusteres de genes totales")

    pan, core, nuevos = rarefaccion(pres, args.permutaciones, args.semilla)

    # ---- tabla de la curva (es la que se grafica en la memoria)
    curva = os.path.join(args.outdir, "curva_rarefaccion.tsv")
    with open(curva, "w") as fh:
        fh.write("n_genomas\tpan_mediana\tpan_p2.5\tpan_p97.5\t"
                 "core_mediana\tcore_p2.5\tcore_p97.5\tnuevos_mediana\n")
        for n in range(1, N + 1):
            fh.write("\t".join(f"{v:.2f}" if isinstance(v, float) else str(v) for v in [
                n,
                percentil(pan[n], .5), percentil(pan[n], .025), percentil(pan[n], .975),
                percentil(core[n], .5), percentil(core[n], .025), percentil(core[n], .975),
                percentil(nuevos[n], .5)]) + "\n")

    # ---- ajustes y clasificacion del pangenoma
    xs = list(range(2, N + 1))
    ys_nuevos = [percentil(nuevos[n], .5) for n in xs]
    k_h, b_h, r2_h = ajuste_potencia(xs, ys_nuevos)
    alpha = -b_h                        # Heaps: n_nuevos = k * n^(-alpha)

    xs_pan = list(range(1, N + 1))
    ys_pan = [percentil(pan[n], .5) for n in xs_pan]
    k_p, gamma, r2_p = ajuste_potencia(xs_pan, ys_pan)

    A, tau, C, r2_c = ajuste_core_exponencial(xs_pan, [percentil(core[n], .5) for n in xs_pan])

    veredicto = ("ABIERTO" if alpha < 1 else "CERRADO")
    resumen = os.path.join(args.outdir, "parametros_apertura.tsv")
    with open(resumen, "w") as fh:
        fh.write("parametro\tvalor\tinterpretacion\n")
        fh.write(f"n_genomas\t{N}\t-\n")
        fh.write(f"pangenoma_total\t{len(set().union(*pres.values()))}\tclusteres de genes\n")
        fh.write(f"core_estricto\t{percentil(core[N], .5):.0f}\tpresente en los {N} genomas\n")
        fh.write(f"heaps_k\t{k_h:.3f}\tconstante del ajuste\n")
        fh.write(f"heaps_alpha\t{alpha:.4f}\tpangenoma {veredicto} (alpha<1 = abierto)\n")
        fh.write(f"heaps_R2\t{r2_h:.4f}\tbondad del ajuste\n")
        fh.write(f"pan_gamma\t{gamma:.4f}\tpan(n) ~ k*n^gamma; gamma>0 = crece\n")
        fh.write(f"pan_R2\t{r2_p:.4f}\t-\n")
        fh.write(f"core_asintotico_C\t{C:.0f}\tnucleo estimado a n -> infinito\n")
        fh.write(f"core_tau\t{tau:.2f}\tgenomas para decaer 1/e\n")
        fh.write(f"core_R2\t{r2_c:.4f}\t-\n")
        fh.write(f"genes_nuevos_por_genoma_en_N\t{percentil(nuevos[N], .5):.1f}\t"
                 "aporte del ultimo genoma anadido\n")

    print(f"[OK] curva      -> {curva}")
    print(f"[OK] parametros -> {resumen}")
    print(f"[RESULTADO] alpha de Heaps = {alpha:.3f} (R2={r2_h:.3f}) -> pangenoma {veredicto}")

    # ---- figura (si matplotlib esta disponible en el entorno)
    # El estilo comun (scripts/utils/estilo_figuras.py) garantiza que no haya
    # texto solapado: usa constrained_layout, etiqueta los paneles FUERA del
    # area de datos y exporta con los margenes ajustados.
    try:
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils"))
        from estilo_figuras import (aplicar_estilo, etiquetar_paneles, guardar,
                                    ANCHO_2COL)
        plt = aplicar_estilo()

        # Dos paneles en una figura de doble columna; constrained_layout reparte
        # el espacio para que etiquetas de eje y leyendas no se pisen.
        fig, ax = plt.subplots(1, 2, figsize=(ANCHO_2COL, 2.9), constrained_layout=True)
        ns = list(range(1, N + 1))
        pm = [percentil(pan[n], .5) for n in ns]
        pl = [percentil(pan[n], .025) for n in ns]
        pu = [percentil(pan[n], .975) for n in ns]
        cm = [percentil(core[n], .5) for n in ns]
        cl = [percentil(core[n], .025) for n in ns]
        cu = [percentil(core[n], .975) for n in ns]

        # Panel A: curvas de rarefaccion con banda del 95 % de los remuestreos
        ax[0].fill_between(ns, pl, pu, alpha=.22, lw=0)
        ax[0].plot(ns, pm, label="Pangenoma")
        ax[0].fill_between(ns, cl, cu, alpha=.22, lw=0)
        ax[0].plot(ns, cm, label="Genoma nucleo")
        ax[0].set_xlabel("Numero de genomas")
        ax[0].set_ylabel("Clusteres de genes")
        ax[0].set_xlim(1, N)
        # Leyenda dentro pero en la zona vacia del panel (centro-derecha), sin
        # marco: no tapa las curvas, que ocupan la diagonal y la parte baja.
        ax[0].legend(loc="center right")

        # Panel B: ley de Heaps en escala log-log
        ax[1].plot(xs, ys_nuevos, "o", mfc="none", label="Genes nuevos (mediana)")
        ax[1].plot(xs, [k_h * x ** (-alpha) for x in xs],
                   label=f"Heaps  $\\alpha$ = {alpha:.3f}  ($R^2$ = {r2_h:.3f})")
        ax[1].set_xscale("log"); ax[1].set_yscale("log")
        ax[1].set_xlabel("Numero de genomas")
        ax[1].set_ylabel("Genes nuevos aportados")
        ax[1].legend(loc="lower left")

        # Las etiquetas (A) y (B) van en el margen, no sobre la grafica: asi se
        # evita el solapamiento tipico de poner titulos encima de cada panel.
        etiquetar_paneles(fig, ax)
        guardar(fig, os.path.join(args.outdir, "figura_rarefaccion"))
    except ImportError as e:
        print(f"[AVISO] sin matplotlib ({e}): se han generado solo las tablas")


if __name__ == "__main__":
    main()
