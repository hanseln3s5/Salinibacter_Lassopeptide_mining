#!/usr/bin/env python3
"""
12_priorizacion_lassopeptidos.py - Priorizacion explicita, ponderada y auditable
de los clusteres candidatos.

Problema que resuelve: cuando la mineria devuelve cientos de regiones, la
decision de "cual se modela" suele quedar escrita en la memoria como una
valoracion cualitativa. Eso no es replicable ni publicable. Aqui la decision se
formaliza en una puntuacion con criterios, pesos y umbrales declarados, se
documenta la contribucion de cada criterio al resultado y se comprueba que el
candidato ganador no depende de los pesos elegidos (analisis de sensibilidad
por remuestreo aleatorio de pesos).

Criterios (cada uno normalizado a [0,1]):
  1. integridad_operon  piezas canonicas del operon RiPP presentes (A,B,C,D)/4
  2. no_borde           1 si la region NO toca el borde de un contig (si lo toca
                        el cluster puede estar truncado; penalizacion fuerte)
  3. novedad_mibig      1 - (similitud con el mejor BGC de MIBiG / 100)
  4. novedad_gcf        1 si su familia (GCF) no contiene ninguna referencia
                        de MIBiG; 0,5 si no tiene familia asignada (ambiguo)
  5. conservacion       fraccion de genomas del conjunto que llevan esa GCF:
                        un cluster conservado es menos probable que sea un
                        artefacto de ensamblado o anotacion
  6. soporte_ortogonal  1 si DeepBGC tambien lo detecta
  7. clase_objetivo     1 si el producto predicho es lassopeptido (el TFM se
                        centra en esta clase por su tratabilidad estructural)
  8. tamano_core        1 si el precursor tiene un nucleo en el rango esperado
                        (15-26 aa); se calcula en el paso 13 y se incorpora si
                        la tabla de precursores esta disponible

Salidas:
  - tabla con la puntuacion desglosada por criterio (trazabilidad total)
  - tabla de los N mejores candidatos
  - analisis de sensibilidad de los pesos
  - figura de barras apiladas con la contribucion de cada criterio
"""

import argparse
import csv
import os
import random
import sys

# Pesos por defecto. Suman 1. La justificacion de cada peso va en Materiales y
# metodos: integridad y no-borde pesan mas porque son condiciones previas a
# cualquier afirmacion de novedad (Bagci et al., 2025).
PESOS = {
    "integridad_operon": 0.22,
    "no_borde": 0.20,
    "novedad_mibig": 0.16,
    "novedad_gcf": 0.12,
    "conservacion": 0.10,
    "soporte_ortogonal": 0.06,
    "clase_objetivo": 0.09,
    "tamano_core": 0.05,
}


def f(x, d=0.0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return d


def calcular_criterios(filas, cores_por_region, n_genomas):
    """Convierte cada fila del catalogo en un vector de criterios en [0,1]."""
    # Conservacion: numero de genomas distintos en los que aparece cada GCF
    genomas_por_gcf = {}
    for r in filas:
        gcf = r.get("GCF") or ""
        if gcf:
            genomas_por_gcf.setdefault(gcf, set()).add(r["genoma"])

    for r in filas:
        borde = str(r.get("contig_edge", "")).lower().startswith("t")
        sim = f(r.get("similitud_conocido_pct"), 0.0)
        gcf = r.get("GCF") or ""
        gcf_mibig = (r.get("GCF_contiene_MIBiG") or "").lower()
        producto = (r.get("productos") or "").lower()
        core_len = cores_por_region.get(r.get("region", ""), None)

        c = {
            "integridad_operon": f(r.get("piezas_operon_presentes"), 0) / 4.0,
            "no_borde": 0.0 if borde else 1.0,
            # La similitud con MIBiG puede venir vacia: sin coincidencia
            # significativa = novedad maxima para este criterio.
            "novedad_mibig": 1.0 - min(max(sim, 0.0), 100.0) / 100.0,
            "novedad_gcf": 1.0 if gcf_mibig == "no" else (0.5 if not gcf else 0.0),
            "conservacion": (len(genomas_por_gcf.get(gcf, ())) / n_genomas) if gcf else 0.0,
            "soporte_ortogonal": 1.0 if (r.get("detectado_deepbgc") == "si") else 0.0,
            "clase_objetivo": 1.0 if "lasso" in producto else (
                0.5 if "ripp" in producto or "thiopeptide" in producto else 0.0),
            "tamano_core": (1.0 if core_len and 15 <= core_len <= 26 else
                            (0.3 if core_len else 0.5)),   # 0,5 = sin informacion
        }
        r["_criterios"] = c
    return filas


def puntuar(filas, pesos):
    for r in filas:
        r["_score"] = sum(pesos[k] * v for k, v in r["_criterios"].items())
    return filas


def sensibilidad(filas, pesos, n=1000, perturbacion=0.35, semilla=2026):
    """Analisis de sensibilidad: se perturban los pesos aleatoriamente (+-35 %),
    se renormalizan y se cuenta con que frecuencia cada region queda en el top-1
    y en el top-5. Un candidato robusto gana con independencia de los pesos."""
    rng = random.Random(semilla)
    top1, top5 = {}, {}
    for _ in range(n):
        p = {k: max(1e-6, v * (1 + rng.uniform(-perturbacion, perturbacion)))
             for k, v in pesos.items()}
        s = sum(p.values())
        p = {k: v / s for k, v in p.items()}
        orden = sorted(filas, key=lambda r: -sum(p[k] * v for k, v in r["_criterios"].items()))
        top1[orden[0]["region"]] = top1.get(orden[0]["region"], 0) + 1
        for r in orden[:5]:
            top5[r["region"]] = top5.get(r["region"], 0) + 1
    return {k: v / n for k, v in top1.items()}, {k: v / n for k, v in top5.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--catalogo", required=True, help="salida del paso 11")
    ap.add_argument("--precursores", default=None,
                    help="tabla del paso 13 con la longitud del nucleo (opcional)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--top", type=int, default=15)
    ap.add_argument("--solo-lasso", action="store_true",
                    help="restringe la priorizacion a regiones de lassopeptido")
    ap.add_argument("--semilla", type=int, default=2026)
    args = ap.parse_args()

    with open(args.catalogo, newline="") as fh:
        filas = list(csv.DictReader(fh, delimiter="\t"))
    if not filas:
        sys.exit("[ERROR] catalogo vacio")

    if args.solo_lasso:
        filas = [r for r in filas if "lasso" in (r.get("productos") or "").lower()]
        if not filas:
            sys.exit("[ERROR] no hay regiones de lassopeptido en el catalogo")

    # Longitud del nucleo por region, si ya se han extraido los precursores
    cores = {}
    if args.precursores and os.path.exists(args.precursores):
        with open(args.precursores, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                try:
                    cores[r["region"]] = len(r.get("secuencia_core", "") or "")
                except KeyError:
                    pass

    n_genomas = len({r["genoma"] for r in filas})
    filas = calcular_criterios(filas, cores, n_genomas)
    filas = puntuar(filas, PESOS)
    filas.sort(key=lambda r: -r["_score"])

    os.makedirs(args.outdir, exist_ok=True)

    # ---- tabla completa con el desglose por criterio
    cols_base = ["genoma", "cepa", "region", "productos", "contig_edge",
                 "piezas_operon_presentes", "similitud_conocido_pct", "mibig_hit",
                 "GCF", "GCF_contiene_MIBiG", "detectado_deepbgc"]
    cols_crit = list(PESOS)
    ruta_todo = os.path.join(args.outdir, "priorizacion_completa.tsv")
    with open(ruta_todo, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols_base + [f"c_{c}" for c in cols_crit] + ["puntuacion", "rango"])
        for i, r in enumerate(filas, start=1):
            w.writerow([r.get(c, "") for c in cols_base]
                       + [f"{r['_criterios'][c]:.3f}" for c in cols_crit]
                       + [f"{r['_score']:.4f}", i])

    # ---- top-N (la tabla que va a Resultados)
    ruta_top = os.path.join(args.outdir, f"top{args.top}_candidatos.tsv")
    with open(ruta_top, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["rango", "genoma", "cepa", "region", "productos",
                    "piezas_operon", "contig_edge", "similitud_MIBiG_pct",
                    "GCF", "GCF_con_MIBiG", "puntuacion"])
        for i, r in enumerate(filas[:args.top], start=1):
            w.writerow([i, r.get("genoma"), r.get("cepa"), r.get("region"),
                        r.get("productos"), r.get("piezas_operon_presentes"),
                        r.get("contig_edge"), r.get("similitud_conocido_pct"),
                        r.get("GCF"), r.get("GCF_contiene_MIBiG"),
                        f"{r['_score']:.4f}"])

    # ---- analisis de sensibilidad
    t1, t5 = sensibilidad(filas, PESOS, semilla=args.semilla)
    ruta_sens = os.path.join(args.outdir, "sensibilidad_pesos.tsv")
    with open(ruta_sens, "w") as fh:
        fh.write("region\tfrecuencia_top1\tfrecuencia_top5\n")
        for reg, v in sorted(t5.items(), key=lambda x: -x[1])[:25]:
            fh.write(f"{reg}\t{t1.get(reg,0):.3f}\t{v:.3f}\n")

    # ---- pesos usados (para que la tabla sea autoexplicativa en el anexo)
    with open(os.path.join(args.outdir, "pesos_criterios.tsv"), "w") as fh:
        fh.write("criterio\tpeso\n")
        for k, v in PESOS.items():
            fh.write(f"{k}\t{v}\n")

    ganador = filas[0]
    print(f"[OK] priorizacion completa -> {ruta_todo}")
    print(f"[OK] top {args.top}        -> {ruta_top}")
    print(f"[OK] sensibilidad          -> {ruta_sens}")
    print(f"[CANDIDATO] {ganador['region']} ({ganador.get('genoma')}) "
          f"score={ganador['_score']:.3f} | robustez top-1="
          f"{t1.get(ganador['region'],0)*100:.1f}% de 1000 juegos de pesos")

    # ---- figura: contribucion de cada criterio en los mejores candidatos
    try:
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils"))
        from estilo_figuras import (aplicar_estilo, guardar, leyenda_fuera,
                                    ANCHO_2COL, PALETA)
        plt = aplicar_estilo()

        top = filas[:min(args.top, 12)]
        # Barras horizontales: los nombres de region son largos y en vertical se
        # solaparian. En horizontal se leen sin rotar y sin recortes.
        etiquetas = [f"{r['region'].split('.')[0][:14]}…r{r['region'][-3:]}" for r in top]
        alto = max(2.2, 0.26 * len(top) + 0.9)
        fig, ax = plt.subplots(figsize=(ANCHO_2COL, alto), constrained_layout=True)

        izquierda = [0.0] * len(top)
        for j, crit in enumerate(PESOS):
            valores = [PESOS[crit] * r["_criterios"][crit] for r in top]
            ax.barh(range(len(top)), valores, left=izquierda, height=0.68,
                    color=PALETA[j % len(PALETA)], edgecolor="none",
                    label=crit.replace("_", " "))
            izquierda = [a + b for a, b in zip(izquierda, valores)]

        ax.set_yticks(range(len(top)))
        ax.set_yticklabels(etiquetas)
        ax.invert_yaxis()                 # el mejor candidato, arriba
        ax.set_xlabel("Puntuacion de priorizacion (contribucion por criterio)")
        ax.set_xlim(0, max(izquierda) * 1.02)
        # Leyenda FUERA del area de datos: con 8 criterios, dentro taparia barras
        leyenda_fuera(ax, "derecha", title="Criterio")
        guardar(fig, os.path.join(args.outdir, "figura_priorizacion"))
    except ImportError as e:
        print(f"[AVISO] sin matplotlib ({e}): solo tablas")


if __name__ == "__main__":
    main()
