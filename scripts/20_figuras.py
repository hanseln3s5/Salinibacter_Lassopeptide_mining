#!/usr/bin/env python3
"""
20_figuras.py - Genera TODAS las figuras automaticas del trabajo a partir de las
tablas ya producidas por el flujo, con un estilo unico y sin texto solapado.

Cada figura se construye solo si existe su tabla de entrada, de modo que el
script puede ejecutarse en cualquier momento del analisis: va produciendo las
figuras disponibles y avisa de las que aun no lo estan. Las figuras que dependen
de pasos manuales (docking) se generan en su propio script.

Figuras:
  Fig. 1  Calidad y composicion del conjunto de genomas (N50, contigs,
          completitud/contaminacion, longitud)   [tabla S1 + CheckM2]
  Fig. 2  Desreplicacion: distribucion de ANI y tamano de los grupos de clones
  Fig. 3  Curvas de rarefaccion y ley de Heaps  (la genera el paso 06)
  Fig. 4  Catalogo de BGC: clases de producto, regiones por genoma y
          proporcion en borde de contig           [catalogo + tabla S4]
  Fig. 5  Familias de clusteres (GCF): tamano, presencia de referencias MIBiG
          y mapa de presencia/ausencia por cepa
  Fig. 6  Priorizacion: contribucion por criterio y robustez de los pesos
          (la genera el paso 12; aqui se anade la version con la sensibilidad)
  Fig. 7  Precursores: longitud del nucleo, residuo y posicion de cierre,
          tamano de anillo/bucle/cola             [tabla S5 + S6]

Uso:
  python 20_figuras.py --proyecto /mnt/das2/TFM --outdir results/figures
"""

import argparse
import csv
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils"))
from estilo_figuras import (aplicar_estilo, etiquetar_paneles, guardar,  # noqa: E402
                            leyenda_fuera, rotar_etiquetas_x, ANCHO_1COL,
                            ANCHO_2COL, PALETA)

plt = aplicar_estilo()


# --------------------------------------------------------------------- utilidades
def leer(ruta, delim="\t"):
    """Lee un TSV con cabecera; devuelve [] si no existe (figura se omite)."""
    if not ruta or not os.path.exists(ruta):
        return []
    with open(ruta, newline="", errors="ignore") as fh:
        return list(csv.DictReader(fh, delimiter=delim))


def num(x, d=None):
    try:
        return float(x)
    except (TypeError, ValueError):
        return d


def hist(ax, valores, bins=20, color=0, etiqueta=None):
    """Histograma con el estilo del proyecto (barras con borde fino)."""
    ax.hist([v for v in valores if v is not None], bins=bins,
            color=PALETA[color], edgecolor="white", linewidth=0.3, label=etiqueta)


# ------------------------------------------------------------------- figura 1
def fig_calidad(tablas, outdir):
    """Calidad del conjunto de genomas: cuatro paneles independientes."""
    filas = leer(os.path.join(tablas, "tabla_S1_genomas_seleccionados.tsv"))
    if not filas:
        return "Fig. 1 omitida (falta tabla_S1)"

    n50 = [num(r.get("N50")) for r in filas]
    contigs = [num(r.get("n_contigs")) for r in filas]
    comp = [num(r.get("completitud")) for r in filas]
    cont = [num(r.get("contaminacion")) for r in filas]
    longitud = [num(r.get("longitud_total")) for r in filas]

    fig, ax = plt.subplots(2, 2, figsize=(ANCHO_2COL, 4.4), constrained_layout=True)

    # (A) N50 en kilobases: la escala en pb daria etiquetas larguisimas que se
    # solapan en el eje, de modo que se convierte a kb
    hist(ax[0, 0], [v / 1000 for v in n50 if v], color=0)
    ax[0, 0].set_xlabel("N50 (kb)")
    ax[0, 0].set_ylabel("Numero de genomas")

    # (B) numero de contigs en escala logaritmica (muy asimetrico)
    validos = [v for v in contigs if v and v > 0]
    if validos:
        import math
        bordes = [10 ** x for x in
                  [math.log10(min(validos)) + i * (math.log10(max(validos)) -
                   math.log10(min(validos))) / 20 for i in range(21)]] \
            if max(validos) > min(validos) else 20
        ax[0, 1].hist(validos, bins=bordes, color=PALETA[1],
                      edgecolor="white", linewidth=0.3)
        if max(validos) > min(validos):
            ax[0, 1].set_xscale("log")
    ax[0, 1].set_xlabel("Numero de contigs")
    ax[0, 1].set_ylabel("Numero de genomas")

    # (C) completitud frente a contaminacion, con los umbrales marcados
    if any(comp) and any(cont):
        ax[1, 0].scatter([c for c in comp if c is not None],
                         [t for t in cont if t is not None],
                         s=9, color=PALETA[2], alpha=.75, edgecolor="none")
        ax[1, 0].axvline(90, ls="--", lw=.7, color="0.4")
        ax[1, 0].axhline(5, ls="--", lw=.7, color="0.4")
        # Cada umbral se rotula JUNTO A SU PROPIA LINEA y diciendo que mide.
        # Antes habia un unico texto "90 %" colocado en (90,4 , tope del eje Y);
        # como el tope del eje coincide con la linea de contaminacion del 5 %,
        # el rotulo acababa pegado a la linea HORIZONTAL y parecia etiquetarla,
        # de modo que la figura decia que el umbral de contaminacion era 90 %.
        # Ademas el umbral del 5 % se quedaba sin rotular.
        ax[1, 0].text(90.4, ax[1, 0].get_ylim()[0], "completitud ≥ 90 %",
                      ha="left", va="bottom", fontsize=5.5, color="0.3",
                      rotation=90)
        ax[1, 0].text(ax[1, 0].get_xlim()[1], 5, "contaminación ≤ 5 %",
                      ha="right", va="bottom", fontsize=5.5, color="0.3")
    ax[1, 0].set_xlabel("Completitud (%)")
    ax[1, 0].set_ylabel("Contaminacion (%)")

    # (D) longitud del ensamblado en megabases
    hist(ax[1, 1], [v / 1e6 for v in longitud if v], color=3)
    ax[1, 1].set_xlabel("Longitud del ensamblado (Mb)")
    ax[1, 1].set_ylabel("Numero de genomas")

    etiquetar_paneles(fig, ax)
    guardar(fig, os.path.join(outdir, "figura_1_calidad_genomas"))
    plt.close(fig)
    return f"Fig. 1 generada ({len(filas)} genomas)"


# ------------------------------------------------------------------- figura 2
def fig_derreplicacion(tablas, tax, outdir):
    """ANI y grupos de clones: justifica el tamano del conjunto final."""
    filas = leer(os.path.join(tablas, "tabla_S2_taxonomia_ani.tsv"))
    grupos = leer(os.path.join(tax, "grupos_clones.tsv"))
    if not filas:
        return "Fig. 2 omitida (falta tabla_S2)"

    ani = [num(r.get("ani_max_vs_resto")) for r in filas]
    estados = Counter(r.get("estado", "") for r in filas)
    tam_grupos = Counter(int(num(g.get("n_genomas"), 1)) for g in grupos) if grupos else Counter()

    fig, ax = plt.subplots(1, 3, figsize=(ANCHO_2COL, 2.4), constrained_layout=True)

    # (A) distribucion de ANI con el limite de especie. La linea del 95 % va
    # rotulada: sin rotulo, una linea discontinua en una figura no dice nada, y
    # aqui es justo el criterio que delimita la especie.
    hist(ax[0], [v for v in ani if v], bins=25, color=0)
    ax[0].axvline(95, ls="--", lw=.8, color=PALETA[1])
    ax[0].text(95 - 0.2, ax[0].get_ylim()[1], "95 % (límite de especie)",
               ha="right", va="top", fontsize=5.5, color=PALETA[1], rotation=90)
    ax[0].set_xlabel("ANI maximo frente al resto (%)")
    ax[0].set_ylabel("Numero de genomas")

    # (B) destino de cada genoma tras la desreplicacion.
    # OJO: antes solo se dibujaban tres destinos y se omitia 'excluido_por_tope',
    # que son 90 de los 271 genomas evaluados -- la segunda categoria mas
    # numerosa. El panel decia ser "el destino de cada genoma" y escondia un
    # tercio de ellos, de modo que las barras no sumaban el total y el tope de
    # 85 genomas, que es una decision de diseno del trabajo, no aparecia por
    # ningun sitio. Se incluyen los cuatro destinos.
    ETIQUETAS = {"representante": "representante",
                 "clon_redundante": "clon\nredundante",
                 "excluido_por_tope": "excluido\npor el tope\nde 85",
                 "fuera_de_especie": "fuera\nde especie"}
    orden = ("representante", "clon_redundante", "excluido_por_tope",
             "fuera_de_especie")
    claves = [k for k in orden if estados.get(k)]
    colores = {"representante": PALETA[2], "clon_redundante": PALETA[4],
               "excluido_por_tope": PALETA[0], "fuera_de_especie": PALETA[1]}
    barras = ax[1].bar(range(len(claves)), [estados[k] for k in claves],
                       color=[colores[k] for k in claves], width=.6)
    # El numero encima de cada barra: son cuatro valores y el lector los
    # necesita para comprobar que suman los genomas evaluados.
    for barra, k in zip(barras, claves):
        ax[1].annotate(str(estados[k]), (barra.get_x() + barra.get_width() / 2,
                                         barra.get_height()),
                       ha="center", va="bottom", fontsize=5.5,
                       xytext=(0, 1), textcoords="offset points")
    ax[1].set_xticks(range(len(claves)))
    ax[1].set_xticklabels([ETIQUETAS.get(k, k.replace("_", "\n")) for k in claves],
                          fontsize=5.5)
    ax[1].set_ylabel("Numero de genomas")

    # (C) tamano de los grupos de clones
    if tam_grupos:
        xs = sorted(tam_grupos)
        ax[2].bar(xs, [tam_grupos[x] for x in xs], color=PALETA[0], width=.6)
        ax[2].set_xticks(xs)
    ax[2].set_xlabel("Genomas por grupo de clones")
    ax[2].set_ylabel("Numero de grupos")

    etiquetar_paneles(fig, ax)
    guardar(fig, os.path.join(outdir, "figura_2_derreplicacion_ani"))
    plt.close(fig)
    return f"Fig. 2 generada ({len(filas)} genomas evaluados)"


# ------------------------------------------------------------------- figura 4
def fig_catalogo_bgc(prior, tablas, outdir):
    """Catalogo de BGC: clases, regiones por genoma y fragmentacion."""
    cat = leer(os.path.join(prior, "catalogo_bgcs.tsv"))
    if not cat:
        return "Fig. 4 omitida (falta catalogo_bgcs.tsv)"

    clases = Counter()
    clases_borde = Counter()
    por_genoma = Counter()
    for r in cat:
        por_genoma[r["genoma"]] += 1
        borde = str(r.get("contig_edge", "")).lower().startswith("t")
        for p in (r.get("productos") or "desconocido").split(";"):
            p = p.strip() or "desconocido"
            clases[p] += 1
            if borde:
                clases_borde[p] += 1

    top = clases.most_common(12)
    fig, ax = plt.subplots(1, 3, figsize=(ANCHO_2COL, 2.9), constrained_layout=True)

    # (A) clases de producto: barras horizontales, porque los nombres son largos
    # y en vertical se solaparian incluso rotados
    nombres = [k if len(k) <= 22 else k[:20] + "…" for k, _ in top][::-1]
    valores = [v for _, v in top][::-1]
    bordes = [clases_borde[k] for k, _ in top][::-1]
    y = range(len(nombres))
    ax[0].barh(y, valores, color=PALETA[0], height=.68, label="Regiones")
    ax[0].barh(y, bordes, color=PALETA[1], height=.68, label="En borde de contig")
    ax[0].set_yticks(list(y))
    ax[0].set_yticklabels(nombres)
    ax[0].set_xlabel("Numero de regiones")
    ax[0].legend(loc="lower right")

    # (B) regiones por genoma
    hist(ax[1], list(por_genoma.values()), bins=range(0, max(por_genoma.values()) + 2),
         color=2)
    ax[1].set_xlabel("Regiones biosinteticas por genoma")
    ax[1].set_ylabel("Numero de genomas")

    # (C) proporcion en borde de contig por clase (control de fragmentacion)
    pct = [(k, 100 * clases_borde[k] / v) for k, v in top]
    ax[2].bar(range(len(pct)), [p for _, p in pct], color=PALETA[1], width=.65)
    ax[2].set_xticks(range(len(pct)))
    ax[2].set_xticklabels([k if len(k) <= 12 else k[:11] + "…" for k, _ in pct])
    rotar_etiquetas_x(ax[2], 55)
    ax[2].set_ylabel("Regiones en borde de contig (%)")

    etiquetar_paneles(fig, ax)
    guardar(fig, os.path.join(outdir, "figura_4_catalogo_bgc"))
    plt.close(fig)
    return f"Fig. 4 generada ({len(cat)} regiones, {len(clases)} clases)"


# ------------------------------------------------------------------- figura 5
def fig_gcf(prior, outdir):
    """Familias de clusteres y su distribucion por cepa."""
    cat = leer(os.path.join(prior, "catalogo_bgcs.tsv"))
    cat = [r for r in cat if r.get("GCF")]
    if not cat:
        return "Fig. 5 omitida (sin asignaciones de GCF en el catalogo)"

    miembros = Counter(r["GCF"] for r in cat)
    con_mibig = {r["GCF"]: (r.get("GCF_contiene_MIBiG") == "si") for r in cat}
    presencia = defaultdict(set)
    for r in cat:
        presencia[r["GCF"]].add(r["genoma"])
    genomas = sorted({r["genoma"] for r in cat})

    # Nombre legible de cada genoma para el eje X del panel C. El identificador
    # tiene la forma "<accesion>__<cepa>", pero en este conjunto la cepa no se
    # incorporo al identificador y queda como "__NA", de modo que
    # genoma.split("__")[-1] devolvia literalmente "NA" en TODAS las columnas:
    # el panel C salia con el eje entero rotulado "NA". La cepa si esta en la
    # columna 'cepa' del catalogo, asi que se toma de ahi y solo se recurre a
    # la accesion cuando tampoco esa la tiene.
    nombre_cepa = {}
    for r in cat:
        cepa = (r.get("cepa") or "").strip()
        if cepa and cepa.upper() != "NA":
            nombre_cepa.setdefault(r["genoma"], cepa)
    def etiqueta_genoma(g):
        if g in nombre_cepa:
            return nombre_cepa[g][:12]
        sufijo = g.split("__")[-1]
        if sufijo and sufijo.upper() != "NA":
            return sufijo[:12]
        return g.split("__")[0][:12]        # la accesion, como ultimo recurso

    # Las 25 familias mas extendidas: mas filas harian ilegibles las etiquetas
    top = [g for g, _ in sorted(presencia.items(), key=lambda x: -len(x[1]))[:25]]

    fig = plt.figure(figsize=(ANCHO_2COL, 4.6), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.5])
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, :])

    # (A) tamano de las familias
    hist(ax_a, list(miembros.values()),
         bins=range(1, max(miembros.values()) + 2), color=0)
    ax_a.set_xlabel("Clusteres por familia (GCF)")
    ax_a.set_ylabel("Numero de familias")

    # (B) familias con y sin referencia experimental en MIBiG
    n_con = sum(1 for g in miembros if con_mibig.get(g))
    ax_b.bar([0, 1], [n_con, len(miembros) - n_con],
             color=[PALETA[4], PALETA[2]], width=.6)
    ax_b.set_xticks([0, 1])
    ax_b.set_xticklabels(["Con referencia\nen MIBiG", "Sin referencia\n(candidatas)"])
    ax_b.set_ylabel("Numero de familias")

    # (C) mapa de presencia/ausencia: filas = GCF, columnas = genomas
    matriz = [[1 if g in presencia[fam] else 0 for g in genomas] for fam in top]
    ax_c.imshow(matriz, aspect="auto", cmap="Blues", interpolation="nearest",
                vmin=0, vmax=1)
    ax_c.set_yticks(range(len(top)))
    # Etiquetas de familia abreviadas para que quepan sin solaparse
    ax_c.set_yticklabels([t if len(t) <= 16 else t[:15] + "…" for t in top],
                         fontsize=5.5)
    # Con decenas de genomas, mostrar todas las etiquetas del eje X seria
    # ilegible: se rotulan solo cada n cepas
    paso = max(1, len(genomas) // 12)
    ax_c.set_xticks(range(0, len(genomas), paso))
    ax_c.set_xticklabels([etiqueta_genoma(genomas[i])
                          for i in range(0, len(genomas), paso)], fontsize=5.5)
    rotar_etiquetas_x(ax_c, 60)
    ax_c.set_xlabel("Cepas de S. ruber")
    ax_c.set_ylabel("Familia de clusteres (GCF)")

    etiquetar_paneles(fig, [ax_a, ax_b, ax_c])
    guardar(fig, os.path.join(outdir, "figura_5_familias_gcf"))
    plt.close(fig)
    return f"Fig. 5 generada ({len(miembros)} familias, {len(genomas)} genomas)"


# ------------------------------------------------------------------- figura 6
def fig_sensibilidad(prior, outdir):
    """Robustez de la priorizacion frente a la eleccion de pesos."""
    sens = leer(os.path.join(prior, "sensibilidad_pesos.tsv"))
    if not sens:
        return "Fig. 6 omitida (falta sensibilidad_pesos.tsv)"

    sens = sorted(sens, key=lambda r: -num(r.get("frecuencia_top5"), 0))[:12]
    nombres = [r["region"] for r in sens]
    t1 = [num(r.get("frecuencia_top1"), 0) for r in sens]
    t5 = [num(r.get("frecuencia_top5"), 0) for r in sens]

    alto = max(2.0, 0.25 * len(sens) + 0.8)
    fig, ax = plt.subplots(figsize=(ANCHO_2COL, alto), constrained_layout=True)
    y = range(len(nombres))
    ax.barh([v + .18 for v in y], t5, height=.34, color=PALETA[0],
            label="En el top-5")
    ax.barh([v - .18 for v in y], t1, height=.34, color=PALETA[1],
            label="Primer puesto")
    ax.set_yticks(list(y))
    ax.set_yticklabels([n if len(n) <= 26 else "…" + n[-25:] for n in nombres],
                       fontsize=6)
    ax.invert_yaxis()
    ax.set_xlabel("Frecuencia en 1000 juegos de pesos perturbados")
    ax.set_xlim(0, 1)
    leyenda_fuera(ax, "derecha")
    guardar(fig, os.path.join(outdir, "figura_6_sensibilidad_priorizacion"))
    plt.close(fig)
    return f"Fig. 6 generada ({len(sens)} regiones)"


# ------------------------------------------------------------------- figura 7
def fig_precursores(tablas, outdir):
    """Caracteristicas de los precursores y anotacion topologica."""
    prec = leer(os.path.join(tablas, "tabla_S5_precursores.tsv"))
    lp = leer(os.path.join(tablas, "tabla_S6_lassopred.tsv"))
    if not prec:
        return "Fig. 7 omitida (falta tabla_S5)"

    core = [num(r.get("longitud_core")) for r in prec]
    cierre = Counter(f"{r.get('residuo_cierre','')}{r.get('posicion_cierre','')}"
                     for r in prec if r.get("residuo_cierre"))
    anillo = Counter(int(num(r.get("tamano_anillo"), 0)) for r in prec
                     if num(r.get("tamano_anillo")))

    n_paneles = 4 if lp else 3
    fig, ax = plt.subplots(1, n_paneles,
                           figsize=(ANCHO_2COL, 2.4), constrained_layout=True)

    # (A) longitud del nucleo, con el rango esperado sombreado
    hist(ax[0], [v for v in core if v], bins=range(10, 32), color=0)
    ax[0].axvspan(15, 26, color=PALETA[2], alpha=.12, lw=0)
    ax[0].set_xlabel("Longitud del nucleo (aa)")
    ax[0].set_ylabel("Numero de precursores")

    # (B) residuo y posicion de cierre del macrolactama
    top_c = cierre.most_common(8)
    ax[1].bar(range(len(top_c)), [v for _, v in top_c], color=PALETA[1], width=.65)
    ax[1].set_xticks(range(len(top_c)))
    ax[1].set_xticklabels([k for k, _ in top_c])
    rotar_etiquetas_x(ax[1], 45)
    ax[1].set_ylabel("Numero de precursores")
    ax[1].set_xlabel("Residuo de cierre")

    # (C) tamano del anillo
    xs = sorted(anillo)
    ax[2].bar(xs, [anillo[x] for x in xs], color=PALETA[2], width=.6)
    ax[2].set_xticks(xs)
    ax[2].set_xlabel("Tamano del macrolactama (residuos)")
    ax[2].set_ylabel("Numero de precursores")

    # (D) anillo / bucle / cola segun LassoPred, si ya hay modelos
    if lp:
        regiones = ["anillo_len", "bucle_len", "cola_len"]
        medias, etiquetas = [], ["Anillo", "Bucle", "Cola"]
        for k in regiones:
            vals = [num(r.get(k)) for r in lp if num(r.get(k))]
            medias.append(sum(vals) / len(vals) if vals else 0)
        ax[3].bar(range(3), medias, color=[PALETA[0], PALETA[2], PALETA[1]], width=.6)
        ax[3].set_xticks(range(3))
        ax[3].set_xticklabels(etiquetas)
        ax[3].set_ylabel("Longitud media predicha (residuos)")

    etiquetar_paneles(fig, ax)
    guardar(fig, os.path.join(outdir, "figura_7_precursores"))
    plt.close(fig)
    return f"Fig. 7 generada ({len(prec)} precursores)"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--proyecto", default="/mnt/das2/TFM")
    ap.add_argument("--outdir", default=None)
    args = ap.parse_args()

    P = args.proyecto
    tablas = os.path.join(P, "results", "tables")
    prior = os.path.join(P, "results", "06_priorizacion")
    tax = os.path.join(P, "results", "03b_taxonomia")
    outdir = args.outdir or os.path.join(P, "results", "figures")
    os.makedirs(outdir, exist_ok=True)

    mensajes = [
        fig_calidad(tablas, outdir),
        fig_derreplicacion(tablas, tax, outdir),
        fig_catalogo_bgc(prior, tablas, outdir),
        fig_gcf(prior, outdir),
        fig_sensibilidad(prior, outdir),
        fig_precursores(tablas, outdir),
    ]
    print()
    for m in mensajes:
        print(" -", m)
    print(f"\n[OK] figuras en {outdir}")
    print("     (Fig. 3 la genera el paso 06; la del docking, el paso 18)")


if __name__ == "__main__":
    main()
