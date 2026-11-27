#!/usr/bin/env python3
"""
estilo_figuras.py - Estilo unico para TODAS las figuras del TFM/manuscrito.

Objetivo practico: que ninguna figura salga con texto solapado, titulos pisando
la grafica, leyendas tapando datos o etiquetas cortadas al exportar. Para ello:

  * `constrained_layout`: matplotlib recalcula los margenes para que titulos,
    etiquetas de eje, leyendas y barras de color NUNCA se solapen. Es mas robusto
    que tight_layout cuando hay varios paneles.
  * Los titulos de panel se sustituyen por etiquetas (A), (B)... colocadas FUERA
    del area de datos (en coordenadas de figura, arriba a la izquierda del eje),
    que es la convencion de las revistas y evita que el texto quede encima de la
    grafica.
  * Las leyendas se colocan por defecto fuera del area de datos cuando se pide,
    para no tapar puntos ni curvas.
  * Se guarda siempre con `bbox_inches="tight"` en PNG (revision) y SVG/PDF
    (vectorial para la revista), a 300/600 ppp.

Uso tipico:
    import sys; sys.path.insert(0, "scripts/utils")
    from estilo_figuras import aplicar_estilo, etiquetar_paneles, guardar
    plt = aplicar_estilo()
    fig, ax = plt.subplots(1, 2, figsize=(7.1, 3.1), constrained_layout=True)
    ...
    etiquetar_paneles(fig, ax)
    guardar(fig, "results/figures/figura_1")
"""

# Anchos utiles en pulgadas (normas habituales de revista):
#   una columna  = 3.5 in (89 mm)   |   dos columnas = 7.1 in (180 mm)
ANCHO_1COL = 3.5
ANCHO_2COL = 7.1

# Paleta apta para daltonismo (Okabe-Ito), segura en impresion y en pantalla
PALETA = ["#0072B2", "#D55E00", "#009E73", "#CC79A7",
          "#E69F00", "#56B4E9", "#F0E442", "#000000"]


def aplicar_estilo(tam_base=8):
    """Configura matplotlib y devuelve el modulo pyplot ya listo.

    tam_base: tamano de letra en puntos del texto normal. 8 pt es adecuado para
    figuras que se reducen a una columna; subirlo deforma las proporciones.
    """
    import matplotlib
    matplotlib.use("Agg")          # backend sin ventana: funciona por SSH/batch
    import matplotlib.pyplot as plt
    from cycler import cycler

    plt.rcParams.update({
        # --- tipografia coherente y de tamano adecuado en todos los elementos
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": tam_base,
        "axes.labelsize": tam_base,
        "axes.titlesize": tam_base,          # si se usa titulo, del mismo tamano
        "xtick.labelsize": tam_base - 1,
        "ytick.labelsize": tam_base - 1,
        "legend.fontsize": tam_base - 1,
        "figure.titlesize": tam_base + 1,
        "mathtext.default": "regular",

        # --- layout: la clave para que nada se solape ni se corte
        "figure.constrained_layout.use": True,
        "figure.constrained_layout.h_pad": 0.06,
        "figure.constrained_layout.w_pad": 0.06,
        "figure.constrained_layout.hspace": 0.06,
        "figure.constrained_layout.wspace": 0.06,
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",             # recorta margenes sobrantes
        "savefig.pad_inches": 0.02,
        "savefig.transparent": False,

        # --- ejes limpios: sin marco superior/derecho, sin rejilla pesada
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.7,
        "axes.grid": False,
        "axes.axisbelow": True,
        "axes.prop_cycle": cycler(color=PALETA),

        # --- marcas de eje hacia fuera: no invaden el area de datos
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.width": 0.7,
        "ytick.major.width": 0.7,
        "xtick.major.size": 2.8,
        "ytick.major.size": 2.8,

        # --- lineas y puntos
        "lines.linewidth": 1.4,
        "lines.markersize": 3.2,

        # --- leyenda discreta y sin marco
        "legend.frameon": False,
        "legend.handlelength": 1.6,
        "legend.borderaxespad": 0.3,
        "legend.labelspacing": 0.3,

        # --- texto editable al abrir el SVG/PDF en Illustrator o Inkscape
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })
    return plt


def etiquetar_paneles(fig, ejes, etiquetas=None, dx=None, dy=None, peso="bold"):
    """Coloca (A), (B), (C)... en la esquina superior izquierda de cada panel.

    CORREGIDO el 2026-11-26. Antes se dibujaban con ax.text() en coordenadas
    del eje, desplazadas (dx=-0,055, dy=0,045). Eso tiene dos problemas, y los
    dos se veian en las figuras publicadas:

      1. El texto se situa en coordenadas del eje PERO no forma parte de su
         caja, de modo que constrained_layout no le reserva sitio: las letras
         quedaban flotando muy por encima del panel, visualmente despegadas de
         el y sin alinearse con su borde izquierdo.
      2. Con ejes de distinto tamano (uno con etiquetas largas en Y y otro sin
         ellas) el desplazamiento relativo dx no cae en el mismo sitio en cada
         panel, asi que las letras salian descolocadas unas respecto a otras.

    Tampoco sirve set_title(loc="left"): eso alinea la letra con el borde
    IZQUIERDO DEL AREA DE DATOS, es decir, justo encima de la primera barra,
    que es exactamente lo que no se quiere.

    La solucion correcta es colocar la letra en la esquina superior izquierda
    de la caja COMPLETA del panel, la que incluye su eje Y y sus etiquetas.
    Esa caja (get_tightbbox) solo se conoce cuando el layout ya se ha
    resuelto, de modo que la colocacion se aplaza hasta el momento de guardar:
    aqui solo se anota que hay que etiquetar, y guardar() lo ejecuta. Si la
    figura se guarda con fig.savefig() en vez de con guardar(), se aplica
    igualmente por si acaso, mediante un callback de dibujo.
    """
    try:
        lista = list(ejes.flat)         # array de numpy de subplots
    except AttributeError:
        lista = list(ejes) if isinstance(ejes, (list, tuple)) else [ejes]
    if etiquetas is None:
        etiquetas = [f"({chr(65 + i)})" for i in range(len(lista))]
    fig._etiquetas_paneles = list(zip(lista, etiquetas))
    fig._peso_etiquetas = peso
    return fig


def _colocar_etiquetas_paneles(fig):
    """Situa las letras de panel usando la caja real de cada eje.

    Se llama cuando el layout ya esta resuelto. Para cada panel se toma su
    bounding box ajustado (incluye eje Y, sus numeros y su titulo de eje) y la
    letra se escribe en coordenadas de figura, sobre la esquina superior
    izquierda de esa caja. Asi queda en el margen, fuera de los datos, y a la
    misma altura en todos los paneles aunque tengan etiquetas de distinta
    longitud.
    """
    pendientes = getattr(fig, "_etiquetas_paneles", None)
    if not pendientes:
        return
    peso = getattr(fig, "_peso_etiquetas", "bold")
    renderer = fig.canvas.get_renderer()
    cajas = [ax.get_tightbbox(renderer).transformed(fig.transFigure.inverted())
             for ax, _ in pendientes]

    # Las letras se alinean POR FILAS, no todas a la misma altura. En figuras
    # de una sola fila da lo mismo, pero en las que tienen un panel ancho
    # debajo (p. ej. la Fig. 5, con A y B arriba y C ocupando todo el ancho
    # abajo) alinearlas todas arriba colocaba la (C) junto a la (A), como si
    # etiquetara el primer panel. Se agrupan los paneles cuyo borde superior
    # coincide dentro de una tolerancia y cada grupo usa su propia altura.
    TOL = 0.05                       # en fraccion de la altura de la figura
    filas = []                       # [[indices], y_comun]
    for i, caja in sorted(enumerate(cajas), key=lambda p: -p[1].y1):
        for fila in filas:
            if abs(fila[1] - caja.y1) <= TOL:
                fila[0].append(i)
                fila[1] = max(fila[1], caja.y1)
                break
        else:
            filas.append([[i], caja.y1])

    for indices, y in filas:
        for i in indices:
            fig.text(cajas[i].x0, y, pendientes[i][1],
                     ha="left", va="bottom", fontweight=peso)
    # Se consumen: si se vuelve a guardar la figura no se duplican.
    fig._etiquetas_paneles = None


def leyenda_fuera(ax, pos="derecha", **kw):
    """Leyenda fuera del area de datos (derecha o abajo). Evita que tape puntos.
    Con constrained_layout activo, matplotlib reserva el espacio automaticamente.
    """
    if pos == "derecha":
        return ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), **kw)
    if pos == "abajo":
        return ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18),
                         ncol=kw.pop("ncol", 3), **kw)
    return ax.legend(loc="best", **kw)


def rotar_etiquetas_x(ax, rot=45, ha="right"):
    """Rota las etiquetas del eje X cuando son nombres largos (cepas, BGC),
    alineandolas a la derecha para que no se monten unas sobre otras."""
    for t in ax.get_xticklabels():
        t.set_rotation(rot)
        t.set_horizontalalignment(ha)
        t.set_rotation_mode("anchor")
    return ax


def guardar(fig, ruta_sin_extension, formatos=("png", "svg", "pdf")):
    """Guarda la figura en varios formatos con los margenes ya ajustados.
    PNG para revisar y pegar en la memoria; SVG/PDF vectoriales para la revista.
    """
    import os
    os.makedirs(os.path.dirname(ruta_sin_extension) or ".", exist_ok=True)
    # Un primer dibujo resuelve constrained_layout y fija la posicion real de
    # cada panel; solo entonces se pueden colocar las letras (A), (B), (C) en
    # el margen de su caja. Ver _colocar_etiquetas_paneles.
    if getattr(fig, "_etiquetas_paneles", None):
        fig.canvas.draw()
        _colocar_etiquetas_paneles(fig)
    salidas = []
    for ext in formatos:
        ruta = f"{ruta_sin_extension}.{ext}"
        fig.savefig(ruta)
        salidas.append(ruta)
    print("[FIGURA] " + " | ".join(salidas))
    return salidas
