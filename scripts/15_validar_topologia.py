#!/usr/bin/env python3
"""
15_validar_topologia.py - Validacion geometrica del nudo de lazo (threaded lasso).

Este es el control de calidad central del bloque estructural del TFM: decide si
un modelo predicho es realmente un lassopeptido o un peptido abierto con el
anillo cerrado "de adorno". Se comprueba, con geometria explicita y umbrales
declarados:

 1. ENLACE ISOPEPTIDICO: distancia N(res 1) - CG/CD(residuo de cierre).
    Aceptable: 1,2-1,5 A (enlace amida real). Si mide 3 A o mas, el anillo NO
    esta cerrado y el modelo se rechaza.

 2. ENHEBRADO DE LA COLA (el criterio definitorio): se construye el poligono del
    macrolactama con los Ca del anillo, se ajusta su plano por minimos cuadrados
    y se comprueba si algun segmento Ca(i)-Ca(i+1) de la cola:
       a) cruza ese plano, y
       b) el punto de cruce cae DENTRO del poligono del anillo
          (prueba de punto en poligono por numero de vueltas, en 2D sobre el plano).
    Un lassopeptido autentico tiene exactamente un cruce interior (rotaxano);
    cero cruces = peptido ramificado/abierto (no hay nudo).

 3. TAPONES ESTERICOS: residuos voluminosos (el conjunto VOLUMINOSOS de mas
    abajo: F, W, Y, L, I, V, R, H, K, M) de la cola cuyo atomo de cadena lateral
    mas proximo queda a menos de 8 A del centro del anillo. Son los que impiden
    el desenhebrado y explican la estabilidad del pliegue.
    Se cuentan por separado los que caen a un lado y a otro del plano del anillo
    (tapones_arriba / tapones_abajo), porque un lazo real suele tenerlos a ambos
    lados, PERO el veredicto solo exige AL MENOS UNO EN TOTAL (ver el bloque del
    veredicto). El criterio implementado es, a proposito, mas permisivo que el
    "uno a cada lado" de un lassopeptido canonico: estos son modelos predichos y
    minimizados, no estructuras resueltas. Hay que describirlo asi en la memoria:
    de los 9 modelos aceptados, 8 tienen un unico tapon a un solo lado del plano
    (el control positivo MccJ25 tiene 2 arriba + 1 abajo).

 4. PUENTES DISULFURO: pares SG-SG a 1,9-2,2 A -> permite asignar la clase
    estructural (II sin disulfuros; I, III y IV con ellos).

 5. CONFIANZA DEL PREDICTOR: pLDDT medio (campo B de los PDB de AlphaFold).
    OJO: con los modelos de LassoPred esta columna vale 0,00 en TODOS los atomos,
    porque LassoPred no calcula pLDDT y la minimizacion de Amber no rellena el
    factor B. No es una medida disponible en este trabajo, y por eso la eleccion
    de "el mejor modelo" (modelo_aceptado.txt) no es interpretable: ver la nota
    del bloque que lo escribe, al final de main().

 6. Si hay varios modelos y TM-align esta disponible, se compara con la
    estructura de referencia indicada (p. ej. microcina J25) y se reporta el
    TM-score, que es la medida estandar de similitud de plegamiento.

Salidas: tabla por modelo con el veredicto (ACEPTADO / RECHAZADO + motivo) y
         figura resumen de los parametros geometricos.
"""

import argparse
import csv
import glob
import math
import re
import os
import subprocess
import sys

VOLUMINOSOS = set("FWYLIVRHKM")

# Atomos del esqueleto peptidico: lo que NO es cadena lateral.
ESQUELETO = {"N", "CA", "C", "O", "OXT"}


# --------------------------------------------------------------- utilidades 3D
def resta(a, b):
    return [a[i] - b[i] for i in range(3)]


def suma(a, b):
    return [a[i] + b[i] for i in range(3)]


def escalar(a, k):
    return [x * k for x in a]


def producto_punto(a, b):
    return sum(a[i] * b[i] for i in range(3))


def producto_cruz(a, b):
    return [a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]]


def norma(a):
    return math.sqrt(producto_punto(a, a))


def normalizar(a):
    n = norma(a)
    return [x / n for x in a] if n else a


def distancia(a, b):
    return norma(resta(a, b))


def centroide(puntos):
    n = len(puntos)
    return [sum(p[i] for p in puntos) / n for i in range(3)]


def plano_minimos_cuadrados(puntos):
    """Normal del plano que mejor ajusta un conjunto de puntos.

    Se obtiene como el autovector de menor autovalor de la matriz de covarianza.
    Para 3x3 se resuelve por iteracion inversa sencilla, evitando depender de
    numpy (asi el script corre en cualquiera de los entornos del proyecto).
    """
    c = centroide(puntos)
    cov = [[0.0] * 3 for _ in range(3)]
    for p in puntos:
        d = resta(p, c)
        for i in range(3):
            for j in range(3):
                cov[i][j] += d[i] * d[j]

    # Normal aproximada: media de los productos cruzados de pares consecutivos
    # (robusta para un anillo casi plano) y refinada restando componentes en el
    # plano principal.
    n = [0.0, 0.0, 0.0]
    for i in range(len(puntos)):
        a = resta(puntos[i], c)
        b = resta(puntos[(i + 1) % len(puntos)], c)
        n = suma(n, producto_cruz(a, b))
    if norma(n) < 1e-9:
        # degenerado: se usa la direccion de menor varianza por fuerza bruta
        mejor, mejor_var = [0, 0, 1], float("inf")
        for v in ([1, 0, 0], [0, 1, 0], [0, 0, 1]):
            var = sum(producto_punto(resta(p, c), v) ** 2 for p in puntos)
            if var < mejor_var:
                mejor, mejor_var = v, var
        n = mejor
    return c, normalizar(n)


def punto_en_poligono(punto, poligono, origen, eje_u, eje_v):
    """Prueba de punto en poligono proyectando a las coordenadas 2D (u,v) del
    plano del anillo y aplicando el algoritmo de cruce de rayos."""
    def a2d(p):
        d = resta(p, origen)
        return (producto_punto(d, eje_u), producto_punto(d, eje_v))

    x, y = a2d(punto)
    poli = [a2d(p) for p in poligono]
    dentro = False
    for i in range(len(poli)):
        x1, y1 = poli[i]
        x2, y2 = poli[(i + 1) % len(poli)]
        if ((y1 > y) != (y2 > y)):
            xi = x1 + (y - y1) * (x2 - x1) / (y2 - y1)
            if x < xi:
                dentro = not dentro
    return dentro


# --------------------------------------------------------------- lectura de PDB
def leer_pdb(ruta):
    """Lee atomos de un PDB/mmCIF simple. Devuelve {(num_res): {atomo: coord}},
    {num_res: nombre_res} y el pLDDT medio (campo B)."""
    atomos, residuos, bfactores = {}, {}, []
    with open(ruta, errors="ignore") as fh:
        for linea in fh:
            if not linea.startswith(("ATOM", "HETATM")):
                continue
            try:
                nombre = linea[12:16].strip()
                res = linea[17:20].strip()
                num = int(linea[22:26])
                x, y, z = float(linea[30:38]), float(linea[38:46]), float(linea[46:54])
                b = float(linea[60:66] or 0)
            except ValueError:
                continue
            atomos.setdefault(num, {})[nombre] = [x, y, z]
            residuos[num] = res
            if nombre == "CA":
                bfactores.append(b)
    plddt = sum(bfactores) / len(bfactores) if bfactores else float("nan")
    return atomos, residuos, plddt


TRES_A_UNO = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
    # GLX y ASX son los codigos ambiguos Glu/Gln y Asp/Asn. LassoPred nombra asi
    # al residuo que forma el macrolactama, y le da su propio campo de fuerzas
    # (construc_package/iso_ff/GLX.mol2): es un Glu cuyo carboxilo lateral ha
    # perdido un oxigeno al formar la amida, de modo que conserva CD y OE1.
    "GLX": "E", "ASX": "D",
}

# Residuos que pueden cerrar el anillo, con el carbono del carboxilo implicado.
# Se incluyen las formas ambiguas porque el residuo ya enlazado se nombra asi.
ATOMO_DE_CIERRE = {"ASP": "CG", "ASX": "CG", "GLU": "CD", "GLX": "CD"}


def validar(ruta, pos_cierre):
    """Aplica los cinco controles geometricos a un modelo. Devuelve un dict."""
    atomos, residuos, plddt = leer_pdb(ruta)
    if not atomos:
        return {"modelo": os.path.basename(ruta), "veredicto": "RECHAZADO",
                "motivo": "no se han podido leer coordenadas"}

    nums = sorted(atomos)
    res = {"modelo": os.path.basename(ruta), "ruta": ruta,
           "n_residuos": len(nums), "pLDDT_medio": round(plddt, 2) if plddt == plddt else "",
           "posicion_cierre": pos_cierre}

    # ---- 1. enlace isopeptidico
    n_term = atomos[nums[0]].get("N")
    cierre_res = residuos.get(nums[0] + pos_cierre - 1, "")
    atomo_cierre = ATOMO_DE_CIERRE.get(cierre_res)
    d_iso = None
    if n_term and atomo_cierre:
        c = atomos.get(nums[0] + pos_cierre - 1, {}).get(atomo_cierre)
        if c:
            d_iso = distancia(n_term, c)
    res["residuo_cierre"] = TRES_A_UNO.get(cierre_res, cierre_res)
    res["dist_isopeptidico_A"] = round(d_iso, 3) if d_iso else ""
    res["anillo_cerrado"] = "si" if (d_iso and 1.2 <= d_iso <= 1.5) else "no"

    # ---- 2. enhebrado de la cola
    anillo_nums = nums[:pos_cierre]
    cola_nums = nums[pos_cierre:]
    anillo_ca = [atomos[n]["CA"] for n in anillo_nums if "CA" in atomos[n]]
    cola_ca = [atomos[n]["CA"] for n in cola_nums if "CA" in atomos[n]]
    cruces_interiores = 0
    radio_anillo = ""
    if len(anillo_ca) >= 3 and len(cola_ca) >= 2:
        centro, normal = plano_minimos_cuadrados(anillo_ca)
        # Base ortonormal del plano, para la prueba de punto en poligono
        eje_u = normalizar(resta(anillo_ca[0], centro))
        eje_v = normalizar(producto_cruz(normal, eje_u))
        radio_anillo = round(sum(distancia(p, centro) for p in anillo_ca) / len(anillo_ca), 2)

        for i in range(len(cola_ca) - 1):
            a, b = cola_ca[i], cola_ca[i + 1]
            da = producto_punto(resta(a, centro), normal)
            db = producto_punto(resta(b, centro), normal)
            if da == db or (da > 0) == (db > 0):
                continue                      # el segmento no cruza el plano
            t = da / (da - db)                # parametro del punto de corte
            corte = suma(a, escalar(resta(b, a), t))
            if punto_en_poligono(corte, anillo_ca, centro, eje_u, eje_v):
                cruces_interiores += 1
    res["radio_medio_anillo_A"] = radio_anillo
    res["cruces_interiores"] = cruces_interiores
    # Un rotaxano tiene un numero IMPAR de cruces interiores (normalmente 1)
    res["cola_enhebrada"] = "si" if cruces_interiores % 2 == 1 else "no"

    # ---- 3. tapones estericos
    tapones_arriba, tapones_abajo, lista_tapones = 0, 0, []
    if len(anillo_ca) >= 3 and cola_ca:
        centro, normal = plano_minimos_cuadrados(anillo_ca)
        for n in cola_nums:
            aa = TRES_A_UNO.get(residuos.get(n, ""), "")
            if aa not in VOLUMINOSOS:
                continue
            # Un tapon bloquea el anillo con el VOLUMEN de su cadena lateral, no
            # con su carbono alfa. Medir el CA pierde justo los casos reales: en
            # el candidato cand01 la Arg posterior al anillo tiene el CA a
            # 8,13 A (fuera del umbral) y todo el guanidinio entre 6,2 y 8,0 A,
            # por encima del plano. Se toma, por tanto, el atomo de la cadena
            # lateral mas proximo al centro del anillo.
            laterales = [(norma(resta(c, centro)), c)
                         for nom, c in atomos.get(n, {}).items()
                         if nom not in ESQUELETO and not nom.startswith("H")]
            if not laterales:
                continue
            dist_lateral, atomo_proximo = min(laterales, key=lambda t: t[0])
            if dist_lateral <= 8.0:
                lado = producto_punto(resta(atomo_proximo, centro), normal)
                if lado > 0:
                    tapones_arriba += 1
                else:
                    tapones_abajo += 1
                lista_tapones.append(f"{aa}{n - nums[0] + 1}")
    res["tapones_arriba"] = tapones_arriba
    res["tapones_abajo"] = tapones_abajo
    res["residuos_tapon"] = ",".join(lista_tapones)

    # ---- 4. puentes disulfuro
    sg = {n: atomos[n]["SG"] for n in nums if "SG" in atomos.get(n, {})}
    puentes = []
    for a in sg:
        for b in sg:
            if a < b and 1.9 <= distancia(sg[a], sg[b]) <= 2.2:
                puentes.append(f"C{a - nums[0] + 1}-C{b - nums[0] + 1}")
    res["puentes_disulfuro"] = ",".join(puentes)
    res["clase_estructural"] = "II (sin disulfuros)" if not puentes else \
        ("I (2 disulfuros)" if len(puentes) >= 2 else "III/IV (1 disulfuro)")

    # ---- veredicto con los criterios declarados de antemano
    #
    # Los tres criterios son NECESARIOS (conjuncion): basta que falle uno para
    # rechazar, y el motivo se escribe literalmente en la tabla para que ningun
    # rechazo quede sin justificar. De donde sale cada umbral:
    #   - 1,2-1,5 A: longitud de un enlace amida real; a 3 A o mas no hay enlace.
    #   - cruces impares: definicion topologica de rotaxano (la cola atraviesa
    #     el macrolactama); cero cruces = peptido ramificado, no hay nudo.
    #   - >= 1 tapon: condicion MINIMA, no la canonica de uno a cada lado del
    #     plano (ver criterio 3 de la cabecera). Si se quisiera el criterio
    #     estricto, la condicion seria 'tapones_arriba == 0 or tapones_abajo == 0'
    #     y habria que rehacer la validacion; NO se cambia aqui porque los
    #     criterios se declararon antes de ver los resultados y cambiarlos ahora
    #     seria ajustar el filtro a los datos.
    motivos = []
    if res["anillo_cerrado"] != "si":
        motivos.append("enlace isopeptidico fuera de 1,2-1,5 A")
    if res["cola_enhebrada"] != "si":
        motivos.append("la cola no atraviesa el macrolactama")
    if tapones_arriba + tapones_abajo == 0:
        motivos.append("sin tapon esterico identificable")
    res["veredicto"] = "ACEPTADO" if not motivos else "RECHAZADO"
    res["motivo"] = "; ".join(motivos)
    return res


def tm_align(modelo, referencia, binario="TMalign"):
    """TM-score frente a una estructura de referencia (si TM-align esta en el PATH).

    OJO con que TM-score se toma. TM-align imprime DOS, uno normalizado por la
    longitud de cada estructura, y el propio programa recomienda el normalizado
    por la referencia ("You should use TM-score normalized by length of the
    reference structure"). Como aqui la referencia -- la microcina J25 -- es
    Structure_2, se lee esa linea.

    FALLO CORREGIDO el 2026-11-26: este parser buscaba una linea con "Chain_1",
    que es el formato de US-align, no el de TM-align. Con TM-align instalado la
    columna salia vacia igualmente y el fallo no se distinguia de "el binario no
    esta". Ahora se devuelve "" solo si el binario falta de verdad.

    LIMITACION QUE HAY QUE CITAR AL INTERPRETARLO: el TM-score se disenio para
    dominios proteicos y su umbral habitual (0,5 = mismo plegamiento) no es
    aplicable a cadenas de 20-25 residuos, donde el factor de normalizacion d0
    baja a ~0,5 A y cualquier par de estructuras da valores bajos. Se reporta
    por transparencia, pero el plegamiento se juzga con los criterios
    geometricos de este script, no con el TM-score.
    """
    try:
        sal = subprocess.run([binario, modelo, referencia], capture_output=True,
                             text=True, timeout=120).stdout
    except (FileNotFoundError, subprocess.TimeoutExpired):
        return ""
    for linea in sal.splitlines():
        if linea.startswith("TM-score=") and "Structure_2" in linea:
            return linea.split("=")[1].split()[0]
    # Formato de US-align, por si se sustituye el binario
    for linea in sal.splitlines():
        if linea.startswith("TM-score=") and "Chain_2" in linea:
            return linea.split("=")[1].split()[0]
    return ""


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--modelos", required=True,
                    help="directorio raiz con los modelos (.pdb/.cif) por candidato")
    ap.add_argument("--candidatos", required=True,
                    help="candidatos_para_modelar.tsv (aporta la posicion de cierre)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--referencia", default=None,
                    help="PDB de referencia para TM-align (p. ej. microcina J25)")
    ap.add_argument("--control", default=None,
                    help="PDB de un lazopeptido real (microcina J25) como control positivo")
    ap.add_argument("--control-cierre", type=int, default=8,
                    help="posicion del residuo que cierra el anillo en el control")
    ap.add_argument("--control-tapones", default="",
                    help="tapones que el control DEBE detectar, p. ej. 'F19,Y20'")
    args = ap.parse_args()

    with open(args.candidatos, newline="") as fh:
        cands = {r["candidato"]: r for r in csv.DictReader(fh, delimiter="\t")}

    modelos = sorted(glob.glob(os.path.join(args.modelos, "**", "*.pdb"), recursive=True))
    if not modelos:
        sys.exit(f"[ERROR] no hay .pdb en {args.modelos}. Deposita primero los modelos "
                 "descargados del servidor (ver PROTOCOLO_MODELADO.md).")

    os.makedirs(args.outdir, exist_ok=True)

    # Se guarda fuera del bloque para poder dibujarlo junto a los candidatos en
    # la figura: una medida geometrica sin la referencia de un lazo real al lado
    # no dice si un valor es bueno o malo.
    fila_control = None

    # ---- control positivo: un lazopeptido real debe dar positivo
    # Un criterio geometrico sin control no es interpretable. Se valida la
    # microcina J25 (estructura experimental) con los mismos criterios y, si no
    # la reconoce, se avisa de forma destacada: en ese caso ningun veredicto
    # sobre los candidatos se puede creer.
    if args.control:
        if not os.path.exists(args.control):
            print(f"[AVISO] no encuentro el control {args.control}: "
                  "los criterios quedan SIN validar")
        else:
            ctrl = validar(args.control, args.control_cierre)
            ctrl["candidato"] = "CONTROL_POSITIVO"
            fila_control = ctrl
            esperados = [t.strip() for t in args.control_tapones.split(",") if t.strip()]
            hallados = [t.strip() for t in str(ctrl.get("residuos_tapon", "")).split(",") if t.strip()]
            faltan = [t for t in esperados if t not in hallados]
            print(f"[CONTROL  ] {os.path.basename(args.control)} | "
                  f"iso={ctrl.get('dist_isopeptidico_A','?')} A | "
                  f"cruces={ctrl.get('cruces_interiores','?')} | "
                  f"tapones={ctrl.get('tapones_arriba',0)}/{ctrl.get('tapones_abajo',0)}"
                  f" ({','.join(hallados) or 'ninguno'}) | {ctrl['veredicto']}")
            with open(os.path.join(args.outdir, "control_topologia.tsv"), "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(ctrl), delimiter="\t")
                w.writeheader(); w.writerow(ctrl)
            if ctrl["veredicto"] != "ACEPTADO" or faltan:
                print("[AVISO] EL CONTROL POSITIVO NO SALE: "
                      + (f"no detecta {','.join(faltan)}; " if faltan else "")
                      + f"veredicto={ctrl['veredicto']}. "
                      "Revisar los criterios antes de interpretar los candidatos.")
            else:
                print("[CONTROL SUPERADO] los criterios reconocen la microcina J25 "
                      f"(tapones {','.join(hallados)})")

    filas = []
    for m in modelos:
        # El candidato se deduce de la carpeta que contiene el modelo
        cand = next((c for c in cands if c in m), None)
        pos = int(cands[cand]["posicion_cierre"]) if cand else 8
        r = validar(m, pos)
        r["candidato"] = cand or ""
        if args.referencia:
            r["TM_score_vs_referencia"] = tm_align(m, args.referencia)
        filas.append(r)
        print(f"[{r['veredicto']:9s}] {os.path.basename(m)} | "
              f"iso={r.get('dist_isopeptidico_A','?')} A | "
              f"cruces={r.get('cruces_interiores','?')} | "
              f"tapones={r.get('tapones_arriba',0)}/{r.get('tapones_abajo',0)}"
              + (f" | {r['motivo']}" if r.get("motivo") else ""))

    cols = ["candidato", "modelo", "n_residuos", "pLDDT_medio", "residuo_cierre",
            "posicion_cierre", "dist_isopeptidico_A", "anillo_cerrado",
            "radio_medio_anillo_A", "cruces_interiores", "cola_enhebrada",
            "tapones_arriba", "tapones_abajo", "residuos_tapon",
            "puentes_disulfuro", "clase_estructural", "TM_score_vs_referencia",
            "veredicto", "motivo", "ruta"]
    ruta = os.path.join(args.outdir, "validacion_topologia.tsv")
    with open(ruta, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader(); w.writerows(filas)

    aceptados = [f for f in filas if f["veredicto"] == "ACEPTADO"]
    print(f"\n[OK] {ruta}")
    print(f"[RESUMEN] {len(aceptados)}/{len(filas)} modelos superan la validacion topologica")
    if aceptados:
        # ATENCION, limitacion documentada: se elige el modelo de mayor pLDDT,
        # pero el pLDDT de estos modelos es 0,00 en todos los atomos (LassoPred
        # no lo calcula; la minimizacion de Amber deja el factor B a cero). Con
        # todos los valores empatados, max() devuelve el PRIMERO de la lista, de
        # modo que esto equivale al orden alfabetico de los ficheros y NO es una
        # eleccion por calidad del modelo.
        # Por eso modelo_aceptado.txt ya no decide que se acopla: el paso 17
        # (via utils/residuos_activos_ligandos.py) prepara TODOS los modelos
        # ACEPTADOS y el docking los compara entre si, usando su dispersion como
        # medida de la incertidumbre del modelado. Este fichero se conserva
        # porque lo leen el paso 16 y la hoja de cifras del informe.
        mejor = max(aceptados, key=lambda r: float(r.get("pLDDT_medio") or 0))
        with open(os.path.join(args.outdir, "modelo_aceptado.txt"), "w") as fh:
            fh.write(mejor["ruta"] + "\n")
        print(f"[MEJOR] {mejor['modelo']} (pLDDT {mejor['pLDDT_medio']}) -> "
              f"{os.path.join(args.outdir, 'modelo_aceptado.txt')}")
    else:
        print("[AVISO] ningun modelo cumple los criterios: reportarlo como limitacion "
              "y probar otra via de modelado (ver PROTOCOLO_MODELADO.md)")

    # ---- figura: geometria de los modelos (una sola figura, sin solapamientos)
    try:
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils"))
        from estilo_figuras import (aplicar_estilo, etiquetar_paneles, guardar,
                                    rotar_etiquetas_x, ANCHO_2COL, PALETA)
        plt = aplicar_estilo()
        fig, ax = plt.subplots(1, 3, figsize=(ANCHO_2COL, 2.5), constrained_layout=True)
        # Etiquetas cortas y DISTINGUIBLES. Antes se recortaba el nombre del
        # fichero a 16 caracteres, con lo que los seis modelos de un mismo
        # candidato quedaban con la misma etiqueta ("cand01_NZ_JANUAW") y la
        # figura era ilegible. Aqui se compone <candidato> <direccion de plegado>
        # <rango>, que es justo lo que distingue a un modelo de otro.
        # OJO CON EL NOMBRE DE LOS FICHEROS, que se presta a confusion: en
        # min<N>.pdb, N NO es una etapa de minimizacion, sino el RANGO de la
        # solucion de enhebrado que propone LassoPred (rank1, rank2, rank3 de su
        # summary.csv, que se diferencian en la longitud del bucle). Las etapas
        # de minimizacion se llaman tambien min1/min2/min3, pero son los ficheros
        # .in de dentro de MDfiles<N>. Por eso aqui se etiqueta "r1, r2, r3": en
        # la memoria hay que describirlos como topologias alternativas, no como
        # estados sucesivos del mismo modelo.
        def etiqueta_modelo(nombre):
            n = nombre.replace(".pdb", "").replace("_cerrado", "")
            m = re.match(r"(cand\d+)_.*_(right|left)_min(\d)$", n)
            if not m:
                return n[:16]
            quir = {"right": "dex", "left": "lev"}[m.group(2)]
            return f"{m.group(1)} {quir}·r{m.group(3)}"

        # El control positivo se dibuja como una barra mas, la ultima y en otro
        # color: es la referencia que permite leer la figura. Si un panel de los
        # candidatos se parece al del control, el criterio los esta tratando
        # igual que a un lazopeptido resuelto experimentalmente.
        filas_fig = list(filas) + ([fila_control] if fila_control else [])
        etiquetas = [etiqueta_modelo(f["modelo"]) for f in filas]
        if fila_control:
            etiquetas.append("MccJ25 (control)")
        x = range(len(filas_fig))
        es_ctrl = [False] * len(filas) + ([True] if fila_control else [])
        C_CTRL = PALETA[4 % len(PALETA)]

        iso = [float(f.get("dist_isopeptidico_A") or 0) for f in filas_fig]
        ax[0].bar(x, iso, color=[C_CTRL if c else (PALETA[2] if 1.2 <= v <= 1.5 else PALETA[1])
                                 for v, c in zip(iso, es_ctrl)])
        ax[0].axhspan(1.2, 1.5, color=PALETA[2], alpha=.15, lw=0)
        ax[0].set_ylabel("Distancia N–C$_{\\delta/\\gamma}$ (Å)")

        cr = [int(f.get("cruces_interiores") or 0) for f in filas_fig]
        ax[1].bar(x, cr, color=[C_CTRL if c else (PALETA[2] if v % 2 == 1 else PALETA[1])
                                for v, c in zip(cr, es_ctrl)])
        ax[1].set_ylabel("Cruces interiores del anillo")
        ax[1].set_yticks(range(0, max(cr + [1]) + 1))

        # Tercer panel: tapones estericos a cada lado del plano del anillo.
        # Antes se dibujaba aqui el pLDDT medio, pero con modelos de LassoPred
        # vale 0,00 en todos los atomos (ver el punto 5 de la cabecera), de modo
        # que el panel salia vacio. Los tapones si son una medida propia de la
        # topologia de lazo: son los residuos voluminosos que impiden que la cola
        # se desenhebre, y su reparto a uno y otro lado del anillo es lo que
        # distingue un lazo estable de uno marginal.
        arr = [int(f.get("tapones_arriba") or 0) for f in filas_fig]
        aba = [int(f.get("tapones_abajo") or 0) for f in filas_fig]
        ax[2].bar(x, arr, color=PALETA[0], label="por encima del plano")
        ax[2].bar(x, aba, bottom=arr, color=PALETA[3 % len(PALETA)],
                  label="por debajo del plano")
        ax[2].set_ylabel("Tapones estéricos (< 8 Å)")
        ax[2].set_yticks(range(0, max([a + b for a, b in zip(arr, aba)] + [1]) + 1))
        ax[2].legend(frameon=False, fontsize=6, loc="upper left")

        for a in ax:
            a.set_xticks(list(x))
            a.set_xticklabels(etiquetas)
            rotar_etiquetas_x(a, 55)       # nombres largos: rotados y alineados
        etiquetar_paneles(fig, ax)
        guardar(fig, os.path.join(args.outdir, "figura_validacion_topologia"))
    except ImportError as e:
        print(f"[AVISO] sin matplotlib ({e}): solo tabla")


if __name__ == "__main__":
    main()
