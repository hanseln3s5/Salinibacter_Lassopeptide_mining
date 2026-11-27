#!/usr/bin/env python3
# =============================================================================
# residuos_activos_ligandos.py - Residuos activos de cada ligando para HADDOCK
#
# POR QUE EXISTE
# El paso 16 calcula las propiedades fisicoquimicas de UN solo modelo, el que el
# paso 15 marca como aceptado. Pero el criterio de seleccion de ese paso elige
# el modelo de mayor pLDDT, y el pLDDT no existe en estos modelos: proviene de
# AlphaFold, se guarda en la columna del factor B del PDB y LassoPred mas la
# minimizacion de Amber dejan esa columna a 0,00 en todos los atomos. Con todos
# los valores empatados a cero la seleccion acaba siendo el orden alfabetico.
#
# La salida de ese problema no es inventar un criterio a posteriori, sino acoplar
# TODOS los modelos que superan la validacion topologica y comparar los
# resultados entre si. Para eso hace falta la lista de residuos activos de cada
# uno, que es lo que pide el formulario de HADDOCK 2.4, y no solo la de uno.
#
# QUE HACE
#   1. Lee la tabla de validacion topologica y se queda con los ACEPTADO.
#   2. Ejecuta el paso 16 sobre cada uno, en su propio subdirectorio.
#   3. Consolida una tabla con, por modelo: candidato, clase, secuencia, los
#      residuos del anillo y del bucle (que son los activos del ligando) y los
#      numeros de residuo listos para pegar en el formulario.
#   4. Anade las metricas geometricas que permiten comparar los modelos entre si
#      sin recurrir a ninguna medida de confianza inexistente.
#
# Los residuos pasivos NO se listan: HADDOCK los genera alrededor de los activos.
#
# USO
#   python residuos_activos_ligandos.py                 # usa las rutas por defecto
#   python residuos_activos_ligandos.py --solo-tabla    # no reejecuta el paso 16
# =============================================================================
import argparse
import csv
import os
import re
import subprocess
import sys

PROJ = os.environ.get(
    "PROJ", os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
)

# De "M1(174),T2(80),X7(56)" se extrae el numero de residuo: 1, 2, 7.
RE_RESIDUO = re.compile(r"^([A-Z])(\d+)\((\d+)\)$")

# Metricas geometricas que sirven para comparar modelos. No son medidas de
# confianza: son propiedades medidas sobre la estructura ya minimizada. Como se
# leen (y como no):
#   compacidad                 radio de giro observado / esperado para ese numero
#                              de residuos. Mas bajo = mas compacto. NO es
#                              estabilidad: es geometria de una sola estructura.
#   radio_giro_A               dispersion de la masa respecto al centro.
#   contactos_cola_anillo_8A   pares de residuos cola-anillo a menos de 8 A. Es
#                              el indicador geometrico de lo apretado que esta
#                              el enhebrado.
#   puentes_H_intramoleculares recuento geometrico (no energetico) de puentes de
#                              hidrogeno internos.
#   SASA_total_A2              superficie accesible al disolvente (Shrake-Rupley).
# Lo que SI se puede afirmar con ellas: que los modelos de un mismo candidato
# difieren entre si, y cuanto. Lo que NO: cual es "mejor". Por eso se acoplan
# todos y la dispersion se reporta como incertidumbre del modelado.
METRICAS = [
    "compacidad",
    "radio_giro_A",
    "contactos_cola_anillo_8A",
    "puentes_H_intramoleculares",
    "SASA_total_A2",
]


def leer_propiedades(ruta):
    """El paso 16 escribe la tabla en vertical: parametro <TAB> valor."""
    with open(ruta) as fh:
        return {f["parametro"]: f["valor"] for f in csv.DictReader(fh, delimiter="\t")}


def numeros(campo):
    """Numeros de residuo de un campo 'M1(174),T2(80)', en orden y sin repetir."""
    vistos = []
    for trozo in (campo or "").split(","):
        m = RE_RESIDUO.match(trozo.strip())
        if m and m.group(2) not in vistos:
            vistos.append(m.group(2))
    return vistos


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--validacion",
                    default=f"{PROJ}/results/09_topologia/validacion_topologia.tsv")
    ap.add_argument("--candidatos",
                    default=f"{PROJ}/results/08_modelos_3d/candidatos_para_modelar.tsv")
    ap.add_argument("--outdir", default=f"{PROJ}/results/10_fisicoquimica")
    ap.add_argument("--salida",
                    default=f"{PROJ}/results/11_docking/residuos_activos_ligandos.tsv")
    ap.add_argument("--script-16",
                    default=f"{PROJ}/scripts/16_propiedades_fisicoquimicas.py")
    ap.add_argument("--solo-tabla", action="store_true",
                    help="no reejecuta el paso 16; reaprovecha lo ya calculado")
    args = ap.parse_args()

    if not os.path.exists(args.validacion):
        sys.exit(f"[ERROR] falta la tabla de validacion {args.validacion}")

    with open(args.validacion) as fh:
        aceptados = [f for f in csv.DictReader(fh, delimiter="\t")
                     if f.get("veredicto") == "ACEPTADO"
                     and f.get("motivo") != "CONTROL_POSITIVO"]

    if not aceptados:
        sys.exit("[ERROR] ningun modelo aceptado: nada que acoplar")

    print(f"[*] modelos aceptados: {len(aceptados)}")
    filas = []
    for fila in aceptados:
        modelo = fila["modelo"]
        etiqueta = modelo[:-4] if modelo.endswith(".pdb") else modelo
        destino = os.path.join(args.outdir, etiqueta)
        tabla = os.path.join(destino, "propiedades_fisicoquimicas.tsv")

        if not args.solo_tabla or not os.path.exists(tabla):
            os.makedirs(destino, exist_ok=True)
            r = subprocess.run(
                [sys.executable, args.script_16,
                 "--modelo", fila["ruta"],
                 "--secuencia", args.candidatos,
                 "--outdir", destino],
                capture_output=True, text=True)
            if r.returncode != 0 or not os.path.exists(tabla):
                print(f"[AVISO] el paso 16 fallo en {modelo}:\n{r.stderr.strip()}",
                      file=sys.stderr)
                continue
        props = leer_propiedades(tabla)

        anillo = numeros(props.get("residuos_expuestos_anillo"))
        bucle = numeros(props.get("residuos_expuestos_bucle"))
        activos = anillo + [n for n in bucle if n not in anillo]

        salida = {
            "modelo": modelo,
            "candidato": props.get("candidato", fila.get("candidato", "")),
            "region": props.get("region", ""),
            "clase": props.get("clase_tentativa", fila.get("clase_estructural", "")),
            "secuencia": props.get("secuencia", ""),
            "longitud_aa": props.get("longitud_aa", ""),
            "dist_isopeptidico_A": fila.get("dist_isopeptidico_A", ""),
            "residuos_tapon": fila.get("residuos_tapon", ""),
            "residuos_anillo": props.get("residuos_expuestos_anillo", ""),
            "residuos_bucle": props.get("residuos_expuestos_bucle", ""),
            "activos_haddock": ",".join(activos),
            "n_activos": len(activos),
        }
        for m in METRICAS:
            salida[m] = props.get(m, "")
        filas.append(salida)
        print(f"  OK  {modelo}: {len(activos)} residuos activos")

    if not filas:
        sys.exit("[ERROR] no se pudo calcular ningun modelo")

    os.makedirs(os.path.dirname(args.salida), exist_ok=True)
    with open(args.salida, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(filas[0]), delimiter="\t")
        w.writeheader()
        w.writerows(filas)
    print(f"\n[OK] {args.salida}")
    print("     La columna 'activos_haddock' se pega tal cual en el formulario,")
    print("     en los residuos activos del ligando (anillo + bucle).")


if __name__ == "__main__":
    main()
