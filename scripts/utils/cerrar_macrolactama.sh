#!/usr/bin/env bash
# =============================================================================
# cerrar_macrolactama.sh - Completa la minimizacion de un modelo de LassoPred
#
# POR QUE EXISTE
# LassoPred construye el nudo de lazo sobre un andamio y declara el enlace
# isopeptidico en tleap ("bond mol.N.CD mol.1.N") aunque los dos atomos esten
# lejos: tleap mismo avisa de un "bond of 7.489 angstroms". El cierre efectivo
# se lo deja a una cadena de tres minimizaciones que la propia herramienta
# define en construc_package/MDin:
#
#   min1.in : ntr=1, restraint_wt=50, restraintmask='!:WAT,Na+,Cl-'
#             -> sujeta TODO el peptido y solo relaja el disolvente
#   min2.in : ntr=1, restraint_wt=20, restraintmask='@CA'
#             -> libera las cadenas laterales y el esqueleto salvo los CA
#   min3.in : ntr=0
#             -> sin restricciones; es la etapa que cierra el macrolactama
#
# En la distribucion que se usa aqui, md_prod() tiene TODAS las llamadas de MD
# comentadas, porque estaban escritas para pmemd.cuda (GPU). El resultado es que
# solo se ejecuta min1 y los modelos salen a medio minimizar: el enlace queda
# entre 1,5 y 2,6 A en lugar de los ~1,33 A de una amida, y la validacion
# topologica los rechaza por un anillo que en realidad si se cierra.
#
# Medido sobre cand01_...region001_right (etapa -> distancia N(1)-CD(7)):
#   modelo entregado por LassoPred  2,105 A
#   min1                            1,639 A
#   min2                            1,355 A
#   min3                            1,334 A   <- enlace amida
#
# Este script ejecuta las tres etapas con 'sander' (AmberTools, CPU), que usa el
# mismo campo de fuerzas y los mismos ficheros de entrada que la ruta de GPU. No
# se modifica ningun umbral ni ningun parametro de LassoPred: solo se completa
# el protocolo que ella misma define. Se documenta en Materiales y metodos.
#
# USO
#   bash cerrar_macrolactama.sh <dir_MDfilesN> <pdb_de_salida>
#
# El directorio MDfilesN lo deja LassoPred por cada topologia (rango) y contiene
# pro_solv.prmtop y pro_solv.inpcrd, que es todo lo que hace falta.
# =============================================================================
set -euo pipefail

DIR_MD="${1:?falta el directorio MDfilesN}"
PDB_SALIDA="${2:?falta el PDB de salida}"

# Mas abajo se entra en DIR_MD para ejecutar sander y cpptraj, asi que la ruta de
# salida se absolutiza AQUI: si llega relativa (lo normal cuando la invoca
# 14b_lassopred.sh), dentro de DIR_MD ya no apuntaria a ningun sitio y cpptraj
# no escribiria nada.
PDB_SALIDA="$(cd "$(dirname "$PDB_SALIDA")" && pwd)/$(basename "$PDB_SALIDA")"

[[ -s "$DIR_MD/pro_solv.prmtop" ]] || { echo "[ERROR] falta pro_solv.prmtop en $DIR_MD" >&2; exit 1; }
[[ -s "$DIR_MD/pro_solv.inpcrd" ]] || { echo "[ERROR] falta pro_solv.inpcrd en $DIR_MD" >&2; exit 1; }

# Los ficheros de entrada de las etapas vienen con LassoPred; si el directorio no
# los trae (versiones antiguas), se cogen de su paquete.
MDIN_ORIG="${LASSOPRED_DIR:-}/construc_package/MDin"
for etapa in min1 min2 min3; do
  if [[ ! -s "$DIR_MD/$etapa.in" ]]; then
    [[ -s "$MDIN_ORIG/$etapa.in" ]] || { echo "[ERROR] no encuentro $etapa.in" >&2; exit 1; }
    cp "$MDIN_ORIG/$etapa.in" "$DIR_MD/"
  fi
done

cd "$DIR_MD"

# Cadena de minimizaciones: cada etapa arranca del restart de la anterior y la
# usa tambien como referencia de las restricciones posicionales (-ref).
etapa_previa="pro_solv.inpcrd"
for etapa in min1 min2 min3; do
  if [[ -s "$etapa.rst" ]]; then
    etapa_previa="$etapa.rst"
    continue                      # ya calculada: el paso es reanudable
  fi
  sander -O -i "$etapa.in" \
         -p pro_solv.prmtop \
         -c "$etapa_previa" \
         -ref "$etapa_previa" \
         -o "$etapa.out" \
         -r "$etapa.rst" \
    || { echo "[ERROR] fallo $etapa en $DIR_MD (ver $etapa.out)" >&2; exit 1; }
  [[ -s "$etapa.rst" ]] || { echo "[ERROR] $etapa no escribio $etapa.rst" >&2; exit 1; }
  etapa_previa="$etapa.rst"
done

# Del restart final al PDB, quitando el disolvente y los contraiones: lo que se
# valida y se acopla es el peptido.
cpptraj -p pro_solv.prmtop >/dev/null 2>&1 <<EOF
trajin min3.rst
strip :WAT,Na+,Cl-
trajout $PDB_SALIDA pdb
go
EOF

[[ -s "$PDB_SALIDA" ]] || { echo "[ERROR] cpptraj no escribio $PDB_SALIDA" >&2; exit 1; }
echo "[OK] $PDB_SALIDA"
