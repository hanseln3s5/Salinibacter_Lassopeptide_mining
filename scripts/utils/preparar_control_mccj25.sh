#!/usr/bin/env bash
# =============================================================================
# preparar_control_mccj25.sh - Control positivo de la validacion topologica
#
# POR QUE EXISTE
# El paso 15 decide si un modelo tiene topologia de lazo con cinco criterios
# geometricos (enlace isopeptidico, anillo cerrado, cola enhebrada, tapones
# estericos, disulfuros). Un criterio geometrico sin control no dice nada: hay
# que demostrar que, aplicado a un lazopeptido REAL de estructura resuelta
# experimentalmente, lo reconoce.
#
# El control es la microcina J25, el lazopeptido mejor caracterizado y la propia
# referencia del docking de este trabajo. Se extrae del complejo con la ARN
# polimerasa de E. coli (PDB 6N60, Braffman et al. 2019), donde ocupa la cadena
# M: 21 residuos, GGAGHVPEYFVGIGTPISFYG, macrolactama Gly1-Glu8 y la cola
# enhebrada bloqueada por Phe19 y Tyr20.
#
# Valores esperados al pasarle el paso 15 (posicion de cierre = 8):
#   enlace isopeptidico ~1,34 A | anillo cerrado | 1 cruce | cola enhebrada
#   tapones que incluyan F19 e Y20 | veredicto ACEPTADO
#
# Si el control no sale, el criterio esta mal y no se puede creer ningun
# veredicto sobre los candidatos: por eso el paso 15 avisa de forma destacada.
#
# USO
#   bash preparar_control_mccj25.sh            # usa las rutas de config.sh
#   bash preparar_control_mccj25.sh <salida.pdb>
# =============================================================================
set -euo pipefail

DIR_UTILS="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$DIR_UTILS/../config.sh"

PDB_COMPLEJO="$REF/${PDB_DIANA}.pdb"
CADENA="${CONTROL_TOPO_CADENA:-M}"
SALIDA="${1:-$CONTROL_TOPO_PDB}"

mkdir -p "$(dirname "$SALIDA")" "$REF"

# El complejo completo lo necesita tambien el paso 17 (docking), de modo que se
# descarga una sola vez y se reutiliza.
if [[ ! -s "$PDB_COMPLEJO" ]]; then
  echo "[*] Descargando $PDB_DIANA del RCSB PDB"
  curl -sS -L --fail -o "$PDB_COMPLEJO" \
       "https://files.rcsb.org/download/${PDB_DIANA}.pdb" \
    || { echo "[ERROR] no se pudo descargar $PDB_DIANA" >&2; exit 1; }
fi

# Se aisla la cadena del peptido. Solo registros ATOM: el complejo trae aguas,
# iones y nucleotidos que no forman parte del control.
awk -v c="$CADENA" '/^ATOM/ && substr($0,22,1)==c' "$PDB_COMPLEJO" > "$SALIDA"
printf 'END\n' >> "$SALIDA"

n_res=$(awk '/^ATOM/ {print substr($0,23,5)+0}' "$SALIDA" | sort -un | wc -l)
if (( n_res == 0 )); then
  echo "[ERROR] la cadena $CADENA no tiene atomos en $PDB_COMPLEJO" >&2
  exit 1
fi
echo "[OK] control en $SALIDA ($n_res residuos, cadena $CADENA de $PDB_DIANA)"
