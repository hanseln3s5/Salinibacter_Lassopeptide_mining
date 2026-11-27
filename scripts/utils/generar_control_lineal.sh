#!/usr/bin/env bash
# =============================================================================
# generar_control_lineal.sh - Control negativo del docking: el mismo peptido
#                             SIN el enlace isopeptidico
#
# POR QUE EXISTE
# El paso 17 escribia el control negativo con un `cp -f` del modelo aceptado:
#   cp -f "$MODELO" "$DOCK/ligandos/lassopeptido_lineal_control.pdb"
# es decir, el "control lineal" era una copia byte a byte del lazo cerrado. Con
# eso, las dos ejecuciones de HADDOCK habrian acoplado la MISMA molecula y la
# comparacion no habria medido nada.
#
# QUE ES UN CONTROL NEGATIVO AQUI
# La hipotesis que se pone a prueba es que la actividad depende de la topologia
# de lazo, no de la composicion del nucleo. El control negativo correcto es, por
# tanto, el MISMO peptido, con los MISMOS residuos y la MISMA carga, pero con la
# macrolactama hidrolizada: sin el enlace entre el nitrogeno del residuo 1 y la
# cadena lateral del residuo de cierre.
#
# COMO SE CONSTRUYE (y por que asi)
#   1. Se parte de las coordenadas del modelo aceptado, no de una cadena
#      extendida: asi lo unico que cambia entre el candidato y su control es el
#      enlace. Si se construyera el lineal desde la secuencia, cambiarian a la
#      vez el enlace y la conformacion de partida, y no se podria atribuir la
#      diferencia a ninguno de los dos.
#   2. El residuo de cierre se renombra a su equivalente estandar
#      (GLX->GLU, ASX->ASP, ANX->ASN). LassoPred usa esos nombres para el residuo
#      que forma el anillo, y sus atomos son los del residuo normal al que le
#      FALTA el oxigeno (OE2 / OD2) que el nitrogeno sustituye al ciclar. Al
#      renombrarlo, tleap reconstruye ese oxigeno con el campo de fuerzas
#      estandar: el resultado es la cadena lateral libre, que es exactamente el
#      producto de hidrolizar la amida.
#   3. tleap NO declara `bond mol.<cierre>.CD mol.1.N`. Esa unica linea, que si
#      esta en la construccion del candidato, es toda la diferencia.
#   4. Se aplica la MISMA cadena de minimizaciones que a los candidatos
#      (min1 -> min2 -> min3 de LassoPred, con sander), para que el tratamiento
#      sea comparable. Ver scripts/utils/cerrar_macrolactama.sh.
#   5. Se mide la distancia N(1)-CD/CG(cierre) resultante y se escribe en la
#      tabla: documenta cuanto se ha abierto el anillo. Medido:
#        cand01 (cierre E7): 1,334 A en el lazo -> 3,062 A tras hidrolizar
#        cand02 (cierre D9): 1,331 A en el lazo -> 3,317 A tras hidrolizar
#   6. NO se escribe fichero .tbl para estos controles, a proposito: la razon de
#      ser del control es que el anillo este ABIERTO, de modo que restringir la
#      distancia de cierre lo convertiria otra vez en el candidato. En el
#      formulario entran, como los demas, sin segmentos flexibles.
#
# LO QUE HAY QUE COMPROBAR AL INTERPRETARLO
# Abrir el enlace no garantiza que la cola se desenhebre: la minimizacion es
# local y puede dejar el peptido en una conformacion aun pseudo-enhebrada. Por
# eso el script deja el PDB listo para pasarlo por 15_validar_topologia.py, que
# mide `cola_enhebrada` y `anillo_cerrado`. Si el control sigue enhebrado, se
# declara como limitacion: el control mide la perdida del enlace covalente, no
# la perdida completa de la topologia.
#
# USO
#   bash generar_control_lineal.sh <modelo_cerrado.pdb> <posicion_cierre> <residuo_cierre> [salida.pdb]
#
# Ejemplo (candidato 1, cierre en el residuo 7, glutamico):
#   bash generar_control_lineal.sh \
#       results/08_modelos_3d/modelos_pdb/cand01_..._right_min1_cerrado.pdb 7 E
# =============================================================================
set -euo pipefail

AQUI="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$AQUI/../config.sh"

MODELO="${1:?falta el PDB del modelo cerrado}"
CIERRE="${2:?falta la posicion del residuo de cierre}"
RESIDUO="${3:?falta el residuo de cierre (E, D o N)}"

ETIQUETA="$(basename "$MODELO" .pdb)"
SALIDA="${4:-$DOCK/control_negativo/${ETIQUETA/_cerrado/}_lineal.pdb}"
SALIDA="$(mkdir -p "$(dirname "$SALIDA")" && cd "$(dirname "$SALIDA")" && pwd)/$(basename "$SALIDA")"
TRABAJO="$DOCK/control_negativo/${ETIQUETA}_trabajo"
mkdir -p "$TRABAJO"

[[ -s "$MODELO" ]] || { echo "[ERROR] no encuentro $MODELO" >&2; exit 1; }

# AmberTools vive en su propio entorno, compartido con otros proyectos.
[[ -d "$AMBER_BIN" ]] || { echo "[ERROR] no encuentro AmberTools en $AMBER_BIN" >&2; exit 1; }
export PATH="$AMBER_BIN:$PATH"

# Residuo no estandar de LassoPred -> estandar, y atomo por el que cerraba.
case "$RESIDUO" in
  E) NO_ESTANDAR=GLX; ESTANDAR=GLU; ATOMO_CIERRE=CD ;;
  D) NO_ESTANDAR=ASX; ESTANDAR=ASP; ATOMO_CIERRE=CG ;;
  N) NO_ESTANDAR=ANX; ESTANDAR=ASN; ATOMO_CIERRE=CG ;;
  *) echo "[ERROR] residuo de cierre no contemplado: $RESIDUO" >&2; exit 1 ;;
esac

echo "[*] control negativo de $ETIQUETA (cierre $RESIDUO$CIERRE, $NO_ESTANDAR -> $ESTANDAR)"

# ------------------------------------------------- 1. PDB con el residuo normal
# Se quitan los hidrogenos de Amber: tleap los vuelve a poner segun ff14SB, y
# los del residuo renombrado ya no valen (cambia la cadena lateral).
PDB_LINEAL="$TRABAJO/peptido_lineal.pdb"
awk -v no="$NO_ESTANDAR" -v si="$ESTANDAR" '
  /^(ATOM|HETATM)/ {
    elem = substr($0, 77, 2); gsub(/ /, "", elem)
    nom  = substr($0, 13, 4);  gsub(/ /, "", nom)
    if (elem == "H" || (elem == "" && nom ~ /^H/)) next
    resn = substr($0, 18, 3);  gsub(/ /, "", resn)
    if (resn == no) $0 = substr($0, 1, 17) sprintf("%3s", si) substr($0, 21)
    print
  }
' "$MODELO" > "$PDB_LINEAL"
echo "END" >> "$PDB_LINEAL"
[[ -s "$PDB_LINEAL" ]] || { echo "[ERROR] no se escribio $PDB_LINEAL" >&2; exit 1; }

# ------------------------------------------- 2. Topologia SIN enlace de cierre
# Campo de fuerzas estandar (ff14SB): aqui no hay ningun residuo modificado, de
# modo que no hacen falta ni los mol2 ni los frcmod de iso_ff de LassoPred.
# La linea que NO esta es la del enlace isopeptidico.
cat > "$TRABAJO/tleap.in" <<EOF
source leaprc.protein.ff14SB
source leaprc.water.tip3p
mol = loadpdb $PDB_LINEAL
solvateoct mol TIP3PBOX 10.0
addions mol Na+ 0
addions mol Cl- 0
charge mol
savepdb mol $TRABAJO/pro_leap.pdb
saveamberparm mol $TRABAJO/pro_solv.prmtop $TRABAJO/pro_solv.inpcrd
quit
EOF

( cd "$TRABAJO" && tleap -f tleap.in > tleap.log 2>&1 ) \
  || { echo "[ERROR] fallo tleap (ver $TRABAJO/tleap.log)" >&2; exit 1; }
[[ -s "$TRABAJO/pro_solv.prmtop" && -s "$TRABAJO/pro_solv.inpcrd" ]] \
  || { echo "[ERROR] tleap no escribio la topologia (ver $TRABAJO/tleap.log)" >&2; exit 1; }

# ------------------------------- 3. Misma cadena de minimizaciones que el lazo
# min1: sujeta todo el peptido y relaja el disolvente; min2: libera todo salvo
# los CA; min3: sin restricciones. Son los ficheros de LassoPred, sin tocar.
MDIN="$LASSOPRED_DIR/construc_package/MDin"
for etapa in min1 min2 min3; do
  [[ -s "$MDIN/$etapa.in" ]] || { echo "[ERROR] no encuentro $MDIN/$etapa.in" >&2; exit 1; }
  cp -f "$MDIN/$etapa.in" "$TRABAJO/"
done

( cd "$TRABAJO"
  previa="pro_solv.inpcrd"
  for etapa in min1 min2 min3; do
    if [[ -s "$etapa.rst" ]]; then previa="$etapa.rst"; continue; fi
    sander -O -i "$etapa.in" -p pro_solv.prmtop -c "$previa" -ref "$previa" \
           -o "$etapa.out" -r "$etapa.rst" \
      || { echo "[ERROR] fallo $etapa (ver $TRABAJO/$etapa.out)" >&2; exit 1; }
    [[ -s "$etapa.rst" ]] || { echo "[ERROR] $etapa no escribio $etapa.rst" >&2; exit 1; }
    previa="$etapa.rst"
  done
)

# ------------------------------------------------ 4. Del restart final al PDB
( cd "$TRABAJO" && cpptraj -p pro_solv.prmtop >cpptraj.log 2>&1 <<EOF
trajin min3.rst
strip :WAT,Na+,Cl-
trajout $SALIDA pdb
go
EOF
) || { echo "[ERROR] fallo cpptraj (ver $TRABAJO/cpptraj.log)" >&2; exit 1; }
[[ -s "$SALIDA" ]] || { echo "[ERROR] cpptraj no escribio $SALIDA" >&2; exit 1; }

# -------------------------------- 5. Cuanto se ha abierto, y PDB para HADDOCK
HADDOCK_PDB="${SALIDA%.pdb}_haddock.pdb"
mm_run "$ENV_PY" python - "$MODELO" "$SALIDA" "$HADDOCK_PDB" "$CIERRE" "$ATOMO_CIERRE" <<'PY'
import math
import os
import sys

sys.path.insert(0, os.path.join(os.environ["SCRIPTS"], "utils"))
from preparar_ligandos_haddock import preparar, coord

cerrado, lineal, haddock_pdb, cierre, atomo = sys.argv[1:6]

# preparar() devuelve (n_atomos, renombrados, protonacion): los dos ultimos no
# se usan aqui, pero hay que desempaquetarlos o el script aborta.
n_atomos, renombrados, _ = preparar(lineal, haddock_pdb, "B")
if renombrados:
    print("    renombrado: "
          + ", ".join(f"{k} -> {v}" for k, v in sorted(renombrados.items())))

def d(ruta):
    a = coord(ruta, 1, "N")
    b = coord(ruta, cierre, atomo)
    if not a or not b:
        return None
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))

d_cerrado, d_lineal = d(cerrado), d(lineal)
print(f"    N(1)-{atomo}({cierre}): {d_cerrado:.3f} A en el lazo -> "
      f"{d_lineal:.3f} A tras hidrolizar" if d_cerrado and d_lineal
      else "    [AVISO] no se pudo medir la distancia de cierre")
print(f"    PDB para HADDOCK: {haddock_pdb} ({n_atomos} atomos pesados, cadena B)")
PY

echo "[OK] $SALIDA"
