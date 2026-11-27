#!/usr/bin/env bash
# =============================================================================
# generar_controles_lineales.sh - Lanza el control negativo de cada candidato
#
# Envoltorio de generar_control_lineal.sh: recorre los candidatos de
# results/08_modelos_3d/candidatos_para_modelar.tsv, toma para cada uno el
# modelo aceptado que se va a acoplar, y genera su control negativo (el mismo
# peptido con la macrolactama hidrolizada). Cada etapa es reanudable, de modo
# que relanzarlo no repite lo ya calculado.
#
# UN CONTROL POR CANDIDATO, NO POR MODELO. De cada candidato se toma el PRIMER
# modelo aceptado de la tabla de ligandos (awk ... $2==candidato, exit). El
# motivo es que los varios modelos aceptados de un mismo candidato son replicas
# de minimizacion de la MISMA secuencia: sirven para medir la dispersion del
# modelado, pero el control negativo no pone a prueba el modelado, sino el
# ENLACE. Con un control por secuencia ya se puede responder a la pregunta "¿la
# puntuacion se debe a la topologia de lazo o solo a la composicion del
# nucleo?", que es para lo que esta.
#
# Coste: tres minimizaciones en disolvente explicito por candidato (min1, min2 y
# min3 de LassoPred con sander), del orden de 40 minutos por candidato en esta
# maquina. Cada etapa guarda su .rst, de modo que una interrupcion no obliga a
# empezar de cero.
#
# Se ejecuta en una sesion de screen propia para que no dependa de la terminal:
#   screen -dmS tfm_controles bash scripts/utils/generar_controles_lineales.sh
#   screen -r tfm_controles        # para mirar
#   tail -f results/logs/controles_lineales_*.log
#
# Al terminar, los controles quedan en results/11_docking/control_negativo/ y la
# tabla resumen en results/11_docking/control_negativo/controles_lineales.tsv.
# =============================================================================
set -uo pipefail

AQUI="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$AQUI/../config.sh"

LOG="$LOGS/controles_lineales_$(date +%Y%m%d_%H%M%S).log"
mkdir -p "$LOGS" "$DOCK/control_negativo"
exec > >(tee -a "$LOG") 2>&1

log () { echo "[$(date '+%F %T')] $*"; }

CAND="$MOD3D/candidatos_para_modelar.tsv"
TABLA="$DOCK/control_negativo/controles_lineales.tsv"
LIGANDOS="$DOCK/residuos_activos_ligandos.tsv"

[[ -s "$CAND" ]] || { log "ERROR: falta $CAND"; exit 1; }
[[ -s "$LIGANDOS" ]] || { log "ERROR: falta $LIGANDOS (ejecuta residuos_activos_ligandos.py)"; exit 1; }

log "INICIO de los controles negativos lineales"

printf 'candidato\tmodelo_cerrado\tposicion_cierre\tresiduo_cierre\tcontrol_lineal\testado\n' > "$TABLA"

fallos=0
while IFS=$'\t' read -r candidato region core longitud residuo_cierre posicion_cierre resto; do
  [[ "$candidato" == "candidato" ]] && continue

  # Modelo que se acopla para este candidato: el primero de los aceptados.
  modelo=$(awk -F'\t' -v c="$candidato" 'NR>1 && $2==c {print $1; exit}' "$LIGANDOS")
  if [[ -z "$modelo" ]]; then
    log "  $candidato: sin modelos aceptados, se omite"
    continue
  fi
  ruta="$MOD3D/modelos_pdb/$modelo"
  if [[ ! -s "$ruta" ]]; then
    log "  $candidato: no encuentro $ruta"
    printf '%s\t%s\t%s\t%s\t\tFALLO: falta el PDB\n' \
           "$candidato" "$modelo" "$posicion_cierre" "$residuo_cierre" >> "$TABLA"
    fallos=$((fallos + 1))
    continue
  fi

  log "  $candidato: $modelo (cierre $residuo_cierre$posicion_cierre)"
  salida="$DOCK/control_negativo/${modelo%_cerrado.pdb}_lineal.pdb"
  if bash "$AQUI/generar_control_lineal.sh" "$ruta" "$posicion_cierre" "$residuo_cierre" "$salida"; then
    printf '%s\t%s\t%s\t%s\t%s\tOK\n' \
           "$candidato" "$modelo" "$posicion_cierre" "$residuo_cierre" "$salida" >> "$TABLA"
  else
    log "  $candidato: FALLO (ver el log)"
    printf '%s\t%s\t%s\t%s\t\tFALLO en la minimizacion\n' \
           "$candidato" "$modelo" "$posicion_cierre" "$residuo_cierre" >> "$TABLA"
    fallos=$((fallos + 1))
  fi
done < "$CAND"

log "FIN. Tabla: $TABLA"
log "Fallos: $fallos"
log "Siguiente paso: validar la topologia de los controles con"
log "  mm_run \$ENV_PY python $SCRIPTS/15_validar_topologia.py  (para medir cola_enhebrada)"
exit $(( fallos > 0 ? 1 : 0 ))
