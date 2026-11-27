#!/usr/bin/env bash
# Acelerador del paso 09: procesa en paralelo los genomas del FINAL de la lista
# con el MISMO comando y parámetros que 09_deepbgc.sh. El bucle principal de
# 09_deepbgc.sh omite los genomas que ya tengan <g>.bgc.tsv, así que no hay
# duplicados. Se dejan al bucle principal los genomas anteriores a DESDE para que
# no coincida con un trabajador. Pausa si el DIMM llega a >=83 °C.
# Uso: DESDE=53 NPAR=14 bash scripts/utils/09_deepbgc_paralelo.sh
source "$(dirname "$0")/../config.sh"
DESDE=${DESDE:-53}; NPAR=${NPAR:-14}
LOGP="$RES/logs/09_deepbgc_paralelo.log"
uno() {
  fasta=$1; g=$(basename "$fasta" .fna); salida="$DBGC/$g"
  [[ -s "$salida/${g}.bgc.tsv" ]] && exit 0
  while t=$(sensors 2>/dev/null | awk '/spd5118/{f=1} f&&/temp1/{gsub(/[+°C]/,"",$2); print int($2); f=0}' | sort -n | tail -1); [[ ${t:-0} -ge 83 ]]; do
    echo "[$(date '+%F %T')] DIMM ${t} C: pausa antes de $g" >> "$LOGP"; sleep 60; done
  echo "[$(date '+%F %T')] INICIO $g" >> "$LOGP"
  rm -rf "$salida"   # restos de un intento incompleto
  mm_run "$ENV_DEEPBGC" deepbgc pipeline --output "$salida" --score 0.5 \
      --classifier-score 0.5 --prodigal-meta-mode "$fasta" > "$RES/logs/09_deepbgc_par_${g}.log" 2>&1 \
    && echo "[$(date '+%F %T')] FIN OK $g" >> "$LOGP" || echo "[$(date '+%F %T')] FALLO $g" >> "$LOGP"
}
export -f uno; export LOGP
ls "$GENFIN"/*.fna | tail -n +"$DESDE" | xargs -P "$NPAR" -I{} bash -c 'uno "$@"' _ {}
echo "[$(date '+%F %T')] paralelo terminado" >> "$LOGP"
