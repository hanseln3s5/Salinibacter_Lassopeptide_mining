#!/usr/bin/env bash
# =============================================================================
# 09_deepbgc.sh - Deteccion ortogonal de BGC con aprendizaje profundo (DeepBGC)
#
# ¿Para que, si ya se ha pasado antiSMASH? Porque antiSMASH detecta por reglas
# basadas en HMM: solo encuentra lo que se parece a lo ya descrito. DeepBGC
# (Hannigan et al., 2019) usa un modelo de secuencia de dominios Pfam entrenado,
# por lo que puede recuperar clusteres atipicos que las reglas no capturan.
#
# Uso en este TFM: NO sustituye a antiSMASH. Se emplea como control de
# sensibilidad -> permite afirmar en la discusion que las regiones candidatas se
# detectan por dos aproximaciones independientes (reglas + modelo), lo que
# refuerza el catalogo y acota el riesgo de falsos negativos. Un revisor valora
# mucho esta comprobacion cruzada.
#
# Salida: results/04b_deepbgc/<genoma>/  + tabla combinada de concordancia
# =============================================================================
source "$(dirname "$0")/config.sh"
start_log "09_deepbgc"

n_in=$(ls "$GENFIN"/*.fna 2>/dev/null | wc -l)
[[ $n_in -gt 0 ]] || die "No hay genomas en $GENFIN"
log "Genomas: $n_in"

# DeepBGC necesita descargar sus modelos y HMM la primera vez. Si no estan,
# el paso se omite sin romper el flujo (es un analisis complementario).
mm_run "$ENV_DEEPBGC" deepbgc download >> "$LOGFILE" 2>&1 \
  || log "AVISO: no se pudieron descargar/verificar los modelos de DeepBGC"

i=0
for fasta in "$GENFIN"/*.fna; do
  g=$(basename "$fasta" .fna)
  i=$((i+1))
  salida="$DBGC/$g"
  if [[ -s "$salida/${g}.bgc.tsv" ]]; then
    log "[$i/$n_in] $g: ya procesado, se omite"; continue
  fi
  log "[$i/$n_in] DeepBGC en $g"
  # --score 0.5   : umbral del clasificador (valor por defecto recomendado)
  # --prodigal-meta-mode : util en ensamblados fragmentados con contigs cortos
  # --classifier-score 0.5 : umbral para asignar clase de producto
  mm_run "$ENV_DEEPBGC" deepbgc pipeline \
      --output "$salida" \
      --score 0.5 \
      --classifier-score 0.5 \
      --prodigal-meta-mode \
      "$fasta" >> "$LOGFILE" 2>&1 \
    || log "AVISO: DeepBGC fallo en $g"
done

# ------------------------------------------- tabla combinada de candidatos
# Se concatenan los .bgc.tsv anadiendo el nombre del genoma como primera columna.
log "Combinando resultados de DeepBGC"
{
  primero=1
  for f in "$DBGC"/*/*.bgc.tsv; do
    [[ -e "$f" ]] || continue
    g=$(basename "$(dirname "$f")")
    if [[ $primero -eq 1 ]]; then
      printf 'genoma\t'; head -1 "$f"; primero=0
    fi
    # tail -n +2 : salta la cabecera de cada fichero
    tail -n +2 "$f" | sed "s/^/$g\t/"
  done
} > "$DBGC/deepbgc_todos.tsv"

log "Candidatos DeepBGC: $(( $(wc -l < "$DBGC/deepbgc_todos.tsv") - 1 ))"
log "Tabla combinada: $DBGC/deepbgc_todos.tsv"
log "La concordancia antiSMASH/DeepBGC se calcula en el paso 11."
log "=== Fin ==="
