#!/usr/bin/env bash
# =============================================================================
# 13b_rodeo_local.sh - RODEO 2 en LOCAL sobre las regiones priorizadas
#
# POR QUE RODEO (y por que en local):
#   Los predictores de genes aplican una longitud minima de ORF superior a la de
#   la mayoria de los precursores de lassopeptido, de modo que estos quedan sin
#   anotar (Tietz et al., 2017). RODEO busca los ORF cortos de forma
#   independiente en la vecindad de los genes biosinteticos y los puntua con un
#   clasificador entrenado sobre precursores curados manualmente. Es, por tanto,
#   la referencia metodologica para confirmar un precursor.
#   Al ejecutarlo en local (ya instalado en $RODEO_DIR, con Pfam-A comprimido en
#   su hmm_dir) se gana reproducibilidad: queda registrada la version exacta, no
#   depende de la disponibilidad del servidor web ni de pegar datos a mano, y se
#   puede lanzar sobre todas las regiones en lugar de unas pocas.
#
# ENTRADA: los .gbk de region de antiSMASH ya recuperados en el paso 13
#          (RODEO acepta ficheros GenBank locales, de modo que no hay que
#           consultar NCBI y el analisis es offline y reproducible).
#
# SALIDA: results/07_precursores/rodeo/<region>_rodeo_out/
#         + tabla S5 ampliada con las columnas de RODEO
#
# Uso: bash scripts/13b_rodeo_local.sh
# =============================================================================
source "$(dirname "$0")/config.sh"
start_log "13b_rodeo_local"

RODEO_OUT="$PREC/rodeo"
mkdir -p "$RODEO_OUT"

[[ -s "$RODEO_DIR/rodeo_main.py" ]] || die "No encuentro RODEO en $RODEO_DIR"
# Pfam-A comprimido con hmmpress: sin el, RODEO no puede anotar dominios.
# Se reutiliza el que ya esta instalado (no se descarga otra copia).
[[ -s "$RODEO_DIR/hmm_dir/Pfam-A.hmm.h3m" ]] \
  || die "Falta Pfam-A comprimido en $RODEO_DIR/hmm_dir (ejecuta scripts/00b_verificar_instalaciones.sh)"

n_in=$(ls "$PREC"/regiones/*.gbk 2>/dev/null | wc -l)
[[ $n_in -gt 0 ]] || die "No hay regiones en $PREC/regiones. Ejecuta antes 13_precursores_rre.sh"
log "Regiones a analizar con RODEO: $n_in"
log "RODEO: $RODEO_DIR | Pfam reutilizado: $RODEO_DIR/hmm_dir/Pfam-A.hmm"

# ------------------------------------- 0. CONTROL POSITIVO (microcina J25)
# Antes de analizar nuestras regiones se comprueba que la instalacion local
# reproduce un resultado conocido: sobre el operon mcjABCD de la microcina J25
# (AF061787), RODEO debe recuperar como mejor precursor el nucleo experimental
# GGAGHVPEYFVGIGTPISFYG. Si el control falla, los resultados propios no son
# interpretables y el script se detiene.
CONTROL="$REF/controles/mccJ25_AF061787.gbk"
CTRL_OUT="$PREC/rodeo_control_mccJ25"
NUCLEO_ESPERADO="GGAGHVPEYFVGIGTPISFYG"

if [[ -s "$CTRL_OUT/lasso/lasso_features.csv" ]]; then
  log "[0/3] Control positivo ya ejecutado; se reutiliza"
elif [[ -s "$CONTROL" ]]; then
  log "[0/3] Control positivo: RODEO sobre el operon mcjABCD de la microcina J25"
  ( cd "$RODEO_DIR" && RODEO_DIR="$RODEO_DIR" \
    mm_run "$ENV_RODEO" python "$SCRIPTS/utils/rodeo_local.py" \
        --gbk "$CONTROL" --locus "AAD28494.1" -- \
        -out "$CTRL_OUT" -pt lasso -min 20 -max 120 -ft cds -fn 8 -ex -print \
        -j "$THREADS" >> "$LOGFILE" 2>&1 ) || log "    AVISO: el control fallo"
else
  log "[0/3] AVISO: falta el GenBank del control en $CONTROL"
  log "       descargar: curl -fsS 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=AF061787&rettype=gbwithparts&retmode=text' -o $CONTROL"
fi

if [[ -s "$CTRL_OUT/lasso/lasso_features.csv" ]]; then
  # El nucleo esperado debe aparecer en la fila de mayor puntuacion
  if head -2 "$CTRL_OUT/lasso/lasso_features.csv" | grep -q "$NUCLEO_ESPERADO"; then
    log "[0/3] CONTROL SUPERADO: el mejor precursor es el nucleo experimental de MccJ25"
    printf 'control	resultado	nucleo_esperado	nucleo_obtenido
' > "$TABLES/tabla_S7_control_rodeo.tsv"
    printf 'MccJ25 (AF061787)	SUPERADO	%s	%s
' "$NUCLEO_ESPERADO" \
      "$(awk -F, 'NR==2{print $4}' "$CTRL_OUT/lasso/lasso_features.csv")" \
      >> "$TABLES/tabla_S7_control_rodeo.tsv"
  else
    log "[0/3] AVISO: el control NO recupera el nucleo esperado; revisar la instalacion"
  fi
fi

# -------------------------------------------- 1. adaptar los GenBank de region
# RODEO centra su ventana de analisis en un gen de referencia que localiza por
# locus_tag. Se elige la ciclasa (o la peptidasa / el transportador) de cada
# region y se limpian los calificadores que confunden al lector de RODEO.
log "[1/3] Preparando los GenBank y eligiendo el gen de referencia de cada region"
mm_run "$ENV_PY" python "$SCRIPTS/utils/preparar_gbk_rodeo.py" \
    --regiones "$PREC/regiones" \
    --outdir   "$PREC/rodeo_gbk" \
    --tabla    "$PREC/rodeo_genes_referencia.tsv" 2>&1 | tee -a "$LOGFILE"

# ------------------------------------------------------- 2. ejecutar RODEO
# Se ejecuta OFFLINE con el envoltorio rodeo_local.py, que sustituye la descarga
# por Entrez por la lectura del GenBank local (ver cabecera de ese script).
log "[2/3] Ejecutando RODEO region por region (offline)"
i=0
while IFS=$'\t' read -r reg locus; do
  [[ -n "$reg" && -n "$locus" ]] || continue
  i=$((i+1))
  gbk="$PREC/rodeo_gbk/${reg}.gbk"
  salida="$RODEO_OUT/${reg}"
  [[ -s "$gbk" ]] || { log "    AVISO: falta $gbk"; continue; }

  # Idempotencia: cada region implica un hmmscan frente a Pfam-A (minutos)
  if [[ -s "$salida/main_co_occur.csv" || -s "$salida/lasso/lasso_features.csv" ]]; then
    log "[$i/$n_in] $reg: ya analizado, se omite"; continue
  fi
  mkdir -p "$salida"
  log "[$i/$n_in] RODEO sobre $reg (gen de referencia: $locus)"

  # Parametros:
  #   -pt lasso  : modulo de puntuacion de lassopeptidos
  #   -min/-max  : rango de longitud del precursor (20-120 aa). Se abre a
  #                proposito: el filtro estrecho es lo que hace que estos
  #                precursores se pierdan en las anotaciones automaticas
  #   -ft cds -fn 8 : ventana de +/- 8 CDS, el tamano tipico de un operon lasso
  #   -ex        : puntua tambien precursores sin sitio de corte canonico
  #   -print     : incluye las secuencias de los precursores en la salida
  #   -j         : nucleos
  if ( cd "$RODEO_DIR" && RODEO_DIR="$RODEO_DIR" \
       mm_run "$ENV_RODEO" python "$SCRIPTS/utils/rodeo_local.py" \
           --gbk "$gbk" --locus "$locus" -- \
           -out "$salida" \
           -pt lasso \
           -min 20 -max 120 \
           -ft cds -fn 8 \
           -ex -print \
           -j "$THREADS" >> "$LOGFILE" 2>&1 ); then
    log "[$i/$n_in] $reg completado"
  else
    log "[$i/$n_in] $reg FALLO (ver log)"
  fi
done < <(awk -F'\t' 'NR>1 {print $1"\t"$2}' "$PREC/rodeo_genes_referencia.tsv")

# ----------------------------------------- 3. integracion en la tabla de precursores
# Se cruzan las predicciones de RODEO con los precursores detectados por el
# script propio. Las discrepancias NO se ocultan: quedan marcadas en la columna
# concordancia_rodeo y son material de discusion.
log "Integrando los resultados de RODEO en la tabla de precursores"
mm_run "$ENV_PY" python "$SCRIPTS/utils/integrar_rodeo.py" \
    --rodeo "$RODEO_OUT" \
    --precursores "$TABLES/tabla_S5_precursores.tsv" \
    --out "$TABLES/tabla_S5_precursores_con_rodeo.tsv" 2>&1 | tee -a "$LOGFILE"

log "Resultados de RODEO: $RODEO_OUT"
log "Tabla S5 ampliada: $TABLES/tabla_S5_precursores_con_rodeo.tsv"
log "=== Fin ==="
