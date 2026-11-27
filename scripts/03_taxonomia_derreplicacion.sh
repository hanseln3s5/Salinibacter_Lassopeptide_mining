#!/usr/bin/env bash
# =============================================================================
# 03_taxonomia_derreplicacion.sh
#   Verificacion taxonomica y desreplicacion del conjunto de genomas.
#
# MOTIVO METODOLOGICO (mejora clave frente a usar sin mas lo que devuelve NCBI):
#   1) Las etiquetas de especie de NCBI contienen errores y cepas mal asignadas.
#      Si un genoma que no es S. ruber entra en el pangenoma, infla
#      artificialmente el genoma accesorio y hace que el pangenoma parezca mas
#      "abierto" de lo que es: exactamente la magnitud que el TFM pretende medir.
#      -> Se verifica con GTDB-Tk (taxonomia estandarizada) y con ANI frente a la
#         cepa tipo (>= 95 % ANI = misma especie).
#   2) Muchos ensamblados publicos son re-secuenciaciones casi identicas de la
#      misma cepa. Contarlas varias veces duplica los mismos BGC y sesga tanto la
#      curva de rarefaccion como el recuento de familias de clusteres (GCF).
#      -> Se desreplica a >= 99,9 % ANI conservando el mejor ensamblado de cada
#         grupo de clones.
#
# Salidas: results/03b_taxonomia/{gtdbtk, ani_skani.tsv, grupos_clones.tsv}
#          data/genomes_final/   <- conjunto definitivo para todo lo que sigue
#          results/tables/tabla_S2_taxonomia_ani.tsv
# =============================================================================
source "$(dirname "$0")/config.sh"
start_log "03_taxonomia_derreplicacion"

mkdir -p "$TAX/gtdbtk" "$GENFIN"
n_in=$(ls "$GENQC"/*.fna 2>/dev/null | wc -l)
[[ $n_in -gt 0 ]] || die "No hay genomas en $GENQC. Ejecuta antes 02_qc_genomas.sh"
log "Genomas tras QC: $n_in"

# ---------------------------------------------------------------- 1. GTDB-Tk
# GTDB-Tk solo se ejecuta si su base de datos (~110 GB) esta configurada en
# GTDBTK_DATA_PATH. En este proyecto se omite deliberadamente: la delimitacion
# de especie se hace por ANI frente a la cepa tipo (>= 95 %), que no requiere
# ninguna base de datos y es el criterio estandar. La omision se declara en
# Materiales y metodos y queda registrada en el log.
if [[ -s "$TAX/gtdbtk/gtdbtk.bac120.summary.tsv" ]]; then
  log "[1/4] GTDB-Tk ya ejecutado; se reutiliza el resumen existente"
elif [[ -n "${GTDBTK_DATA_PATH:-}" && -d "${GTDBTK_DATA_PATH:-/no}" ]]; then
  log "[1/4] GTDB-Tk classify_wf (verificacion taxonomica independiente de NCBI)"
  mm_run "$ENV_CALIDAD" gtdbtk classify_wf \
      --genome_dir "$GENQC" \
      --extension fna \
      --out_dir "$TAX/gtdbtk" \
      --cpus "$THREADS" \
      --force 2>&1 | tee -a "$LOGFILE" \
    || log "AVISO: GTDB-Tk fallo; se continua con la verificacion por ANI"
else
  log "[1/4] GTDB-Tk OMITIDO (sin GTDBTK_DATA_PATH): la especie se delimita por ANI"
fi

# ------------------------------------------------------------------- 2. ANI
# skani: calculo de ANI todos-contra-todos muy rapido y preciso en el rango
# 95-100 %, que es justo el intervalo que interesa aqui (especie y clones).
log "[2/4] Matriz ANI todos-contra-todos (skani)"
ls "$GENQC"/*.fna > "$TAX/lista_genomas.txt"
# -l   : fichero con la lista de rutas de genomas (una por linea)
# -t   : hilos
# --full-matrix : matriz completa (no solo el triangulo inferior), mas facil de
#        leer despues desde el script de desreplicacion
# -s 90: umbral minimo de identidad que se reporta; por debajo no interesa
mm_run "$ENV_CALIDAD" skani triangle \
    -l "$TAX/lista_genomas.txt" \
    -t "$THREADS" \
    --full-matrix \
    -s 90 \
    -o "$TAX/ani_matriz.txt" 2>&1 | tee -a "$LOGFILE" \
  || log "AVISO: skani fallo; se intentara con fastANI"

# Alternativa con fastANI (en el entorno de anvi'o y en 'calidad') si skani falla
if [[ ! -s "$TAX/ani_matriz.txt" ]]; then
  log "    usando fastANI (--ql/--rl: misma lista como consulta y referencia)"
  mm_run "$ENV_CALIDAD" fastANI \
      --ql "$TAX/lista_genomas.txt" \
      --rl "$TAX/lista_genomas.txt" \
      -t "$THREADS" \
      -o "$TAX/ani_pares.tsv" 2>&1 | tee -a "$LOGFILE"
fi

# ------------------------------------------- 3. Desreplicacion y conjunto final
# El script propio: (a) comprueba que cada genoma esta >= ANI_ESPECIE del resto
# del grupo principal (descarta los que no son S. ruber), (b) agrupa por
# >= ANI_CLON y conserva un representante por grupo (el de mayor calidad segun
# la tabla S1), y (c) enlaza el conjunto definitivo en data/genomes_final.
log "[3/4] Verificacion de especie y desreplicacion de clones (ANI especie >= $ANI_ESPECIE, clon >= $ANI_CLON)"
mm_run "$ENV_PY" python "$SCRIPTS/utils/derreplicar_ani.py" \
    --matriz    "$TAX/ani_matriz.txt" \
    --pares     "$TAX/ani_pares.tsv" \
    --gtdbtk    "$TAX/gtdbtk/gtdbtk.bac120.summary.tsv" \
    --calidad   "$TABLES/tabla_S1_genomas_seleccionados.tsv" \
    --genomes   "$GENQC" \
    --outdir    "$GENFIN" \
    --tabla     "$TABLES/tabla_S2_taxonomia_ani.tsv" \
    --grupos    "$TAX/grupos_clones.tsv" \
    --ani-especie "$ANI_ESPECIE" \
    --ani-clon    "$ANI_CLON" \
    --referencia  "$GENOMA_REFERENCIA" \
    --n-objetivo  "$N_GENOMAS_OBJETIVO" 2>&1 | tee -a "$LOGFILE"

# ------------------------------------------------------------- 4. Resumen
log "[4/4] Resumen del conjunto definitivo"
n_fin=$(ls "$GENFIN"/*.fna 2>/dev/null | wc -l)
log "Conjunto final de genomas: $n_fin  -> $GENFIN"
log "Tabla suplementaria S2 (taxonomia + ANI + representantes): $TABLES/tabla_S2_taxonomia_ani.tsv"
log "IMPORTANTE: a partir de aqui todos los pasos usan \$GENFIN, no \$GEN."
log "=== Fin ==="
