#!/usr/bin/env bash
# qc_genomas.sh - Control de calidad de los ensamblados y conjunto de trabajo
#Por que es el paso critico del TFM? Un ensamblado fragmentado parte los
#clusteres biosinteticos en varios contigs, de modo que (i) se dejan de detectar
#BGC reales y (ii) los que se detectan aparecen incompletos y se interpretan
#erroneamente como "novedosos" (el aviso explicito de BGC Atlas, Bagci et al.
#2025). Filtrar antes de minar no es cosmetico: condiciona los resultados.

#Metricas de ensamblado: n contigs, longitud, N50/L50/N90, %GC  (script propio)
#Metricas de genoma: completitud y contaminacion (CheckM2 1.1.0)

# Uso: bash scripts/qc_genomas.sh

source "$(dirname "$0")/config.sh"
start_log "qc_genomas"

mkdir -p "$QC/checkm2"

#Comprobacion previa: sin genomas descargados no hay nada que evaluar y el proceso
#no podra seguir
n_in=$(ls "$GEN"/*.fna 2>/dev/null | wc -l)
[[ $n_in -gt 0 ]] || die "No hay FASTA en $GEN. Ejecuta antes 01_descarga_genomas.sh"
log "Genomas de entrada: $n_in"

#1. Estadisticas de ensamblado
log "[1/3] Metricas de ensamblado (contigs, longitud, N50, L50, N90, GC)"
mm_run "$ENV_PY" python "$SCRIPTS/utils/assembly_stats.py" \
    --indir "$GEN" \
    --out   "$QC/estadisticas_ensamblados.tsv" 2>&1 | tee -a "$LOGFILE"

#2.CheckM2 (completitud/contaminacion)
#CheckM2 usa modelos de aprendizaje automatico en lugar de juegos fijos de
#marcadores, por lo que, se comporta mejor que CheckM1 en linajes poco
#representados en las bases de datos, como es el caso de Salinibacter.
if [[ -s "$QC/checkm2/quality_report.tsv" ]]; then
  log "[2/3] CheckM2 ya ejecutado previamente; se reutiliza quality_report.tsv"
else
  log "[2/3] CheckM2: completitud y contaminacion (puede tardar bastante)"
  # --extension .fna  : extension de los ficheros de entrada
  # --threads         : paralelizacion
  # --force           : sobreescribe una ejecucion anterior incompleta
  mm_run "$ENV_CHECKM2" checkm2 predict \
      --input  "$GEN" \
      --extension .fna \
      --output-directory "$QC/checkm2" \
      --threads "$THREADS" \
      --database_path "$CHECKM2DB" \
      --force 2>&1 | tee -a "$LOGFILE" \
    || log "AVISO: CheckM2 fallo. Si falta la base de datos: 'micromamba run -n $ENV_CHECKM2 checkm2 database --download --path $REF/checkm2_db'. Se continua solo con metricas de ensamblado."
fi

#3. Filtrado y seleccion
#Se deja un registro de cada descarte y de su motivo: la tabla de descartes es
#tan importante como la de incluidos a la hora de publicar el conjunto de datos.
#Se conservan TODOS los genomas que superan los criterios de calidad; el
#recorte al tamano objetivo se hace en el paso 03, una vez delimitada la
#especie por ANI (de lo contrario el conjunto se llenaria de congeneres).
log "[3/3] Aplicando criterios de calidad (sin limitar el numero de genomas)"
mm_run "$ENV_PY" python "$SCRIPTS/utils/seleccionar_genomas.py" \
    --stats        "$QC/estadisticas_ensamblados.tsv" \
    --checkm2      "$QC/checkm2/quality_report.tsv" \
    --metadata     "$META/metadata_todos.tsv" \
    --genomes      "$GEN" \
    --outdir       "$GENQC" \
    --tabla        "$TABLES/tabla_S1_genomas_seleccionados.tsv" \
    --descartados  "$QC/genomas_descartados.tsv" \
    --max-contigs      "$MAX_CONTIGS" \
    --min-n50          "$MIN_N50" \
    --min-len          "$MIN_LEN" \
    --max-len          "$MAX_LEN" \
    --min-completitud  "$MIN_COMPLETITUD" \
    --max-contaminacion "$MAX_CONTAMINACION" \
    --n-objetivo       0 \
    --referencia       "$GENOMA_REFERENCIA" 2>&1 | tee -a "$LOGFILE"

log "Genomas que superan el QC: $(ls "$GENQC"/*.fna 2>/dev/null | wc -l) -> $GENQC"
log "Tabla suplementaria S1: $TABLES/tabla_S1_genomas_seleccionados.tsv"
log "=== Fin ==="
