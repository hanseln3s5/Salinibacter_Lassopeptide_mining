#!/usr/bin/env bash
# =============================================================================
# 10_bigscape_bigslice.sh - Agrupacion de BGC en familias (GCF) y contraste
#                           frente al espacio quimico conocido
#
# Tres analisis complementarios:
#
#  1. BiG-SCAPE 2.0.3 (Navarro-Munoz et al., 2020)
#     Red de similitud entre BGC -> familias de clusteres (GCF). Es el paso que
#     convierte un inventario de cientos de regiones en un numero manejable de
#     entidades no redundantes. Se incluye MIBiG: si una GCF contiene una entrada
#     de MIBiG, el cluster NO es novedoso; si ninguna GCF del genoma la contiene,
#     hay candidato a novedad (siempre que el operon este integro, ver paso 11).
#     - Se usan dos puntos de corte (0,3 estandar y 0,5) como analisis de
#       sensibilidad: una conclusion que cambia al mover el corte no es robusta.
#
#  2. CORASON (incluido en BiG-SCAPE) reconstruye la variacion del contexto
#     genico alrededor de un gen de referencia -> figura de arquitectura del
#     cluster del lassopeptido priorizado.
#
#  3. BiG-SLiCE (Kautsar et al., 2021a) con --query: situa los BGC propios en el
#     espacio de familias de BiG-FAM (>1,2 millones de BGC). Permite afirmar la
#     novedad frente a TODO lo depositado, no solo frente a MIBiG, que es lo que
#     exige una publicacion.
#
# Salidas: results/05_bigscape/ , results/05b_bigslice/
# =============================================================================
source "$(dirname "$0")/config.sh"
start_log "10_bigscape_bigslice"

n_reg=$(ls "$AS"/regiones_gbk/*.gbk 2>/dev/null | wc -l)
[[ $n_reg -gt 0 ]] || die "No hay regiones en $AS/regiones_gbk. Ejecuta antes 08_antismash.sh"
log "Regiones de entrada: $n_reg"

# ------------------------------------------------------------ 1. BiG-SCAPE 2
# cluster      : modo de analisis de red de similitud
# -i / -o      : regiones .gbk de antiSMASH / directorio de salida
# --mibig-version : incluye los BGC de referencia de MIBiG en la red
# --gcf-cutoffs: puntos de corte de distancia para definir GCF
# --include-singletons : conserva los BGC que no agrupan con nadie (pueden ser
#                        precisamente los interesantes, o artefactos de borde)
# --cores      : hilos
log "[1/3] BiG-SCAPE 2: red de similitud y familias de clusteres (GCF)"
if [[ -d "$BIGS/salida" && -n "$(ls -A "$BIGS/salida" 2>/dev/null)" ]]; then
  log "    salida existente; se omite (borra $BIGS/salida para recalcular)"
else
  # --pfam-path: se le pasa el Pfam-A que ya esta instalado en el sistema, de
  # modo que BiG-SCAPE no descarga una segunda copia de la misma base de datos.
  OPT_PFAM=(); [[ -s "$PFAM_HMM" ]] && OPT_PFAM=(--pfam-path "$PFAM_HMM")
  mm_run "$ENV_BIGS" bigscape cluster \
      -i "$AS/regiones_gbk" \
      -o "$BIGS/salida" \
      "${OPT_PFAM[@]}" \
      --mibig-version "$MIBIG_VERSION" \
      --gcf-cutoffs "$BIGSCAPE_CUTOFFS" \
      --include-singletons \
      --cores "$THREADS" 2>&1 | tee -a "$LOGFILE" \
    || log "AVISO: BiG-SCAPE fallo (revisa que las bases de datos Pfam/MIBiG esten descargadas)"
fi

# ------------------------------------------------------------- 2. CORASON
# Se ejecuta solo sobre la clase de lassopeptidos, para generar la figura de
# contexto genico comparado del cluster priorizado.
log "[2/3] CORASON sobre los clusteres de lassopeptido (contexto genico)"
mkdir -p "$BIGS/lasso_gbk"
# Se seleccionan las regiones cuya anotacion de producto contiene 'lasso'
for r in "$AS"/regiones_gbk/*.gbk; do
  if grep -qi "lassopeptide\|lanthipeptide_class\|product=\"lasso" "$r" 2>/dev/null; then
    ln -sf "$r" "$BIGS/lasso_gbk/$(basename "$r")"
  fi
done
n_lasso=$(ls "$BIGS"/lasso_gbk/*.gbk 2>/dev/null | wc -l)
log "    regiones con senal de lassopeptido: $n_lasso"
if [[ $n_lasso -gt 1 ]]; then
  OPT_PFAM=(); [[ -s "$PFAM_HMM" ]] && OPT_PFAM=(--pfam-path "$PFAM_HMM")
  mm_run "$ENV_BIGS" bigscape cluster \
      -i "$BIGS/lasso_gbk" \
      -o "$BIGS/salida_lasso" \
      "${OPT_PFAM[@]}" \
      --mibig-version "$MIBIG_VERSION" \
      --gcf-cutoffs "0.3" \
      --include-singletons \
      --cores "$THREADS" 2>&1 | tee -a "$LOGFILE" || log "AVISO: fallo el analisis especifico de lassopeptidos"
fi

# ------------------------------------------------------------ 3. BiG-SLiCE
# Estructura de entrada que exige BiG-SLiCE: un directorio con subcarpetas por
# "dataset" y un fichero datasets.tsv que las describe.
log "[3/3] BiG-SLiCE: vectorizacion de BGC y contraste frente a BiG-FAM"
IN_BS="$BSLICE/entrada"
# El dataset se llama como la etiqueta corta del conjunto ($ETIQUETA_MIN, p. ej.
# "sruber"), y el linaje sale de las variables TAX_* de config.sh: asi el bloque
# no menciona ninguna especie concreta.
DATASET="$ETIQUETA_MIN"
TAX_TSV="taxonomy/${DATASET}_taxonomy.tsv"
mkdir -p "$IN_BS/$DATASET"
# Se enlazan los directorios de salida de antiSMASH por genoma (BiG-SLiCE los lee)
for d in "$AS"/*/; do
  g=$(basename "$d")
  [[ "$g" == "regiones_gbk" || "$g" == "json" ]] && continue
  ln -sfn "$d" "$IN_BS/$DATASET/$g"
done
printf '# Dataset name\tPath to folder\tPath to taxonomy\tDescription\n' > "$IN_BS/datasets.tsv"
printf '%s\t%s\t%s\t%s\n' \
    "$DATASET" "$DATASET" "$TAX_TSV" "$TAXON_ESPECIE TFM" >> "$IN_BS/datasets.tsv"
mkdir -p "$IN_BS/taxonomy"
# Taxonomia minima requerida (una fila por genoma)
{
  printf 'Genome folder\tKingdom\tPhylum\tClass\tOrder\tFamily\tGenus\tSpecies\tOrganism\n'
  for d in "$IN_BS/$DATASET"/*/; do
    g=$(basename "$d")
    printf '%s/\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$g" \
        "$TAX_REINO" "$TAX_FILO" "$TAX_CLASE" "$TAX_ORDEN" "$TAX_FAMILIA" \
        "$TAXON_GENERA" "$TAXON_ESPECIE" "$g"
  done
} > "$IN_BS/$TAX_TSV"

# --threshold 0.4 : umbral de distancia para GCF (valor por defecto de BiG-SLiCE)
mm_run "$ENV_BSLICE" bigslice \
    -i "$IN_BS" \
    "$BSLICE/salida" \
    --threshold 0.4 \
    -t "$THREADS" 2>&1 | tee -a "$LOGFILE" \
  || log "AVISO: BiG-SLiCE fallo (requiere su HMM propio: 'download_bigslice_hmmdb')"

log "BiG-SCAPE: $BIGS/salida   (red, GCF, figura interactiva)"
log "BiG-SLiCE: $BSLICE/salida (ejecutar 'bigslice --program_db_folder ... ' para la interfaz web)"
log "=== Fin ==="
