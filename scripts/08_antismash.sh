#!/usr/bin/env bash
# =============================================================================
# 08_antismash.sh - Mineria de clusteres de genes biosinteticos (antiSMASH 8.0.4)
#
# ENTRADA: los .gbk de Prokka (no los de NCBI), para que las coordenadas y los
# identificadores de gen sean los mismos en todo el proyecto.
#
# DECISIONES METODOLOGICAS (y por que importan para publicar):
#  * --genefinding-tool none : se conservan las CDS de Prokka. Si se deja que
#    antiSMASH vuelva a llamar genes, las coordenadas dejan de coincidir con el
#    pangenoma y con BiG-SCAPE, y los recuentos ya no son comparables.
#  * --hmmdetection-strictness relaxed : mayor sensibilidad. Los RiPP (y en
#    particular los lassopeptidos) tienen precursores cortos y poco conservados;
#    en modo "strict" se pierden clusteres reales. La contrapartida (mas falsos
#    positivos) se resuelve despues en la priorizacion y con RODEO/RREFinder.
#  * Se activan TODOS los modulos comparativos y funcionales: sin KnownClusterBlast
#    y ClusterCompare no se puede argumentar novedad, y sin clusterhmmer/Pfam2GO
#    no se puede describir la funcion putativa del entorno genico.
#  * --cc-mibig / --cb-knownclusters : contraste frente a MIBiG 4.0, que define
#    el limite de lo experimentalmente conocido (Terlouw et al., 2025).
#
# Salida: results/04_antismash/<genoma>/  (index.html, *.gbk por region, JSON)
# =============================================================================
source "$(dirname "$0")/config.sh"
start_log "08_antismash"

mkdir -p "$AS/regiones_gbk" "$AS/json"

n_in=$(ls "$PROKKA_DIR"/gbk/*.gbk 2>/dev/null | wc -l)
[[ $n_in -gt 0 ]] || die "No hay .gbk en $PROKKA_DIR/gbk. Ejecuta antes 04_anotacion_prokka.sh"
log "Genomas a minar: $n_in | strictness: $AS_STRICTNESS"

i=0
for gbk in "$PROKKA_DIR"/gbk/*.gbk; do
  g=$(basename "$gbk" .gbk)
  i=$((i+1))
  salida="$AS/$g"

  # Idempotente: si ya existe el JSON de resultados, no se repite el genoma
  if [[ -s "$salida/$g.json" || -s "$salida/index.html" ]]; then
    log "[$i/$n_in] $g: ya minado, se omite"
  else
    log "[$i/$n_in] antiSMASH en $g"
    mm_run "$ENV_AS" antismash \
        --taxon bacteria \
        --genefinding-tool none \
        --hmmdetection-strictness "$AS_STRICTNESS" \
        --cb-general \
        --cb-knownclusters \
        --cb-subclusters \
        --clusterhmmer \
        --tigrfam \
        --asf \
        --pfam2go \
        --rre \
        --cc-mibig \
        --smcog-trees \
        --fullhmmer \
        --output-dir "$salida" \
        --output-basename "$g" \
        --cpus "$THREADS" \
        --logfile "$salida/antismash.log" \
        "$gbk" >> "$LOGFILE" 2>&1 \
      || { log "AVISO: antiSMASH fallo en $g; se continua"; continue; }
  fi
  # Nota sobre las opciones:
  #   --cb-general        : ClusterBlast frente a todos los BGC predichos
  #   --cb-subclusters    : subclusteres de precursores conocidos
  #   --clusterhmmer/--tigrfam/--fullhmmer : anotacion de dominios del entorno
  #   --asf               : Active Site Finder (sitios activos de enzimas)
  #   --rre               : deteccion del RiPP Recognition Element (clave en RiPP)
  #   --smcog-trees       : arboles de ortologia de genes del metabolismo secundario
  #   --cc-mibig          : ClusterCompare frente a MIBiG

  # Centralizar las regiones y el JSON facilita los pasos 09-12
  for r in "$salida"/*region*.gbk; do
    [[ -e "$r" ]] && ln -sf "$r" "$AS/regiones_gbk/$(basename "$r")"
  done
  [[ -s "$salida/$g.json" ]] && ln -sf "$salida/$g.json" "$AS/json/$g.json"
done

n_reg=$(ls "$AS"/regiones_gbk/*.gbk 2>/dev/null | wc -l)
log "Regiones biosinteticas detectadas en total: $n_reg"
log "Regiones centralizadas en: $AS/regiones_gbk (entrada de BiG-SCAPE)"
log "JSON centralizados en: $AS/json (entrada del parser del paso 11)"
log "=== Fin ==="
