#!/usr/bin/env bash
# =============================================================================
# 19_reproducibilidad.sh - Paquete de reproducibilidad para el deposito y la
#                          publicacion posterior del trabajo
#
# Lo que genera (es lo que piden las revistas en "Data availability" y lo que
# hace que el trabajo sea reutilizable por terceros):
#   1. Exportacion de los entornos software usados (YAML + lista explicita)
#   2. Tabla de versiones de todas las herramientas
#   3. Sumas de comprobacion (SHA-256) de los genomas de entrada y de las tablas
#      de resultados -> cualquiera puede verificar que trabaja con los mismos datos
#   4. MANIFEST con el inventario de ficheros, tamanos y fechas
#   5. Fichero de accesiones de NCBI del conjunto final (lo que se cita)
#   6. Copia del codigo y de las tablas en la carpeta repositorio/
#
# Uso: bash scripts/19_reproducibilidad.sh
# =============================================================================
source "$(dirname "$0")/config.sh"
start_log "19_reproducibilidad"

REPO="$PROJ/repositorio"
mkdir -p "$REPO/environments" "$REPO/scripts" "$REPO/tables" "$REPO/figures" "$REPO/metadata"

# ------------------------------------------------- 1. Entornos software
log "[1/6] Exportando los entornos micromamba usados"
for env in "$ENV_DL" "$ENV_PROKKA" "$ENV_ANVIO" "$ENV_AS" "$ENV_BIGS" \
           "$ENV_CALIDAD" "$ENV_PHYLO" "$ENV_DEEPBGC" "$ENV_RRE" "$ENV_PY"; do
  # --from-history: solo los paquetes pedidos explicitamente (YAML portable
  # entre plataformas). El export completo se guarda tambien, por exactitud.
  "$MM" env export -n "$env" --from-history > "$REPO/environments/${env}.yml" 2>/dev/null \
    && log "    $env -> environments/${env}.yml"
  "$MM" env export -n "$env" > "$REPO/environments/${env}.completo.yml" 2>/dev/null || true
done

# ------------------------------------------------- 2. Versiones
log "[2/6] Tabla de versiones de software"
bash "$SCRIPTS/00_check_entorno.sh" >> "$LOGFILE" 2>&1 || true
cp -f "$TABLES/versiones_software.tsv" "$REPO/metadata/" 2>/dev/null || true

# ------------------------------------------------- 3. Sumas de comprobacion
log "[3/6] Calculando SHA-256 de los datos de entrada y los resultados"
# Los genomas de entrada: garantiza que se analizan exactamente los mismos
( cd "$GENFIN" 2>/dev/null && sha256sum ./*.fna 2>/dev/null ) \
  > "$REPO/metadata/sha256_genomas_finales.txt" || true
# Las tablas de resultados: detecta cualquier cambio posterior
( cd "$TABLES" 2>/dev/null && sha256sum ./*.tsv 2>/dev/null ) \
  > "$REPO/metadata/sha256_tablas.txt" || true
log "    genomas: $(wc -l < "$REPO/metadata/sha256_genomas_finales.txt" 2>/dev/null || echo 0) ficheros"

# ------------------------------------------------- 4. MANIFEST
log "[4/6] Generando MANIFEST del proyecto"
{
  printf 'ruta_relativa\ttamano_bytes\tfecha_modificacion\n'
  # find ... -printf: ruta, tamano y fecha en una sola pasada
  find "$RES" "$DATA" -maxdepth 3 -type f \
       \( -name '*.tsv' -o -name '*.txt' -o -name '*.fna' -o -name '*.faa' \
          -o -name '*.gbk' -o -name '*.pdb' -o -name '*.json' \) \
       -printf '%P\t%s\t%TY-%Tm-%Td\n' 2>/dev/null | sort
} > "$REPO/metadata/MANIFEST.tsv"
log "    $(( $(wc -l < "$REPO/metadata/MANIFEST.tsv") - 1 )) ficheros inventariados"

# ------------------------------------------------- 5. Accesiones citables
log "[5/6] Lista de accesiones del conjunto final (para 'Data availability')"
if [[ -s "$TABLES/tabla_S2_taxonomia_ani.tsv" ]]; then
  # Solo los representantes (los genomas realmente analizados)
  awk -F'\t' 'NR==1 {for(i=1;i<=NF;i++) h[$i]=i; next}
              $h["estado"]=="representante" {print $h["accession"]}' \
      "$TABLES/tabla_S2_taxonomia_ani.tsv" | sort -u > "$REPO/metadata/accesiones_ncbi.txt"
  log "    accesiones: $(wc -l < "$REPO/metadata/accesiones_ncbi.txt")"
fi

# ------------------------------------------------- 6. Copia de codigo y tablas
log "[6/6] Copiando codigo, tablas y figuras al repositorio"
rsync -a --delete "$SCRIPTS/" "$REPO/scripts/" 2>/dev/null \
  || cp -rf "$SCRIPTS"/* "$REPO/scripts/"
cp -f "$TABLES"/*.tsv "$REPO/tables/" 2>/dev/null || true
# Protocolos de los pasos manuales (webservers): van a docs/ del repositorio
mkdir -p "$REPO/docs"
for p in "$MOD3D/PROTOCOLO_MODELADO.md" "$DOCK/PROTOCOLO_HADDOCK.md" \
         "$PREC/rodeo_entrada/COMO_EJECUTAR_RODEO.md"; do
  [[ -s "$p" ]] && cp -f "$p" "$REPO/docs/"
done
# Solo las figuras finales (vectoriales y PNG), no los ficheros intermedios
find "$RES" -name 'figura_*.svg' -o -name 'figura_*.pdf' -o -name 'figura_*.png' \
  2>/dev/null | while read -r f; do cp -f "$f" "$REPO/figures/" 2>/dev/null; done

log "Paquete de reproducibilidad en: $REPO"
log "Siguiente paso: revisar repositorio/README.md y publicar en GitHub"
log "=== Fin ==="
