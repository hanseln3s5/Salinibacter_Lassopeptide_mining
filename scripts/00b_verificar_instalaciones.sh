#!/usr/bin/env bash
# =============================================================================
# 00b_verificar_instalaciones.sh
#   Inventario de herramientas Y BASES DE DATOS ya instaladas en el servidor.
#
# OBJETIVO: no descargar dos veces nada. Las bases de datos de este flujo pesan
# decenas de gigabytes (antiSMASH ~9,4 GB, Pfam-A ~1,5 GB, CheckM2 ~3 GB,
# GTDB ~110 GB), y varias estan ya presentes en el sistema de ejecuciones
# anteriores del usuario. Este script las localiza, comprueba que esten
# utilizables (ficheros .h3* de hmmpress, tamanos, ficheros indice) y escribe la
# ruta de cada una, de modo que el resto del flujo las reutiliza en lugar de
# volver a bajarlas.
#
# NO DESCARGA NADA: solo informa. Si falta algo, imprime el comando exacto.
#
# Salida: results/tables/inventario_instalaciones.tsv
# =============================================================================
source "$(dirname "$0")/config.sh"
start_log "00b_verificar_instalaciones"

OUT="$TABLES/inventario_instalaciones.tsv"
printf 'componente\ttipo\truta\ttamano\testado\tcomando_si_falta\n' > "$OUT"

# anota <componente> <tipo> <ruta> <estado> [comando]
anota () {
  local comp="$1" tipo="$2" ruta="$3" estado="$4" cmd="${5:-}"
  local tam="-"
  [[ -e "$ruta" ]] && tam=$(du -sh "$ruta" 2>/dev/null | cut -f1)
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$comp" "$tipo" "$ruta" "$tam" "$estado" "$cmd" >> "$OUT"
  printf '  %-26s %-10s %-8s %s\n' "$comp" "$estado" "$tam" "$ruta" | tee -a "$LOGFILE"
}

log "Comprobando bases de datos y codigo de terceros (sin descargar nada)"

# ------------------------------------------------------- antiSMASH (la mas grande)
# Las bases de datos de antiSMASH incluyen clusterblast, MIBiG, Pfam, TIGRFAM y
# resfams; sin ellas los modulos comparativos no funcionan.
AS_DB=$(ls -d "$MAMBA_ROOT_PREFIX/envs/$ENV_AS"/lib/python3.*/site-packages/antismash/databases 2>/dev/null | head -1)
if [[ -d "$AS_DB" && -n "$(ls -A "$AS_DB" 2>/dev/null)" ]]; then
  anota "antiSMASH databases" "base_datos" "$AS_DB" "INSTALADA"
  export ANTISMASH_DB="$AS_DB"
else
  anota "antiSMASH databases" "base_datos" "${AS_DB:-no encontrada}" "FALTA" \
        "micromamba run -n $ENV_AS download-antismash-databases"
fi

# ------------------------------------------------------------------- Pfam-A
# Pfam-A pressed ya existe (se instalo para RODEO). Se reutiliza tambien para
# BiG-SCAPE, que de lo contrario descargaria otro 1,5 GB identico.
# La lista de sitios donde mirar vive en config.sh (PFAM_CANDIDATOS), para que
# adaptarlo a otra maquina no obligue a editar este script. Sin comillas: asi se
# separa en palabras y se expanden los comodines.
for cand in $PFAM_CANDIDATOS; do
  if [[ -s "$cand" && -s "${cand}.h3m" ]]; then     # .h3m = indice de hmmpress
    anota "Pfam-A (hmmpress)" "base_datos" "$cand" "INSTALADA"
    PFAM_OK="$cand"; break
  fi
done
[[ -n "${PFAM_OK:-}" ]] || anota "Pfam-A (hmmpress)" "base_datos" "no encontrada" "FALTA" \
      "descargar Pfam-A.hmm.gz de InterPro y 'hmmpress Pfam-A.hmm'"

# ------------------------------------------------------------------ CheckM2
# La base puede estar ya descargada para otro proyecto del usuario (das1):
# config.sh resuelve CHECKM2DB recorriendo las rutas conocidas, de modo que aqui
# solo hay que informar de cual se esta usando.
if [[ -s "$CHECKM2DB" ]]; then
  estado_db="INSTALADA"
  [[ "$CHECKM2DB" == /mnt/das1/* ]] && estado_db="INSTALADA_REUTILIZADA_das1"
  anota "CheckM2 (uniref100.KO)" "base_datos" "$CHECKM2DB" "$estado_db"
else
  anota "CheckM2 (uniref100.KO)" "base_datos" "${CHECKM2DB}" "FALTA" \
        "micromamba run -n $ENV_CHECKM2 checkm2 database --download --path $REF/checkm2_db"
fi

# ------------------------------------------------------------------- GTDB-Tk
if [[ -n "${GTDBTK_DATA_PATH:-}" && -d "${GTDBTK_DATA_PATH:-/no}" ]]; then
  anota "GTDB-Tk (release)" "base_datos" "$GTDBTK_DATA_PATH" "INSTALADA"
else
  # Decision tomada en el proyecto: la delimitacion de especie se hace por ANI
  # (skani/fastANI), que no necesita base de datos. No se descarga GTDB (110 GB).
  anota "GTDB-Tk (release)" "base_datos" "no instalada" "OMITIDA_POR_DISENO" \
        "no necesaria: la especie se delimita por ANI (ver 03_taxonomia_derreplicacion.sh)"
fi

# ----------------------------------------------------------- codigo de terceros
if [[ -s "$RODEO_DIR/rodeo_main.py" ]]; then
  anota "RODEO 2 (codigo)" "programa" "$RODEO_DIR" "INSTALADO"
else
  anota "RODEO 2 (codigo)" "programa" "$RODEO_DIR" "FALTA" \
        "git clone https://github.com/thedamlab/rodeo2 $RODEO_DIR"
fi

if [[ -s "$LASSOPRED_DIR/predict.py" ]]; then
  anota "LassoPred (codigo)" "programa" "$LASSOPRED_DIR" "INSTALADO"
else
  anota "LassoPred (codigo)" "programa" "$LASSOPRED_DIR" "FALTA" \
        "git clone https://github.com/ChemBioHTP/LassoPred $LASSOPRED_DIR"
fi

# Parametros propios de LassoPred (ficheros .pkl de los clasificadores)
if compgen -G "$LASSOPRED_DIR/construc_package/*.pkl" > /dev/null; then
  anota "LassoPred (modelos .pkl)" "modelo" "$LASSOPRED_DIR/construc_package" "INSTALADOS"
else
  anota "LassoPred (modelos .pkl)" "modelo" "$LASSOPRED_DIR/construc_package" "FALTA" \
        "vienen con el clon del repositorio; volver a clonar"
fi

# ---------------------------------------------------- dependencias de ejecucion
log "Comprobando ejecutables en cada entorno"
comprueba_bin () {   # comprueba_bin <entorno> <ejecutable> [comando_si_falta]
  if mm_run "$1" bash -lc "command -v $2" >/dev/null 2>&1; then
    anota "$2 ($1)" "ejecutable" "entorno:$1" "OK"
  else
    anota "$2 ($1)" "ejecutable" "entorno:$1" "FALTA" "${3:-}"
  fi
}
comprueba_bin "$ENV_RODEO"     hmmscan
comprueba_bin "$ENV_RODEO"     meme
comprueba_bin "$ENV_LASSOPRED" pymol
comprueba_bin "$ENV_AMBER"     tleap   "micromamba create -n $ENV_AMBER -c conda-forge ambertools"
comprueba_bin "$ENV_AMBER"     cpptraj "micromamba create -n $ENV_AMBER -c conda-forge ambertools"
comprueba_bin "$ENV_AMBER"     sander  "micromamba create -n $ENV_AMBER -c conda-forge ambertools"
comprueba_bin "$ENV_LASSOPRED" mpirun  "micromamba install -n $ENV_LASSOPRED -c conda-forge openmpi"
comprueba_bin "$ENV_CALIDAD"   skani
comprueba_bin "$ENV_PHYLO"     GToTree

# --------------------------------------------------------------------- resumen
n_falta=$(awk -F'\t' '$5=="FALTA"' "$OUT" | wc -l)
log ""
log "Inventario: $OUT"
if [[ $n_falta -eq 0 ]]; then
  log "Todo lo necesario esta ya instalado: no hay que descargar nada."
else
  log "Faltan $n_falta componentes. Comandos sugeridos:"
  awk -F'\t' '$5=="FALTA" && $6!="" {print "   - "$1": "$6}' "$OUT" | tee -a "$LOGFILE"
fi
log "=== Fin ==="
