#!/usr/bin/env bash
# =============================================================================
# 13_precursores_rre.sh - Recuperacion del peptido precursor y del elemento de
#                         reconocimiento (RRE) en los clusteres priorizados
#
# PROBLEMA CONOCIDO: los predictores de genes aplican una longitud minima de ORF
# que esta por encima de la de muchos precursores de lassopeptido (~40-60 aa), de
# modo que estos quedan SIN ANOTAR (Tietz et al., 2017). Si se parte unicamente
# de las CDS de Prokka, el precursor puede simplemente no existir en el GenBank.
#
# Por eso aqui:
#   1. Se extrae la secuencia de la region priorizada.
#   2. Se buscan TODOS los ORF cortos de la region (sin el filtro de longitud
#      habitual) con un script propio, y se seleccionan los que cumplen el patron
#      de un precursor de lassopeptido: Thr en posicion -2 del sitio de corte,
#      motivo YxxP de union al RRE, Asp/Glu en posicion 7-9 del nucleo.
#   3. Se confirma el RRE con RREFinder (modo precision y modo exploratorio).
#   4. Se preparan los ficheros de entrada para RODEO 2.0.
#
# NOTA SOBRE RODEO: en este trabajo RODEO 2 se ejecuta EN LOCAL (paso 13b), no en
# su servidor web. El motivo es de reproducibilidad: el webserver no deja
# constancia de la version ni de la base de datos Pfam usadas, y la memoria tiene
# que poder declararlas. Lo que este script genera en `rodeo_entrada/` es solo un
# RESPALDO por si alguna vez se quiere repetir el analisis en la interfaz web; la
# ejecucion real la hace 13b_rodeo_local.sh y sus resultados son los que entran
# en la tabla de precursores.
# =============================================================================
source "$(dirname "$0")/config.sh"
start_log "13_precursores_rre"

TOP="$PRIOR/top15_candidatos.tsv"
[[ -s "$TOP" ]] || die "Falta $TOP. Ejecuta antes 12_priorizacion_lassopeptidos.py"

mkdir -p "$PREC/regiones" "$PREC/orfs" "$RRE" "$PREC/rodeo_entrada" "$PREC/rodeo_resultados"

# --------------------------- 1. Regiones priorizadas (GenBank y FASTA)
log "[1/5] Recuperando las regiones priorizadas"
# Se leen las regiones del top (columna 4) saltando la cabecera
cut -f4 "$TOP" | tail -n +2 | sort -u > "$PREC/regiones_priorizadas.txt"
n=0
while read -r reg; do
  [[ -n "$reg" ]] || continue
  src=$(find "$AS" -name "${reg}.gbk" | head -1)
  [[ -s "$src" ]] || { log "    AVISO: no encuentro $reg.gbk"; continue; }
  cp -f "$src" "$PREC/regiones/${reg}.gbk"
  n=$((n+1))
done < "$PREC/regiones_priorizadas.txt"
log "    regiones recuperadas: $n"

# --------------------------- 2. ORF cortos y precursores candidatos
log "[2/5] Buscando ORF cortos y precursores candidatos (sin filtro de longitud)"
mm_run "$ENV_PY" python "$SCRIPTS/utils/buscar_precursores.py" \
    --regiones "$PREC/regiones" \
    --outdir   "$PREC" \
    --core-min "$CORE_MIN" --core-max "$CORE_MAX" \
    --anillo-min "$ANILLO_MIN" --anillo-max "$ANILLO_MAX" \
    --tabla "$TABLES/tabla_S5_precursores.tsv" 2>&1 | tee -a "$LOGFILE"

# --------------------------- 3. RREFinder
# El RRE es el dominio que reconoce la secuencia lider del precursor; su
# presencia es uno de los soportes mas solidos de que el cluster es un RiPP real.
# --mode precision : HMM curados, pocos falsos positivos (resultado principal)
# --mode exploratory: busqueda sensible por perfiles PSI-BLAST (control)
# COMO SE INVOCA, Y POR QUE ASI (corregido el 2026-11-26): RREFinder no es un
# paquete instalado en su entorno, es un clon. Se ejecuta `python RRE.py` DESDE
# $RRE_DIR, porque su config.ini declara las bases de datos con rutas RELATIVAS
# (data/hmm/RREFam_v4.hmm, data/database/...) y desde otro directorio no las
# encuentra. Su CLI es posicional: el primer argumento es el nombre del proyecto
# y crea <salida>/<proyecto>/. La invocacion anterior era
# `python -m RREFinder.RRE`, que no existe: fallaba con ModuleNotFoundError, el
# `|| log AVISO` lo absorbia y el paso seguia dejando results/07b_rre/ VACIO.
# El RRE no se confirmaba y nadie se enteraba.
log "[3/5] RREFinder sobre las proteinas de las regiones priorizadas"
if [[ -s "$PREC/proteinas_regiones.faa" ]]; then
  [[ -s "$RRE_DIR/RRE.py" ]] || die "No encuentro RREFinder en $RRE_DIR (ver config.sh)"
  # El modo exploratorio usa HHsuite (hhblits/hhsearch/addss) y RRE.py exige la
  # variable HHLIB, que es el prefijo donde viven data/ y scripts/ de HHsuite:
  # en una instalacion con micromamba es el propio prefijo del entorno. Sin ella
  # el modo exploratorio aborta con "HHLIB environment variable not set".
  HHLIB_RRE="$MAMBA_ROOT_PREFIX/envs/$ENV_RRE"
  [[ -d "$HHLIB_RRE/data" ]] || log "    AVISO: no encuentro $HHLIB_RRE/data (HHsuite)"
  n_rre_ok=0
  for modo in precision exploratory; do
    mkdir -p "$RRE/$modo"
    if ( cd "$RRE_DIR" && HHLIB="$HHLIB_RRE" PATH="$HHLIB_RRE/scripts:$PATH" \
         mm_run "$ENV_RRE" python RRE.py "rre_$modo" \
            -i "$PREC/proteinas_regiones.faa" \
            -t fasta \
            -o "$RRE/$modo" \
            -m "$modo" \
            -c "$THREADS" >> "$LOGFILE" 2>&1 ); then
      n_rre_ok=$((n_rre_ok+1))
      # Resumen a la vista: cuantas proteinas llevan RRE segun este modo
      res=$(find "$RRE/$modo" -name "*RRE_hits*" -o -name "*_RRE*.txt" 2>/dev/null | head -1)
      log "    OK  RREFinder ($modo) -> $RRE/$modo"
    else
      log "    AVISO: RREFinder ($modo) fallo; revisa su instalacion y bases de datos"
    fi
  done
  # El modo precision es el resultado PRINCIPAL: si falla, el paso falla. El
  # exploratorio es un control de sensibilidad y puede faltar (necesita la base
  # de datos RRE_v7_3, ~470 MB, que se descarga con
  # `python $RRE_DIR/download_RRE_databases.py`).
  if [[ $n_rre_ok -eq 0 ]]; then
    die "RREFinder no produjo nada en ninguno de los dos modos: sin confirmacion de RRE"
  fi
else
  log "    AVISO: no hay proteinas extraidas; se omite RREFinder"
fi

# --------------------------- 4. Entrada para RODEO (que se ejecuta EN LOCAL)
# RODEO 2 esta instalado en el servidor con su Pfam-A, de modo que NO hace falta
# el webserver: lo ejecuta automaticamente el paso 13b_rodeo_local.sh. Los
# ficheros que se generan aqui sirven como respaldo si alguna vez se quiere
# repetir el analisis en la interfaz web.
log "[4/5] Generando la entrada de respaldo para RODEO (la ejecucion es local, paso 13b)"
# RODEO acepta accesiones de NCBI o coordenadas. Se genera la lista de accesiones
# de los contigs de las regiones priorizadas, que es lo que pide el formulario.
{
  printf '# Pegar estas accesiones/coordenadas en https://rodeo.scs.illinois.edu\n'
  printf '# Modulo: RiPP -> lasso peptide\n'
  awk -F'\t' 'NR>1 {print $4"\t"$2"\t"$3}' "$TOP"
} > "$PREC/rodeo_entrada/accesiones_para_rodeo.txt"
cp -f "$PREC/precursores_candidatos.faa" "$PREC/rodeo_entrada/" 2>/dev/null || true

cat > "$PREC/rodeo_entrada/COMO_EJECUTAR_RODEO.md" <<'EOF'
# RODEO 2.0 - RESPALDO en el webserver (NO es el camino usado en el TFM)

En el trabajo RODEO se ejecuta en local con `scripts/13b_rodeo_local.sh`, que es
lo que da la trazabilidad de version y de base de datos. Estas instrucciones solo
sirven para reproducir el analisis en la interfaz web si hiciera falta.

1. Abrir https://rodeo.scs.illinois.edu
2. Modulo: **RiPP** -> clase **Lasso peptide**
3. Entrada: pegar el contenido de `accesiones_para_rodeo.txt` (una por linea) o,
   si se prefiere trabajar por secuencia, subir `precursores_candidatos.faa`.
4. Dejar los parametros por defecto (ventana de 8 genes, scoring de lassopeptido).
5. Descargar el ZIP de resultados y descomprimirlo en:
   `results/07_precursores/rodeo_resultados/`
6. Ejecutar despues:
   `micromamba run -n lassoml python scripts/utils/integrar_rodeo.py \
        --rodeo results/07_precursores/rodeo_resultados \
        --precursores results/tables/tabla_S5_precursores.tsv \
        --out results/tables/tabla_S5_precursores_con_rodeo.tsv`

Lo que aporta RODEO y que conviene citar en Resultados:
  - confirmacion del marco de lectura del precursor (ORF que Prokka no anota)
  - puntuacion del clasificador entrenado sobre precursores curados
  - prediccion del sitio de corte y del peptido nucleo
EOF

# --------------------------- 5. Resumen
log "[5/5] Resumen"
log "Precursores candidatos: $PREC/precursores_candidatos.faa"
log "Tabla S5: $TABLES/tabla_S5_precursores.tsv"
log "RREFinder: $RRE/precision , $RRE/exploratory"
log "RODEO: se ejecuta en local en el paso siguiente (scripts/13b_rodeo_local.sh)"
log "=== Fin ==="
