#!/usr/bin/env bash
# =============================================================================
# run_all.sh - Orquestador del flujo completo
#
# Se ejecuta DENTRO de una sesion de screen, de modo que el analisis no depende
# de la terminal, de la conexion SSH ni de ninguna sesion de chat: se puede
# cerrar todo y el proceso sigue.
#
#   bash scripts/run_all.sh            -> lanza (o reengancha) la sesion de screen
#   bash scripts/run_all.sh --aqui     -> ejecuta en primer plano (sin screen)
#   bash scripts/run_all.sh --desde 08 -> reanuda a partir de un paso
#   bash scripts/run_all.sh --hasta 11 -> se detiene despues de un paso
#   bash scripts/run_all.sh --estado   -> muestra en que punto esta
#
# Pasos AUTOMATICOS: 00-17 y 19-21b. Es decir TODO el flujo salvo el paso 18,
# que analiza los resultados del docking y por tanto solo puede correr cuando
# esos resultados existen. (La redaccion anterior, "00-13 (+15, 16 y 18 cuando
# ya hay ficheros descargados)", era de cuando el modelado 3D se hacia a mano en
# servidores web; ya no es el caso.)
# UNICO paso MANUAL (webserver): HADDOCK 2.4
#     -> ver results/11_docking/PROTOCOLO_HADDOCK.md
# RODEO 2 y LassoPred se ejecutan EN LOCAL (pasos 13r y 14b).
# El modelado 3D ya NO es manual: se hace en local con LassoPred (paso 14b),
# que es un predictor especifico de lassopeptidos y construye el nudo de lazo
# por restriccion, no por esperanza de que el predictor lo acierte.
# El flujo se detiene con un aviso claro cuando toca un paso manual y continua
# solo cuando detecta los resultados depositados.
# =============================================================================
source "$(dirname "$0")/config.sh"

SESION="tfm_sruber"
ESTADO="$LOGS/estado_pipeline.txt"
DESDE="00"; HASTA="99"; EN_SCREEN=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --aqui)    EN_SCREEN=1; shift ;;
    --desde)   DESDE="$2"; shift 2 ;;
    --hasta)   HASTA="$2"; shift 2 ;;
    --solo)    DESDE="$2"; HASTA="$2"; shift 2 ;;
    --estado)  cat "$ESTADO" 2>/dev/null || echo "sin ejecuciones registradas"; exit 0 ;;
    *) die "Argumento no reconocido: $1" ;;
  esac
done

# Los limites del rango tienen que contener algun digito: sin esto, un valor mal
# escrito ("--hasta bX") dejaba la parte numerica vacia y el flujo se lanzaba
# entero. Es preferible abortar aqui que arrasar resultados.
for _lim in DESDE HASTA; do
  _val="${!_lim}"
  if [[ -z "${_val//[^0-9]/}" ]]; then
    die "--${_lim,,} '$_val' no contiene ningun numero de paso valido"
  fi
done
if (( 10#${DESDE//[^0-9]/} > 10#${HASTA//[^0-9]/} )); then
  die "el rango esta invertido: --desde $DESDE es posterior a --hasta $HASTA"
fi

# ---------------------------------------------------------------- screen
# Si no se pide --aqui, el script se relanza dentro de screen y devuelve el
# control inmediatamente. -dmS crea la sesion desatendida; -L la graba a fichero.
if [[ $EN_SCREEN -eq 0 ]]; then
  if screen -list 2>/dev/null | grep -q "\.${SESION}[[:space:]]"; then
    echo "La sesion '$SESION' ya esta en marcha."
    echo "  Ver en vivo : screen -r $SESION     (salir sin matarla: Ctrl-A, D)"
    echo "  Ver el log  : tail -f $LOGS/pipeline_screen.log"
    exit 0
  fi
  mkdir -p "$LOGS"
  screen -dmS "$SESION" -L -Logfile "$LOGS/pipeline_screen.log" \
      bash "$0" --aqui --desde "$DESDE" --hasta "$HASTA"
  sleep 1
  echo "Flujo lanzado en la sesion de screen '$SESION' (independiente de esta terminal)."
  echo "  Reenganchar : screen -r $SESION        (salir sin matarla: Ctrl-A, D)"
  echo "  Seguir el log: tail -f $LOGS/pipeline_screen.log"
  echo "  Estado      : bash scripts/run_all.sh --estado"
  echo "  Detener     : screen -S $SESION -X quit"
  exit 0
fi

# ---------------------------------------------------------------- ejecucion
start_log "run_all"
registrar () { printf '[%s] %s\n' "$(date '+%F %T')" "$1" >> "$ESTADO"; }

# ejecutar <numero> <descripcion> <comando...>
ejecutar () {
  local num="$1" desc="$2"; shift 2
  # Comparacion numerica con base 10 para que "08" no se interprete en octal.
  # Los pasos con sufijo de letra (13b, 14b) se comparan por su parte numerica,
  # y hay que normalizar IGUAL los limites del rango: si a --desde o --hasta se
  # les pasa un paso con letra ("--hasta 13b"), "10#13b" no es aritmetica valida,
  # el (( )) devuelve error, la condicion sale FALSA y el paso se ejecutaba en
  # lugar de omitirse. El efecto era que un rango con letra lanzaba el flujo
  # COMPLETO desde el paso 00, incluida la descarga de genomas. Fallaba en
  # abierto, que es la peor forma de fallar: ahora los tres valores se
  # normalizan del mismo modo y el rango se respeta.
  local n_num="${num//[^0-9]/}"
  local d_num="${DESDE//[^0-9]/}"
  local h_num="${HASTA//[^0-9]/}"
  if (( 10#$n_num < 10#$d_num || 10#$n_num > 10#$h_num )); then
    log "— paso $num ($desc): fuera del rango solicitado, se omite"
    return 0
  fi
  log ""
  log "############ PASO $num: $desc"
  registrar "INICIO paso $num - $desc"
  if "$@"; then
    log "############ PASO $num COMPLETADO"
    registrar "FIN    paso $num - OK"
  else
    log "############ PASO $num FALLO (codigo $?)"
    registrar "FIN    paso $num - FALLO"
    return 1
  fi
}

# aviso_manual <descripcion> <fichero que debe existir para continuar>
aviso_manual () {
  local desc="$1" fichero="$2" guia="$3"
  if [[ -e "$fichero" ]]; then
    log "paso manual ya resuelto ($desc): se detectan resultados en $fichero"
    return 0
  fi
  log ""
  log "**************************************************************"
  log "*  PASO MANUAL PENDIENTE: $desc"
  log "*  Instrucciones: $guia"
  log "*  Cuando deposites los resultados, reanuda con:"
  log "*     bash scripts/run_all.sh --desde <paso siguiente>"
  log "**************************************************************"
  registrar "PAUSA  paso manual - $desc"
  return 1
}

log "Inicio del flujo | desde=$DESDE hasta=$HASTA"

ejecutar 00 "Verificacion del entorno"            bash "$SCRIPTS/00_check_entorno.sh"
# Inventario de bases de datos ya instaladas: evita descargar dos veces lo que
# ya esta en el sistema (antiSMASH 9,4 GB, Pfam-A, CheckM2, RODEO, LassoPred).
ejecutar 00b "Inventario de instalaciones"        bash "$SCRIPTS/00b_verificar_instalaciones.sh"
ejecutar 01 "Descarga de genomas (NCBI)"          bash "$SCRIPTS/01_descarga_genomas.sh"
ejecutar 02 "Control de calidad"                  bash "$SCRIPTS/02_qc_genomas.sh"
ejecutar 03 "Taxonomia y desreplicacion (ANI)"    bash "$SCRIPTS/03_taxonomia_derreplicacion.sh"
ejecutar 04 "Anotacion (Prokka)"                  bash "$SCRIPTS/04_anotacion_prokka.sh"

# Nombres de cepa (M8, M31, P13, SP3012, CM07...) para todas las tablas. El
# fichero de metadatos de ncbi-genome-download solo recoge las descargas nuevas,
# de modo que en una reejecucion queda vacio; por eso la cepa se resuelve a
# partir de los listados de dry-run y, cuando el NCBI la declara como "na", de
# la cabecera del propio FASTA. Todo es informacion ya descargada: no se
# consulta la red. Debe ir antes del paso 11, que toma de aqui la cepa para el
# catalogo de clusteres biosinteticos.
ejecutar 04b "Nombres de cepa en las tablas" \
    mm_run "$ENV_PY" python "$SCRIPTS/utils/anotar_cepas.py" --proyecto "$PROJ"
ejecutar 05 "Pangenoma (anvi'o)"                  bash "$SCRIPTS/05_pangenoma_anvio.sh"

# El paso 06 es un script de Python puro (solo lee la tabla de clusteres de
# genes que exporto anvi-summarize). Se lanza en $ENV_PY y no en el entorno de
# anvi'o porque la instalacion de matplotlib de anvio-9 esta rota
# (mplDeprecation ya no existe en matplotlib >= 3.9) y la figura no se generaba.
ejecutar 06 "Apertura del pangenoma (rarefaccion + Heaps)" \
    mm_run "$ENV_PY" python "$SCRIPTS/06_apertura_pangenoma.py" \
        --resumen "$(ls "$PAN"/resumen/*gene_clusters_summary* 2>/dev/null | head -1)" \
        --outdir "$PAN/apertura" --permutaciones 100 --semilla "$SEMILLA"

ejecutar 07 "Filogenia de genes nucleo"           bash "$SCRIPTS/07_filogenia_core.sh"
ejecutar 08 "Mineria de BGC (antiSMASH)"          bash "$SCRIPTS/08_antismash.sh"
ejecutar 09 "Deteccion ortogonal (DeepBGC)"       bash "$SCRIPTS/09_deepbgc.sh"
ejecutar 10 "Familias de clusteres (BiG-SCAPE/SLiCE)" bash "$SCRIPTS/10_bigscape_bigslice.sh"

ejecutar 11 "Catalogo unificado de BGC" \
    mm_run "$ENV_PY" python "$SCRIPTS/11_tabla_bgcs.py" \
        --antismash "$AS" --bigscape "$BIGS/salida" \
        --deepbgc "$DBGC/deepbgc_todos.tsv" \
        --metadata "$TABLES/tabla_S2_taxonomia_ani.tsv" \
        --out "$PRIOR/catalogo_bgcs.tsv" \
        --resumen "$TABLES/tabla_S4_resumen_bgcs.tsv"

ejecutar 12 "Priorizacion de candidatos" \
    mm_run "$ENV_ANVIO" python "$SCRIPTS/12_priorizacion_lassopeptidos.py" \
        --catalogo "$PRIOR/catalogo_bgcs.tsv" --outdir "$PRIOR" \
        --top 15 --semilla "$SEMILLA"

ejecutar 13 "Precursores y RRE"                   bash "$SCRIPTS/13_precursores_rre.sh"
ejecutar 13r "RODEO 2 en local"                   bash "$SCRIPTS/13b_rodeo_local.sh"

# ---- repriorizacion incorporando la longitud del nucleo (criterio 8)
ejecutar 13b "Repriorizacion con los precursores" \
    mm_run "$ENV_ANVIO" python "$SCRIPTS/12_priorizacion_lassopeptidos.py" \
        --catalogo "$PRIOR/catalogo_bgcs.tsv" \
        --precursores "$TABLES/tabla_S5_precursores_con_rodeo.tsv" \
        --outdir "$PRIOR" --top 15 --semilla "$SEMILLA" || true

ejecutar 14 "Preparacion del modelado 3D" \
    mm_run "$ENV_PY" python "$SCRIPTS/14_preparar_modelado.py" \
        --precursores "$TABLES/tabla_S5_precursores.tsv" \
        --top "$PRIOR/top15_candidatos.tsv" --outdir "$MOD3D" \
        --n "$N_CANDIDATOS" \
        ${UNO_POR_GCF:+--uno-por-gcf}

# ---- modelado 3D local con LassoPred (predictor especifico de lassopeptidos)
ejecutar 14b "Modelado 3D con LassoPred" bash "$SCRIPTS/14b_lassopred.sh"

# El control positivo de la validacion topologica es la microcina J25, que se
# extrae de $PDB_DIANA. Se prepara aqui para que el paso 15 pueda validarse a si
# mismo; si falla, el paso 15 solo pierde el control y avisa, no se detiene.
bash "$SCRIPTS/utils/preparar_control_mccj25.sh" >> "$LOGS/pipeline_screen.log" 2>&1 \
  || log "AVISO: no se pudo preparar el control de la microcina J25"

# --referencia es el PEPTIDO aislado, no el complejo entero: TM-align debe
# comparar lazopeptido contra lazopeptido, no contra la ARN polimerasa.
# El paso 15 se ejecutaba en ENV_ANVIO, donde matplotlib esta roto
# (ImportError: mplDeprecation), de modo que la figura de validacion topologica
# NUNCA se llego a generar: el script la envuelve en un try y solo avisaba.
# No necesita nada de anvi'o -- solo la biblioteca estandar y, para la figura,
# matplotlib --, asi que corre en ENV_PY como el resto de los analisis propios.
ejecutar 15 "Validacion de la topologia de lazo" \
    mm_run "$ENV_PY" python "$SCRIPTS/15_validar_topologia.py" \
        --modelos "$MOD3D/modelos_pdb" \
        --candidatos "$MOD3D/candidatos_para_modelar.tsv" \
        --outdir "$TOPO" --referencia "$CONTROL_TOPO_PDB" \
        --control "$CONTROL_TOPO_PDB" \
        --control-cierre "$CONTROL_TOPO_CIERRE" \
        --control-tapones "$CONTROL_TOPO_TAPONES"

ejecutar 16 "Propiedades fisicoquimicas y de superficie" \
    mm_run "$ENV_PY" python "$SCRIPTS/16_propiedades_fisicoquimicas.py" \
        --modelo "$TOPO/modelo_aceptado.txt" \
        --secuencia "$MOD3D/candidatos_para_modelar.tsv" --outdir "$FISQ"

ejecutar 17 "Preparacion del docking"            bash "$SCRIPTS/17_preparar_docking.sh"

# ---- UNICO PASO MANUAL QUE QUEDA: HADDOCK en su servidor
if aviso_manual "docking molecular (HADDOCK 2.4)" \
     "$(ls -d "$DOCK"/resultados/*/ 2>/dev/null | head -1)" \
     "$DOCK/PROTOCOLO_HADDOCK.md"; then
  ejecutar 18 "Analisis del docking" \
      mm_run "$ENV_ANVIO" python "$SCRIPTS/18_analizar_docking.py" \
          --resultados "$DOCK/resultados" --referencia "$REF/${PDB_DIANA}.pdb" \
          --outdir "$DOCK/analisis"
fi

ejecutar 20 "Figuras automaticas" \
    mm_run "$ENV_FIGURAS" python "$SCRIPTS/20_figuras.py" \
        --proyecto "$PROJ" --outdir "$FIGS" || true

# Informe de seguimiento (PEC3): se completa con las cifras reales del analisis.
# El documento original del autor no se toca: se genera una copia y una hoja de
# comprobacion con la procedencia de cada cifra.
ejecutar 21 "Informe de seguimiento con cifras reales" \
    mm_run "$ENV_PY" python "$SCRIPTS/21_informe_seguimiento.py" \
        --docx "$PROJ/HBLC_PEC3_Informe_Seguimiento.docx" \
        --proyecto "$PROJ" \
        --salida "$OTHER/docx/HBLC_PEC3_Informe_Seguimiento_completado.docx" || true

# Capitulo de Materiales y metodos de la memoria, con las cifras ya cerradas
ejecutar 21b "Metodologia de la memoria con cifras reales" \
    mm_run "$ENV_PY" python "$SCRIPTS/utils/insertar_metodologia.py" \
        --entrada "$PROJ/HBLC_TFM.docx" \
        --salida "$OTHER/docx/HBLC_TFM_con_metodologia.docx" \
        --proyecto "$PROJ" --cifras || true

# ---- 21c: memoria completa (metodologia + limpieza + resultados)
# El .docx original heredaba los capitulos de Resultados y Discusion de otro
# trabajo (docking de CCK8 con CCKBR). La cadena es: original -> se sustituye
# Materiales y metodos (21b) -> se retira el contenido ajeno -> se inserta el
# capitulo de Resultados con las cifras y figuras del flujo. Cada paso escribe un
# fichero nuevo y NUNCA toca HBLC_TFM.docx.
#
# La limpieza trasplanta las propiedades de seccion antes de borrar y verifica
# que ningun parrafo superviviente cambie de margenes; si cambia, aborta.
ejecutar 21c "Memoria: limpieza de capitulos ajenos e insercion de Resultados" \
    bash -c '
      set -e
      mm_run "$ENV_PY" python "$SCRIPTS/utils/limpiar_capitulos_ajenos.py" \
          --entrada "$OTHER/docx/HBLC_TFM_con_metodologia.docx" \
          --salida  "$OTHER/docx/HBLC_TFM_limpio.docx"
      mm_run "$ENV_PY" python "$SCRIPTS/utils/insertar_resultados.py" \
          --entrada "$OTHER/docx/HBLC_TFM_limpio.docx" \
          --salida  "$OTHER/docx/HBLC_TFM_con_resultados.docx"
    ' || true

ejecutar 19 "Paquete de reproducibilidad"         bash "$SCRIPTS/19_reproducibilidad.sh"

log ""
log "=== FLUJO TERMINADO ==="
log "Estado por pasos: $ESTADO"
log "Tablas finales:   $TABLES"
log "Figuras finales:  $FIGS y results/*/figura_*"
