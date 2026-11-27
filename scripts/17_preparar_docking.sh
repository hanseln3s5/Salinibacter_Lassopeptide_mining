#!/usr/bin/env bash
# =============================================================================
# 17_preparar_docking.sh - Preparacion del acoplamiento molecular del
#   lassopeptido frente a la ARN polimerasa bacteriana (HADDOCK 2.4, webserver)
#
# HADDOCK se ejecuta en su servidor (https://rest.bioscience.iastate.edu/haddock2.4
# o https://wenmr.science.uu.nl/haddock2.4). Este script NO lo lanza: prepara
# los ficheros, define los residuos activos y escribe el protocolo. El envio lo
# hace el autor manualmente.
#
# DISENO EXPERIMENTAL (lo que convierte el docking en evidencia y no en una
# ilustracion):
#   1. CONTROL POSITIVO: se re-acopla la microcina J25 sobre la misma ARN
#      polimerasa partiendo de estructuras separadas, y se comprueba que el
#      protocolo recupera la pose cristalografica (PDB 6N60, Braffman et al.
#      2019) con RMSD bajo. Sin este control, una puntuacion HADDOCK no dice
#      nada; con el, se puede afirmar que el protocolo es capaz de reproducir un
#      complejo conocido.
#   2. DIANA: canal secundario de la ARN polimerasa (por donde entran los NTP),
#      que es el sitio de union descrito para la microcina J25 y distinto del de
#      la rifampicina.
#   3. CONTROL NEGATIVO: version lineal (no enhebrada) del mismo peptido. Si el
#      lassopeptido y su version lineal puntuan igual, el resultado no se debe a
#      la topologia y hay que decirlo.
#
# EL PROTOCOLO NO SE ESCRIBE A MANO: lo genera
# scripts/utils/escribir_protocolo_haddock.py a partir de las tablas de este
# mismo paso, de modo que enumera las ejecuciones que existen de verdad (1
# control positivo + un envio por modelo aceptado + un control negativo por
# candidato) y no se desfasa cuando se reejecuta el modelado.
#
# Orden de los seis bloques:
#   [1-2] diana 6N60: descarga y separacion receptor / ligando de referencia
#   [3]   residuos activos de cada modelo aceptado (anillo y bucle expuestos)
#   [4]   ligandos listos para el webserver (cadena B, sin H, con .tbl)
#   [5]   residuos activos del receptor, derivados de la interfaz real del
#         cristal (no elegidos a mano)
#   [6a]  controles negativos (el peptido con la macrolactama hidrolizada)
#   [6b]  protocolo de ejecucion manual, generado
#
# Salidas: results/11_docking/{receptor,ligandos,control_positivo,
#          control_negativo}/ + PROTOCOLO_HADDOCK.md
# =============================================================================
source "$(dirname "$0")/config.sh"
start_log "17_preparar_docking"

mkdir -p "$DOCK/receptor" "$DOCK/ligandos" "$DOCK/control_positivo" "$DOCK/resultados"

# ------------------------------------------------- 1. Estructura de la diana
# Se descarga el complejo MccJ25-ARN polimerasa, que sirve simultaneamente de
# receptor y de referencia del control positivo.
PDB_FILE="$REF/${PDB_DIANA}.pdb"
if [[ -s "$PDB_FILE" ]]; then
  log "[1/5] $PDB_DIANA ya descargado: $PDB_FILE"
else
  log "[1/5] Descargando $PDB_DIANA del RCSB PDB"
  # -f : falla con codigo de error si el servidor responde 404
  # -s -S : silencioso pero mostrando errores
  # -o : fichero de salida
  curl -fsS -o "$PDB_FILE" "https://files.rcsb.org/download/${PDB_DIANA}.pdb" \
    || { log "AVISO: no se pudo descargar $PDB_DIANA (¿sin red?). Descargalo a mano en $REF/"; }
fi

# ------------------------------- 2. Separar receptor y ligando de referencia
if [[ -s "$PDB_FILE" ]]; then
  log "[2/5] Separando cadenas: receptor (ARN polimerasa) y ligando de referencia (MccJ25)"
  mm_run "$ENV_PY" python "$SCRIPTS/utils/preparar_receptor.py" \
      --pdb "$PDB_FILE" \
      --outdir "$DOCK" \
      --tabla "$DOCK/cadenas_$PDB_DIANA.tsv" 2>&1 | tee -a "$LOGFILE"
else
  log "[2/5] Omitido: falta el PDB de la diana"
fi

# ------------------------------------- 3. Ligandos: TODOS los modelos validos
# Antes se copiaba un unico modelo, el que el paso 15 marca como aceptado, y el
# "control negativo lineal" era una copia byte a byte de ese mismo fichero: las
# dos ejecuciones habrian acoplado la misma molecula.
#
# Ahora se acoplan todos los modelos que superan la validacion topologica. El
# motivo es que no hay ninguna medida de confianza con la que elegir uno: el
# pLDDT vale 0,00 en todos los atomos (LassoPred no lo calcula y la minimizacion
# de Amber no lo rellena), de modo que el "modelo de mayor pLDDT" acababa siendo
# el primero por orden alfabetico. La salida honesta es acoplarlos todos y
# comparar; la dispersion entre modelos de un mismo candidato es la medida de la
# incertidumbre del modelado.
log "[3/6] Residuos activos de cada modelo aceptado (anillo y bucle expuestos)"
mm_run "$ENV_PY" python "$SCRIPTS/utils/residuos_activos_ligandos.py" \
    2>&1 | tee -a "$LOGFILE"

log "[4/6] Preparando los ligandos para el webserver (cadena B, sin H, con .tbl)"
mm_run "$ENV_PY" python "$SCRIPTS/utils/preparar_ligandos_haddock.py" \
    2>&1 | tee -a "$LOGFILE"

# ------------------------------------- 4. Residuos activos para HADDOCK
# HADDOCK necesita "restricciones ambiguas de interaccion" (AIR): listas de
# residuos activos (en la interfaz) y pasivos (vecinos). Se derivan de la
# estructura experimental: los residuos de la ARN polimerasa a <5 A de la
# microcina J25 en 6N60 son, por definicion, la interfaz real.
log "[5/6] Derivando los residuos de la interfaz a partir de la estructura experimental"
if [[ -s "$PDB_FILE" ]]; then
  mm_run "$ENV_PY" python "$SCRIPTS/utils/residuos_interfaz.py" \
      --pdb "$PDB_FILE" \
      --cadena-ligando auto \
      --corte 5.0 \
      --out "$DOCK/residuos_activos.tsv" 2>&1 | tee -a "$LOGFILE"
fi

# ------------------------- 5b. Receptor en el formato que exige el webserver
# Hasta ahora este paso se hacia A MANO, de modo que el receptor que se subia a
# HADDOCK no lo generaba el flujo y no quedaba registrado con que umbral se
# habian elegido las cadenas. Se integra aqui para cerrar esa laguna de
# trazabilidad: recorta el complejo a las subunidades de la interfaz, elimina el
# solapamiento de numeracion que HADDOCK rechaza, las funde en una sola cadena
# (asi el enzima es UN cuerpo rigido), descarta los iones lejanos y reescribe la
# tabla de residuos activos en la numeracion nueva. Es determinista: al
# repetirlo reproduce el mismo fichero atomo por atomo.
#
# Depende de residuos_activos.tsv, que escribe el paso 5, de modo que va despues.
log "[5b/6] Receptor para el webserver (recorte, renumeracion y fusion de cadenas)"
if [[ -s "$DOCK/residuos_activos.tsv" ]]; then
  mm_run "$ENV_PY" python "$SCRIPTS/utils/preparar_receptor_haddock.py" \
      --umbral 5.0 \
      --umbral-iones 10.0 \
      --activos "$DOCK/residuos_activos.tsv" \
      --outdir "$DOCK/receptor" 2>&1 | tee -a "$LOGFILE"
else
  log "    omitido: falta $DOCK/residuos_activos.tsv"
fi

# ------------------------------- 6a. Controles negativos (peptido sin cerrar)
# El control negativo es el MISMO peptido con la macrolactama hidrolizada: se
# parte de las coordenadas del modelo aceptado, se renombra el residuo de cierre
# a su equivalente estandar (tleap reconstruye asi el oxigeno que el nitrogeno
# sustituye al ciclar) y se omite la declaracion del enlace isopeptidico, con la
# misma cadena de minimizaciones que los candidatos. Lo unico que cambia entre
# un candidato y su control es el enlace covalente.
#
# Son tres minimizaciones en disolvente explicito por candidato, del orden de
# diez minutos cada candidato, y cada etapa es reanudable. Si se quiere preparar
# el resto del docking sin esperar:  SALTAR_CONTROL_LINEAL=1 bash 17_...
log "[6/6] Controles negativos lineales"
if [[ "${SALTAR_CONTROL_LINEAL:-0}" == "1" ]]; then
  log "    omitido por SALTAR_CONTROL_LINEAL=1 (el protocolo lo marcara como pendiente)"
else
  bash "$SCRIPTS/utils/generar_controles_lineales.sh" 2>&1 | tee -a "$LOGFILE" \
    || log "    AVISO: algun control negativo fallo; el protocolo lo reflejara"

  # El control negativo solo vale si se sabe QUE pierde respecto al candidato.
  # Abrir el enlace isopeptidico no garantiza que la cola se desenhebre: la
  # minimizacion es local y puede dejar el peptido pseudo-enhebrado. Por eso se
  # pasan por el mismo validador del paso 15 y se deja constancia de
  # 'cola_enhebrada' y 'cruces_interiores'. Si siguen enhebrados, el control
  # mide la perdida del ENLACE COVALENTE y no la perdida de la topologia, y hay
  # que declararlo asi al interpretar el docking.
  log "    validando la topologia de los controles negativos"
  if compgen -G "$DOCK/control_negativo/*_lineal.pdb" > /dev/null; then
    tmp_cn="$DOCK/control_negativo/_pdb_para_validar"
    mkdir -p "$tmp_cn"; rm -f "$tmp_cn"/*.pdb
    cp "$DOCK"/control_negativo/*_lineal.pdb "$tmp_cn"/
    mm_run "$ENV_PY" python "$SCRIPTS/15_validar_topologia.py" \
        --modelos "$tmp_cn" \
        --candidatos "$MOD3D/candidatos_para_modelar.tsv" \
        --outdir "$DOCK/control_negativo/topologia" 2>&1 | tee -a "$LOGFILE" \
      || log "    AVISO: no se pudo validar la topologia de los controles negativos"
    rm -rf "$tmp_cn"
  fi
fi

# ------------------------------------- 6a-bis. Validacion de formato en local
# El acoplamiento es el unico paso manual: son trece subidas a mano y el
# webserver valida el formato DESPUES de subir, abortando en el primer error.
# Antes se descubrian de uno en uno en el navegador (asi aparecio el residuo
# 'HIE' de cand03). Ahora se comprueban aqui todas las entradas de golpe, y si
# alguna no pasa el paso falla en lugar de dejar un protocolo que no se puede
# ejecutar.
log "Validando el formato de las entradas de HADDOCK"
if ! mm_run "$ENV_PY" python "$SCRIPTS/utils/validar_entradas_haddock.py" \
        --docking "$DOCK" 2>&1 | tee -a "$LOGFILE"; then
  log "ERROR: hay entradas que HADDOCK rechazaria; corrigelas antes de subirlas"
  exit 1
fi

# ----------------------------------------- 6b. Protocolo de ejecucion manual
# El protocolo se DERIVA de las tablas anteriores, no se escribe a mano: asi
# enumera las ejecuciones que existen de verdad y no se desfasa cuando se
# reejecuta el modelado.
log "Escribiendo el protocolo de ejecucion"
mm_run "$ENV_PY" python "$SCRIPTS/utils/escribir_protocolo_haddock.py" \
    --docking "$DOCK" \
    --referencia "$PDB_DIANA" \
    --ruta-referencia "$REF/${PDB_DIANA}.pdb" \
    --env-py "$ENV_PY" 2>&1 | tee -a "$LOGFILE"

log "Protocolo: $DOCK/PROTOCOLO_HADDOCK.md"
log "=== Fin ==="
