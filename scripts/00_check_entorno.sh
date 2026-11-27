#!/usr/bin/env bash
# =============================================================================
# 00_check_entorno.sh - Verifica que todas las herramientas del flujo existen
#                       y deja constancia de las versiones usadas (trazabilidad
#                       para el apartado de Materiales y metodos).
# Salida: results/tables/versiones_software.tsv
# =============================================================================
source "$(dirname "$0")/config.sh"
start_log "00_check_entorno"

OUT="$TABLES/versiones_software.tsv"
printf 'herramienta\tentorno\tversion\testado\n' > "$OUT"

check () {   # check <nombre> <env> <comando de version...>
  local nombre="$1" env="$2"; shift 2
  local v estado
  if v=$(mm_run "$env" "$@" 2>&1 | grep -oiE '[0-9]+\.[0-9]+(\.[0-9]+)?' | head -1); then
    [[ -n "$v" ]] && estado="OK" || { v="NA"; estado="REVISAR"; }
  else
    v="NA"; estado="FALTA"
  fi
  printf '%s\t%s\t%s\t%s\n' "$nombre" "$env" "$v" "$estado" | tee -a "$OUT"
}

log "Comprobando herramientas del flujo de trabajo..."
check "ncbi-genome-download" "$ENV_DL"      ncbi-genome-download --version
check "CheckM2"              "$ENV_CHECKM2" checkm2 --version
check "Prokka"               "$ENV_PROKKA"  prokka --version
# anvi'o imprime "Anvi'o ...: eunice (v9)" y luego "Python ...: 3.10.x": se
# extrae la version entre parentesis de la linea de anvi'o, no la de Python.
v_anvio=$(mm_run "$ENV_ANVIO" anvi-pan-genome -v 2>&1 | grep -i "anvi'o" | grep -oE 'v[0-9]+(\.[0-9]+)*' | head -1)
printf '%s\t%s\t%s\t%s\n' "anvi'o" "$ENV_ANVIO" "${v_anvio:-NA}" \
       "$([[ -n "$v_anvio" ]] && echo OK || echo REVISAR)" | tee -a "$OUT"
check "antiSMASH"            "$ENV_AS"      antismash --version
check "BiG-SCAPE"            "$ENV_BIGS"    bigscape --version

# -----------------------------------------------------------------------------
# Resto de herramientas que cita Materiales y metodos. Antes la tabla solo
# recogia seis, de modo que la "tabla de versiones" prometida en la memoria no
# respaldaba la mayoria de las herramientas citadas. Cada linea usa el comando
# que de verdad imprime la version de esa herramienta: varias no responden a
# --version (o responden con la de una dependencia), por eso no todas se pueden
# resolver con el mismo patron.
# -----------------------------------------------------------------------------
check "skani"                "$ENV_CALIDAD" skani -V
check "GToTree"              "$ENV_PHYLO"   GToTree -v
check "IQ-TREE"              "$ENV_PHYLO"   iqtree --version
check "DIAMOND"              "$ENV_ANVIO"   diamond --version
check "Prodigal"             "$ENV_PROKKA"  prodigal -v
# HMMER no tiene --version; la imprime en la cabecera de la ayuda.
check "HMMER"                "$ENV_AS"      hmmsearch -h
# DeepBGC y BiG-SLiCE: 'deepbgc --version' imprime la ayuda y 'bigslice' exige
# sus bases de datos, asi que se lee la version del paquete de Python.
check "DeepBGC"              "$ENV_DEEPBGC" python -c "import deepbgc;print(deepbgc.__version__)"
check "BiG-SLiCE"            "$ENV_BSLICE"  python -c "import importlib.metadata as m;print(m.version('bigslice'))"
check "AmberTools (sander)"  "$ENV_AMBER"   sander --version
check "AmberTools (cpptraj)" "$ENV_AMBER"   cpptraj --version
check "PyMOL"                "$ENV_PYMOL"   pymol -cq -d "print(cmd.get_version()[0])"
# TM-align imprime "Version 20240303" en su ayuda; el patron numerico generico
# de check() no la captura, asi que se extrae aqui.
v_tm=$(mm_run "$ENV_PY" bash -c "TMalign -h 2>&1 | grep -oE 'Version [0-9]+' | head -1" | awk '{print $2}')
printf '%s\t%s\t%s\t%s\n' "TM-align" "$ENV_PY" "${v_tm:-NA}" \
       "$([[ -n "$v_tm" ]] && echo OK || echo FALTA)" | tee -a "$OUT"
check "Biopython"            "$ENV_PY"      python -c "import Bio;print(Bio.__version__)"
check "matplotlib"           "$ENV_PY"      python -c "import matplotlib;print(matplotlib.__version__)"

# Herramientas que no son un ejecutable con --version: se registran con su
# procedencia para que la trazabilidad no quede incompleta.
printf 'RREFinder\t%s\t%s\t%s\n' "$ENV_RRE" "perfiles RREFam v4 / RRE_v7_3" \
       "$([[ -d "$RRE_DIR" ]] && echo OK || echo FALTA)" | tee -a "$OUT"
printf 'RODEO 2\t%s\t%s\t%s\n' "$ENV_RODEO" "repositorio local (Python 2.7)" \
       "$([[ -d "${RODEO_DIR:-/home/hanseln4s5/rodeo2}" ]] && echo OK || echo FALTA)" | tee -a "$OUT"
printf 'LassoPred\t%s\t%s\t%s\n' "$ENV_LASSOPRED" "v1.0 (repositorio local)" \
       "$([[ -d "${LASSOPRED_DIR:-}" ]] && echo OK || echo REVISAR)" | tee -a "$OUT"
printf 'HADDOCK\tweb\t2.4\tPASO MANUAL (webserver)\n' | tee -a "$OUT"
printf 'MIBiG\t%s\t4.0\tbase de datos\n' "$ENV_AS" | tee -a "$OUT"

log "Tabla de versiones escrita en: $OUT"
log "NOTA: RODEO 2 y LassoPred se ejecutan en local (pasos 13r y 14b);"
log "      el unico paso en webserver es HADDOCK 2.4 (ver paso 17)."
log "=== Fin ==="
