#!/usr/bin/env bash
# =============================================================================
# 14b_lassopred.sh - Prediccion de la estructura 3D de los lassopeptidos
#                    candidatos con LassoPred (ejecucion LOCAL)
#
# POR QUE LASSOPRED Y NO UN PREDICTOR GENERAL:
#   Los predictores de proposito general (AlphaFold, ESMFold) estan entrenados
#   con proteinas plegadas y tienden a devolver el peptido lineal o en horquilla,
#   sin enhebrar la cola a traves del macrolactama. LassoPred (Ouyang et al.,
#   2025, Nat Commun 16:5497) esta construido especificamente para esta
#   topologia: un clasificador anota las regiones de anillo, bucle y cola a
#   partir de la secuencia (con descriptores de ESM) y un constructor ensambla el
#   nudo de lazo imponiendo las restricciones geometricas del rotaxano, con
#   minimizacion posterior en campo de fuerzas de Amber.
#   De este modo la topologia no es algo que haya que esperar que el predictor
#   "acierte", sino una restriccion del propio metodo.
#
# REQUISITOS QUE COMPRUEBA EL SCRIPT (y que estan documentados por los autores):
#   - solo los 20 aminoacidos estandar
#   - longitud minima del nucleo: 12 residuos
#   - al menos un Asp o Glu en las posiciones 7, 8 o 9 (sin el no hay enlace
#     isopeptidico que cerrar, y la secuencia se rechaza)
#   - al menos 5 residuos despues de la posicion del isopeptido (bucle + cola)
#
# SALIDA por candidato: min1.pdb, min2.pdb, min3.pdb (hasta tres topologias
# alternativas ordenadas por longitud de bucle predicha), summary.csv con la
# anotacion, y los ficheros de campo de fuerzas (.prmtop/.inpcrd) por si luego
# se quiere hacer dinamica molecular.
#
# Uso:  bash scripts/14b_lassopred.sh [--fdir right|left|ambos]
# =============================================================================
source "$(dirname "$0")/config.sh"
start_log "14b_lassopred"

FDIR="ambos"            # por defecto se prueban las dos quiralidades de plegado
[[ "${1:-}" == "--fdir" ]] && FDIR="$2"

CAND="$MOD3D/candidatos_para_modelar.tsv"
[[ -s "$CAND" ]] || die "Falta $CAND. Ejecuta antes 14_preparar_modelado.py"
[[ -d "$LASSOPRED_DIR" ]] || die "No encuentro LassoPred en $LASSOPRED_DIR"

# ------------------------------------------- AmberTools desde su propio entorno
# LassoPred invoca tleap, cpptraj y pmemd.MPI por su nombre. Al PATH se anaden
# el bin de AmberTools y, DELANTE de el, el bin propio del TFM ($TFM_BIN).
#
# pmemd pertenece a Amber (licencia comercial) y no esta instalado: AmberTools
# solo trae 'sander', en serie. La llamada de LassoPred es
#     mpirun -np 8 pmemd.MPI ... -AllowSmallBox
# y sustituir pmemd por sander a secas no funciona, por dos motivos:
#   1) sander no reconoce -AllowSmallBox y aborta con "unknown flag", de modo
#      que los 8 rangos morian al instante y nunca se escribia min1.rst;
#   2) ocho copias de un binario en serie sobre los mismos ficheros son una
#      condicion de carrera, no un calculo paralelo.
# El envoltorio $TFM_BIN/pmemd.MPI resuelve las dos cosas: filtra los flags
# propios de pmemd y deja calcular a un unico proceso. Misma minimizacion, mismo
# campo de fuerzas y mismo fichero de entrada; se documenta en Mat. y metodos.
#
# El envoltorio vive en el repositorio del TFM y no dentro del entorno 'amber',
# que es COMPARTIDO con otros proyectos del servidor.
if [[ -d "$AMBER_BIN" ]]; then
  export PATH="$TFM_BIN:$AMBER_BIN:$PATH"
  log "AmberTools en el PATH: $AMBER_BIN"
  if [[ -x "$TFM_BIN/pmemd.MPI" ]]; then
    log "Envoltorio de pmemd.MPI (sander en serie): $TFM_BIN/pmemd.MPI"
  else
    die "Falta el envoltorio $TFM_BIN/pmemd.MPI (sustituye a pmemd, no instalado)"
  fi
else
  log "AVISO: no encuentro el entorno de AmberTools en $AMBER_BIN"
fi

# ---------------------------------------------------------- comprobacion previa
# LassoPred invoca pymol, tleap, cpptraj y mpirun+pmemd.MPI. Se verifica que
# esten accesibles en el entorno antes de lanzar nada, para no descubrir a mitad
# de una ejecucion de minutos que falta un ejecutable.
log "Comprobando dependencias de LassoPred en el entorno '$ENV_LASSOPRED'"
for prog in pymol tleap cpptraj mpirun; do
  # El PATH exportado arriba ya lleva AmberTools y micromamba antepone el bin del
  # entorno. No se sobrescribe PATH dentro de la subshell: hacerlo borraba
  # envs/lassopred/bin y pymol se declaraba ausente aunque estuviera instalado.
  if mm_run "$ENV_LASSOPRED" bash -lc "command -v $prog" >/dev/null 2>&1; then
    log "  OK   $prog"
  else
    log "  FALTA $prog"
    die "Falta $prog en el entorno $ENV_LASSOPRED (instalar: micromamba install -n $ENV_LASSOPRED -c conda-forge ambertools pymol-open-source openmpi)"
  fi
done
# pmemd.MPI pertenece a Amber (licencia comercial). Si no esta, se usa sander.MPI
# de AmberTools, que realiza la misma minimizacion con el mismo campo de fuerzas;
# la sustitucion se documenta en Materiales y metodos.
if mm_run "$ENV_LASSOPRED" bash -lc "command -v pmemd.MPI" >/dev/null 2>&1; then
  log "  OK   pmemd.MPI"
else
  log "  AVISO: pmemd.MPI no disponible; se usara el enlace a sander.MPI (AmberTools)"
fi

mkdir -p "$MOD3D/lassopred"

# ------------------------------------------------------------------ ejecucion
# Se recorre la tabla de candidatos: columna 'core' (secuencia del nucleo) y
# 'candidato' (nombre). awk salta la cabecera y localiza las columnas por nombre,
# de modo que el script no depende del orden de las columnas.
n_ok=0; n_fallo=0
while IFS=$'\t' read -r nombre core; do
  [[ -n "$nombre" && -n "$core" ]] || continue

  # --- filtros de admisibilidad (los mismos que aplica LassoPred internamente)
  if [[ ${#core} -lt 12 ]]; then
    log "[OMITIDO] $nombre: nucleo de ${#core} aa (<12, minimo de LassoPred)"; continue
  fi
  if [[ ! "$core" =~ ^[ACDEFGHIKLMNPQRSTVWY]+$ ]]; then
    log "[OMITIDO] $nombre: el nucleo contiene caracteres no estandar"; continue
  fi
  # Posiciones 7-9 del nucleo: al menos un Asp o Glu (residuo de cierre)
  pos789="${core:6:3}"
  if [[ ! "$pos789" =~ [DE] ]]; then
    log "[OMITIDO] $nombre: sin Asp/Glu en las posiciones 7-9 ($pos789); no hay enlace isopeptidico que cerrar"
    continue
  fi

  for dir in $( [[ "$FDIR" == "ambos" ]] && echo "right left" || echo "$FDIR" ); do
    etiqueta="${nombre}_${dir}"
    salida="$MOD3D/lassopred/$etiqueta"
    # Idempotencia: si ya hay un modelo minimizado, no se repite (cada ejecucion
    # tarda del orden de 5-15 minutos por secuencia)
    if compgen -G "$salida"/*/*"/min1.pdb" > /dev/null; then
      log "[$etiqueta] ya modelado, se omite"; continue
    fi
    mkdir -p "$salida"
    log "[$etiqueta] LassoPred: nucleo de ${#core} aa, plegado '$dir'"

    # LassoPred escribe en el directorio de trabajo actual y espera encontrar
    # ./construc_package, de modo que se ejecuta DENTRO de su propia carpeta y
    # los resultados se mueven despues al directorio del candidato.
    #
    # La entrada estandar se cierra ('< /dev/null') porque este bucle se
    # alimenta de una sustitucion de proceso y predict.py heredaba ese mismo
    # descriptor: la primera llamada se leia las lineas de los candidatos que
    # quedaban y el bucle terminaba antes de tiempo.
    if ( cd "$LASSOPRED_DIR" && \
         PATH="$TFM_BIN:$AMBER_BIN:$PATH" mm_run "$ENV_LASSOPRED" python predict.py \
             -seq "$core" \
             -tname "$etiqueta" \
             -fdir "$dir" >> "$LOGFILE" 2>&1 < /dev/null ); then
      # Las salidas quedan como <etiqueta>_<marca de tiempo>/ dentro del repo
      for d in "$LASSOPRED_DIR/${etiqueta}"_*; do
        [[ -d "$d" ]] && mv -f "$d" "$salida/" 2>/dev/null
      done
      n_ok=$((n_ok+1))
      log "[$etiqueta] completado -> $salida"
    else
      n_fallo=$((n_fallo+1))
      log "[$etiqueta] FALLO (ver log)"
      for d in "$LASSOPRED_DIR/${etiqueta}"_*; do
        [[ -d "$d" ]] && mv -f "$d" "$salida/" 2>/dev/null
      done
    fi
  done
done < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next}
                     {print $h["candidato"]"\t"$h["core"]}' "$CAND")

# --------------------------------------------- cierre del anillo macrolactamico
# LassoPred declara el enlace isopeptidico en tleap aunque los dos atomos esten
# a ~7,5 A, y deja el cierre a tres minimizaciones sucesivas. En su md_prod()
# todas las llamadas de MD estan comentadas, porque se escribieron para
# pmemd.cuda (GPU), asi que de fabrica solo se ejecuta la primera, que ademas
# sujeta todo el peptido (restraint_wt=50). El resultado son modelos a medio
# minimizar: el enlace queda en 1,5-2,6 A en vez de los ~1,33 A de una amida y
# la validacion topologica los rechaza por un anillo que si deberia cerrarse.
#
# Aqui se completan las etapas min2 (restriccion solo en los CA) y min3 (sin
# restricciones) con sander, en CPU. Son los ficheros de entrada de LassoPred,
# sin tocar ningun parametro. Medido en cand01_...region001_right:
#   LassoPred 2,105 A -> min1 1,639 A -> min2 1,355 A -> min3 1,334 A
# Se documenta en Materiales y metodos.
log "Cerrando el anillo macrolactamico (min2 + min3 con sander, en CPU)"
n_mdf=$(find "$MOD3D/lassopred" -type d -name 'MDfiles[0-9]' 2>/dev/null | wc -l)
if (( n_mdf > 0 )); then
  # Cada rango es independiente, de modo que se minimizan en paralelo. Cada
  # sander es de un solo hilo: se lanzan tantos como topologias, con tope en
  # $THREADS para no saturar la maquina.
  find "$MOD3D/lassopred" -type d -name 'MDfiles[0-9]' 2>/dev/null \
    | LASSOPRED_DIR="$LASSOPRED_DIR" xargs -P "$(( n_mdf < THREADS ? n_mdf : THREADS ))" -I{} \
        bash -c 'd="{}"; n=$(basename "$d" | tr -dc 0-9); r=$(dirname "$d");
                 [[ -s "$r/min${n}_cerrado.pdb" ]] && exit 0
                 bash "'"$SCRIPTS"'/utils/cerrar_macrolactama.sh" "$d" "$r/min${n}_cerrado.pdb"' \
        >> "$LOGFILE" 2>&1 \
    || log "AVISO: alguna minimizacion de cierre fallo (ver $LOGFILE)"
  log "Modelos con el anillo cerrado: $(find "$MOD3D/lassopred" -name 'min[0-9]_cerrado.pdb' | wc -l)/$n_mdf"
else
  log "AVISO: no hay directorios MDfilesN; no se puede completar la minimizacion"
fi

# ------------------------------------------------- consolidacion de resultados
# Se enlazan los PDB producidos en un unico directorio, que es lo que lee el
# paso 15 (validacion topologica). Se renombran incluyendo el candidato y la
# quiralidad para que la tabla de validacion sea legible.
#
# Se prefieren los modelos con el anillo ya cerrado (min[0-9]_cerrado.pdb) y
# solo se recurre a la salida directa de LassoPred (min[0-9].pdb) para las
# topologias cuyo cierre no haya podido completarse, de modo que el paso 15
# evalue siempre la mejor geometria disponible.
# IMPORTANTE (fallo corregido el 2026-11-26): esta consolidacion se hacia con un
# `find` sobre TODO "$MOD3D/lassopred" y con `ln -sf` sobre un directorio que no
# se vaciaba nunca. Cuando la priorizacion cambia de candidatos -- como paso al
# corregir el catalogo de BGC --, las carpetas de los candidatos antiguos siguen
# en lassopred/ y sus modelos entraban igualmente en modelos_pdb/. El paso 15 los
# validaba y el paso 17 preparaba sus ligandos, de modo que se habrian acoplado
# en HADDOCK regiones que ya no eran candidatas. Ahora:
#   1. modelos_pdb/ se vacia en cada ejecucion (son enlaces simbolicos: no se
#      pierde nada, se regeneran aqui mismo),
#   2. solo se recorren las carpetas de los candidatos que figuran en $CAND, es
#      decir la lista de candidatos VIGENTE.
# SEGUNDO FALLO DE LA MISMA FAMILIA (corregido el 2026-11-26, por la tarde):
# dentro de <candidato>_<quiralidad> LassoPred crea una subcarpeta POR EJECUCION
# con su fecha (<candidato>_<quiralidad>_AAAAMMDDhhmmss). La ejecucion de las
# 00:26 murio a mitad y dejo un min1.pdb sin minimizar ni cerrar -- de hecho con
# el disolvente dentro: 3.319 residuos --, y al consolidar se enlazaba junto a
# los modelos buenos de la ejecucion de las 13:17. El paso 15 lo rechazaba (su
# enlace isopeptidico estaba a 1,747 A), asi que no contaminaba las conclusiones,
# pero aparecia en la tabla de validacion como un "modelo rechazado" que en
# realidad no es un modelo, sino un fichero a medias. Por eso aqui se toma solo
# la subcarpeta de ejecucion MAS RECIENTE de cada quiralidad.
log "Consolidando los modelos generados"
mkdir -p "$MOD3D/modelos_pdb"
rm -f "$MOD3D"/modelos_pdb/*.pdb

# Carpetas admisibles: <candidato>_<quiralidad> para cada candidato de $CAND
dirs_vigentes=()
while IFS= read -r nombre; do
  [[ -n "$nombre" ]] || continue
  for dir in right left; do
    base="$MOD3D/lassopred/${nombre}_${dir}"
    [[ -d "$base" ]] || continue
    # De las subcarpetas <...>_AAAAMMDDhhmmss nos queda la ultima por nombre,
    # que por el formato de la fecha es tambien la mas reciente. Si LassoPred
    # hubiese escrito los PDB directamente en $base (versiones anteriores), se
    # usa $base.
    ultima=$(find "$base" -mindepth 1 -maxdepth 1 -type d | sort | tail -1)
    dirs_vigentes+=("${ultima:-$base}")
  done
done < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} {print $h["candidato"]}' "$CAND")

if [[ ${#dirs_vigentes[@]} -eq 0 ]]; then
  log "AVISO: ninguna carpeta de lassopred/ corresponde a un candidato de $CAND"
else
  while read -r pdb; do
    rel=$(realpath --relative-to="$MOD3D/lassopred" "$pdb")
    etiqueta=$(echo "$rel" | cut -d/ -f1)
    base=$(basename "$pdb" .pdb)
    # Si existe la version cerrada de esta misma topologia, la cruda se omite.
    if [[ "$base" != *_cerrado && -s "$(dirname "$pdb")/${base}_cerrado.pdb" ]]; then
      continue
    fi
    ln -sf "$pdb" "$MOD3D/modelos_pdb/${etiqueta}_${base}.pdb"
  done < <(find "${dirs_vigentes[@]}" \( -name "min[0-9].pdb" -o -name "min[0-9]_cerrado.pdb" \) 2>/dev/null)
fi

# Tabla con las anotaciones que predice LassoPred (anillo / bucle / cola)
log "Reuniendo los summary.csv de LassoPred"
mm_run "$ENV_PY" python "$SCRIPTS/utils/resumir_lassopred.py" \
    --lassopred "$MOD3D/lassopred" \
    --candidatos "$CAND" \
    --out "$TABLES/tabla_S6_lassopred.tsv" 2>&1 | tee -a "$LOGFILE"

log "Modelos generados: $(ls "$MOD3D"/modelos_pdb/*.pdb 2>/dev/null | wc -l) "\
"(ejecuciones correctas: $n_ok | fallidas: $n_fallo)"
log "Modelos para validar: $MOD3D/modelos_pdb"
log "Tabla S6 (anotacion de LassoPred): $TABLES/tabla_S6_lassopred.tsv"
log "Siguiente paso: 15_validar_topologia.py sobre \$MOD3D/modelos_pdb"
log "=== Fin ==="
