#!/usr/bin/env bash
# =============================================================================
# config.sh - Configuracion central y unica del proyecto
#
# TFM: "Mineria genomica de Salinibacter ruber: priorizacion de clusteres
#       biosinteticos y modelado estructural in silico de lassopeptidos con
#       potencial farmacologico"
# Autor: Hansel Bienvenido Lopez Chevalier (MU Bioinformatica y Bioestadistica, UOC)
#
# TODOS los scripts empiezan con `source scripts/config.sh`, de modo que no hay
# ninguna ruta ni parametro escrito a mano dentro de los analisis: cambiando
# este fichero se re-ejecuta todo el flujo con otra configuracion. Esto es un
# requisito practico para que el trabajo sea reproducible y publicable.
# =============================================================================

# set -e : aborta el script en cuanto un comando falla (no se arrastran errores)
# set -u : aborta si se usa una variable no definida (evita rutas vacias tipo rm -rf /)
# set -o pipefail : en una tuberia a|b, si falla 'a' el conjunto se considera fallido
set -euo pipefail

# ------------------------------------------------------------------ 1. RUTAS
# Raiz del proyecto. Se deduce de donde esta este fichero ($PROJ/scripts/
# config.sh), de modo que el flujo funciona tal cual al copiar o mover el
# directorio. Para apuntar a otro sitio, basta exportar PROJ antes de llamarlo:
#   PROJ=/ruta/a/mi_proyecto bash scripts/run_all.sh
export PROJ="${PROJ:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
export DATA="$PROJ/data"                 # datos de entrada (solo lectura de facto)
export RES="$PROJ/results"               # todas las salidas de los analisis
export SCRIPTS="$PROJ/scripts"           # codigo (lo unico que se versiona en git)
export OTHER="$PROJ/other"               # memoria, bibliografia, notas, borradores
export LOGS="$RES/logs"                  # un log con fecha por ejecucion

export RAW="$DATA/raw_genomes"           # descarga cruda de NCBI, NUNCA se modifica
export GEN="$DATA/genomes_fasta"         # FASTA descomprimidos y renombrados
export GENQC="$DATA/genomes_qc"          # genomas que superan el control de calidad
export GENFIN="$DATA/genomes_final"      # conjunto final tras desreplicar por ANI
export META="$DATA/metadata"             # metadatos y tablas de NCBI
export REF="$DATA/reference"             # PDB de referencia, MIBiG, dianas, HMM

export QC="$RES/01_qc"                   # estadisticas de ensamblado + CheckM2
export TAX="$RES/03b_taxonomia"          # GTDB-Tk + ANI + desreplicacion
export PROKKA_DIR="$RES/02_prokka"       # reanotacion homogenea
export PAN="$RES/03_pangenome"           # anvi'o: pangenoma, apertura, enriquecimiento
export PHYLO="$RES/03c_filogenia"        # filogenia de genes nucleo (GToTree + IQ-TREE)
export AS="$RES/04_antismash"            # antiSMASH 8
export DBGC="$RES/04b_deepbgc"           # DeepBGC (deteccion ortogonal, ML)
export BIGS="$RES/05_bigscape"           # BiG-SCAPE 2 (GCFs + MIBiG)
export BSLICE="$RES/05b_bigslice"        # BiG-SLiCE (contraste frente a BiG-FAM)
export PRIOR="$RES/06_priorizacion"      # tabla de BGCs y puntuacion de prioridad
export PREC="$RES/07_precursores"        # precursores, nucleos, RODEO
export RRE="$RES/07b_rre"                # RREFinder (elemento de reconocimiento RiPP)
export MOD3D="$RES/08_modelos_3d"        # modelos tridimensionales
export TOPO="$RES/09_topologia"          # validacion del nudo de lazo
export FISQ="$RES/10_fisicoquimica"      # propiedades fisicoquimicas y de superficie
export DOCK="$RES/11_docking"            # docking frente a la ARN polimerasa
export TABLES="$RES/tables"              # tablas finales listas para la memoria
export FIGS="$RES/figures"               # figuras finales

# ------------------------------------------------- 2. PARAMETROS BIOLOGICOS
export TAXON_GENERA="Salinibacter"       # se descarga TODO el genero y se filtra
export TAXON_ESPECIE="Salinibacter ruber"
export PROKKA_GENUS="Salinibacter"
export PROKKA_SPECIES="ruber"
export GENOMA_REFERENCIA="GCF_000013045.1"   # S. ruber DSM 13855 (cepa tipo M31)

# ---- Etiqueta corta del conjunto, derivada del nombre de la especie
# "Salinibacter ruber" -> SRUBER (inicial del genero + epiteto especifico).
# Con ella se nombran las bases de datos de anvi'o, el dataset de BiG-SLiCE y la
# sesion de screen, de modo que al cambiar TAXON_ESPECIE no hay que editar
# ningun script. Se puede fijar a mano antes de llamar a este fichero; si se
# cambia cuando ya hay resultados, los ficheros anteriores dejan de encontrarse.
if [[ -z "${ETIQUETA:-}" ]]; then
  _genero="${TAXON_ESPECIE%% *}"
  _epiteto="${TAXON_ESPECIE#* }"
  ETIQUETA="$(printf '%s%s' "${_genero:0:1}" "$_epiteto" | tr '[:lower:]' '[:upper:]')"
  unset _genero _epiteto
fi
export ETIQUETA                                                        # SRUBER
export ETIQUETA_MIN="$(printf '%s' "$ETIQUETA" | tr '[:upper:]' '[:lower:]')"  # sruber

# ---- Linaje taxonomico, de reino a familia
# Lo exige la tabla de taxonomia de BiG-SLiCE (el genero y la especie se toman
# de TAXON_GENERA y TAXON_ESPECIE). Para otra bacteria, estos seis campos y las
# dos variables de arriba son lo unico que hay que repasar.
export TAX_REINO="Bacteria"
export TAX_FILO="Bacteroidota"
export TAX_CLASE="Rhodothermia"
export TAX_ORDEN="Rhodothermales"
export TAX_FAMILIA="Salinibacteraceae"

# Secciones de NCBI: RefSeq (curada) + GenBank (incluye ensamblados no en RefSeq)
export NCBI_SECTIONS="refseq genbank"
export NCBI_FORMATS="fasta,genbank,assembly-report"
export N_GENOMAS_OBJETIVO=85             # tamano del conjunto descrito en la memoria

# ---- Umbrales de calidad del ensamblado (justificados en Materiales y metodos)
export MAX_CONTIGS=500        # un ensamblado muy fragmentado parte los BGC en trozos
export MIN_N50=20000          # pb; por debajo, un BGC de ~20 kb no cabe en un contig
export MIN_LEN=2500000        # pb; genoma de S. ruber ~3,5-3,8 Mb
export MAX_LEN=5000000        # pb; longitudes mayores sugieren contaminacion
export MIN_COMPLETITUD=90     # % (CheckM2); por debajo faltarian regiones
export MAX_CONTAMINACION=5    # % (CheckM2); criterio MIMAG de "alta calidad"

# ---- Verificacion taxonomica y desreplicacion por identidad media de nucleotidos
export ANI_ESPECIE=95.0       # >=95 % ANI = misma especie (limite estandar)
export ANI_CLON=99.9          # >=99,9 % ANI = replicas practicamente identicas;
                              # se conserva una sola para no inflar el pangenoma
                              # ni contar varias veces el mismo BGC

# ---- Mineria de clusteres
export AS_STRICTNESS="relaxed"   # relaxed: mayor sensibilidad para RiPP poco canonicos
export BIGSCAPE_CUTOFFS="0.3,0.5" # 0,3 = GCF (estandar); 0,5 = analisis de sensibilidad
export MIBIG_VERSION="4.0"

# ---- Seleccion de los candidatos que se modelan y acoplan
export N_CANDIDATOS=3         # candidatos que pasan al modelado 3D y al docking
# 1 = un candidato por familia de clusteres (GCF). La puntuacion premia la
# conservacion, de modo que los miembros de una misma familia puntuan casi igual
# y copan los primeros puestos: sin este criterio, dos de los tres candidatos
# saldrian de la misma familia (FAM_00029) y se gastaria un tercio del esfuerzo
# en una replica del mismo cluster. Tomando el mejor de cada familia se cubre
# mas diversidad con las mismas ejecuciones.
export UNO_POR_GCF=1

# ---- Lassopeptidos: rangos de referencia usados en los filtros y validaciones
export CORE_MIN=15            # longitud minima del peptido nucleo (aa)
export CORE_MAX=26            # longitud maxima del peptido nucleo (aa)
export ANILLO_MIN=7           # residuos del macrolactama
export ANILLO_MAX=9

# ---- Diana molecular para el docking
export PDB_DIANA="6N60"       # complejo microcina J25 - ARN polimerasa de E. coli

# ---- Control positivo de la validacion topologica (paso 15)
# La microcina J25 extraida de $PDB_DIANA: un lazopeptido real, de estructura
# resuelta, sobre el que los criterios geometricos DEBEN dar positivo. Sin este
# control, un veredicto del paso 15 no es interpretable.
export CONTROL_TOPO_CADENA="M"                       # cadena del peptido en 6N60
export CONTROL_TOPO_PDB="$REF/controles/mccJ25_6N60.pdb"
export CONTROL_TOPO_CIERRE=8                         # macrolactama Gly1-Glu8
export CONTROL_TOPO_TAPONES="F19,Y20"                # tapones descritos en la bibliografia
                              # (Braffman et al., 2019): sirve de diana Y de control
                              # positivo para validar el protocolo de docking

# ------------------------------------------------------- 3. RECURSOS Y SEMILLA
export THREADS=16             # nucleos a usar (la maquina tiene 24)
export PARALLEL_DL=4          # descargas simultaneas; NCBI limita peticiones
export SEMILLA=2026           # semilla fija en TODO proceso estocastico
                              # (docking, bootstrap, remuestreos): reproducibilidad

# ----------------------------------------------------- 4. ENTORNOS SOFTWARE
# Los analisis se ejecutan con `mm_run <entorno> <comando>`: cada herramienta
# corre en su propio entorno micromamba, sin mezclar dependencias ni activar
# nada de forma interactiva (esencial para que el flujo funcione en batch).
# Instalacion de micromamba. Se respeta lo que ya haya en el entorno y, si no
# hay nada, se usan las rutas habituales dentro del HOME del usuario: asi el
# flujo no queda atado a una cuenta concreta del servidor.
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
export MM="${MM:-$(command -v micromamba || echo "$HOME/bin/micromamba")}"

export ENV_DL="ncbi-genome-download"   # ncbi-genome-download 0.3.3
export ENV_PROKKA="prokka"             # Prokka 1.14/1.15
export ENV_ANVIO="anvio-9"             # anvi'o v9 (+ fastANI, muscle, iqtree)
export ENV_AS="antismash"              # antiSMASH 8.0.4
export ENV_BIGS="bigscape"             # BiG-SCAPE 2.0.3
export ENV_BSLICE="GenomeMining"       # BiG-SLiCE + DeepBGC + antiSMASH
export ENV_CHECKM2="checkm2"           # CheckM2 1.1.0 (entorno funcional)
# Ruta de la base de datos de CheckM2 (se descarga una vez; la variable es la que
# lee la herramienta). El entorno 'calidad' tiene la instalacion de CheckM2 rota
# (libtensorflow), de modo que CheckM2 se ejecuta siempre desde ENV_CHECKM2.
# Se reutiliza la base de datos ya descargada para el proyecto BGC_suelos en
# das1 (3,08 GB, 6.518.230 secuencias, verificada con 'diamond dbinfo'). Si
# algun dia cambia de sitio, basta con editar esta variable; el flujo busca en
# orden las rutas conocidas y se queda con la primera que exista.
for _db in \
    "/mnt/das1/BGC_suelos/others/db/checkm2/CheckM2_database/uniref100.KO.1.dmnd" \
    "/mnt/das1/BGC_suelos_smoke/others/db/checkm2/CheckM2_database/uniref100.KO.1.dmnd" \
    "$REF/checkm2_db/CheckM2_database/uniref100.KO.1.dmnd"; do
  [[ -s "$_db" ]] && { export CHECKM2DB="$_db"; break; }
done
unset _db
export CHECKM2DB="${CHECKM2DB:-$REF/checkm2_db/CheckM2_database/uniref100.KO.1.dmnd}"
export ENV_CALIDAD="calidad"           # CheckM2 + GTDB-Tk + fastANI + skani
export ENV_PHYLO="gtotree"             # GToTree + IQ-TREE + muscle
export ENV_DEEPBGC="deepbgc"           # DeepBGC
export ENV_RRE="RREFinder"             # RREFinder
export ENV_CORASON="corason"           # CORASON + mafft
export ENV_BIO="bioinfo"               # seqkit, datamash, mafft
export ENV_PY="lassoml"                # entorno python con Biopython (analisis propios)
export ENV_PYMOL="lassopred"           # PyMOL

# Entorno para las figuras. NO se usa el de anvi'o: su matplotlib esta roto por
# una incompatibilidad de version propia de anvi'o ("cannot import name
# 'mplDeprecation'"), y arreglarlo ahi obligaria a tocar un entorno delicado del
# que dependen los pasos 05 y 06. El entorno de Python del proyecto trae un
# matplotlib funcional y es el que ya usan los pasos 21 y 21b.
export ENV_FIGURAS="${ENV_FIGURAS:-$ENV_PY}"
# LassoPred (Ouyang et al., 2025): prediccion de estructura 3D especifica de
# lassopeptidos. Se ejecuta en local desde su propio clon, en el entorno que
# contiene sus dependencias (torch, fair-esm, scikit-learn 1.3.2, PyMOL y
# AmberTools para tleap/cpptraj/sander).
export ENV_LASSOPRED="lassopred"
export LASSOPRED_DIR="$OTHER/tools/LassoPred"

# RODEO 2 (Tietz et al., 2017) ya instalado en el sistema, con Pfam-A comprimido
# en su hmm_dir. Se ejecuta en LOCAL (no en el webserver): queda registrada la
# version, el analisis es offline y reproducible, y se puede lanzar sobre todas
# las regiones. Su entorno usa Python 2.7 con numpy 1.12 / scikit-learn 0.19,
# que son las versiones con las que se entrenaron sus clasificadores.
# AmberTools (tleap, cpptraj, sander) en su propio entorno: instalarlo dentro
# del entorno de LassoPred obliga al resolvedor a respetar su pin de Python 3.10
# y la resolucion se eterniza. LassoPred llama a estos programas por su nombre,
# de modo que basta con anteponer este bin al PATH al ejecutarlo.
export ENV_AMBER="amber"
export AMBER_BIN="$MAMBA_ROOT_PREFIX/envs/amber/bin"
# Bin propio del TFM, que se antepone al de AmberTools. Contiene el envoltorio
# de pmemd.MPI (ver 14b_lassopred.sh). Vive aqui, y no dentro del entorno
# 'amber', porque ese entorno es COMPARTIDO con otros proyectos del servidor.
export TFM_BIN="$OTHER/bin"

export ENV_RODEO="rodeo"               # Python 2.7 + numpy 1.12 + sklearn 0.19
export RODEO_DIR="/home/hanseln4s5/rodeo2"

# RREFinder (Kloosterman et al., 2020): busca el dominio RRE, que es el que
# reconoce la secuencia lider del precursor. NO es un paquete instalado en su
# entorno: es un clon que se ejecuta como `python RRE.py` DESDE su propio
# directorio, porque lee rutas relativas de su config.ini (data/hmm/*.hmm,
# data/database/*). Hasta el 2026-11-26 el paso 13 lo invocaba como
# `python -m RREFinder.RRE`, que no existe: fallaba con ModuleNotFoundError y el
# paso lo daba por AVISO y seguia, de modo que results/07b_rre/ quedaba VACIO y
# la confirmacion del RRE no se hacia nunca.
export RRE_DIR="/home/hanseln4s5/RREFinder"

# Pfam-A ya comprimido con hmmpress: se REUTILIZA el existente en lugar de que
# cada herramienta descargue su propia copia de ~1,5 GB.
export PFAM_HMM="$RODEO_DIR/hmm_dir/Pfam-A.hmm"

# Sitios donde buscar un Pfam-A ya indexado, en orden de preferencia. El paso
# 00b recorre la lista e informa del primero que encuentre, de modo que en otra
# maquina basta anadir aqui la ruta correspondiente. Admite comodines.
export PFAM_CANDIDATOS="$PFAM_HMM $HOME/get_homologues-x86_64-*/db/Pfam-A.hmm $REF/pfam/Pfam-A.hmm"

# mm_run <entorno> <comando...> : ejecuta un comando dentro de un entorno concreto
mm_run () {
  local env="$1"; shift
  "$MM" run -n "$env" "$@"
}
export -f mm_run

# ------------------------------------------------------------- 5. UTILIDADES
# log: imprime con marca de tiempo por pantalla y al fichero de log a la vez
log ()  { printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*" | tee -a "${LOGFILE:-/dev/null}"; }
# die: mensaje de error y salida con codigo 1 (aborta el script)
die ()  { printf '[ERROR] %s\n' "$*" >&2; exit 1; }

# start_log <nombre_paso>: abre un log fechado y anota el contexto de ejecucion.
# Guardar host, fecha y version de git por paso es lo que permite rastrear
# despues que version del codigo produjo cada resultado publicado.
start_log () {
  mkdir -p "$LOGS"
  export PASO="$1"
  export LOGFILE="$LOGS/$1_$(date '+%Y%m%d_%H%M%S').log"
  log "=== Inicio: $1 ==="
  log "Host: $(hostname) | Usuario: $USER | Threads: $THREADS | Semilla: $SEMILLA"
  log "Codigo: $(cd "$PROJ" && git rev-parse --short HEAD 2>/dev/null || echo 'sin git')"
}

# Crea de una sola vez todo el arbol de directorios de salida (idempotente)
mkdir -p "$RAW" "$GEN" "$GENQC" "$GENFIN" "$META" "$REF" "$QC" "$TAX" "$PROKKA_DIR" \
         "$PAN" "$PHYLO" "$AS" "$DBGC" "$BIGS" "$BSLICE" "$PRIOR" "$PREC" "$RRE" \
         "$MOD3D" "$TOPO" "$FISQ" "$DOCK" "$TABLES" "$FIGS" "$LOGS"
