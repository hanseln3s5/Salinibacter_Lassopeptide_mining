#!/usr/bin/env bash
# =============================================================================
# 07_filogenia_core.sh - Filogenia de genes nucleo (GToTree + IQ-TREE)
#
# ¿Por que una filogenia en un TFM de mineria genomica? Porque convierte el
# catalogo de BGC en una historia evolutiva: permite afirmar si un cluster esta
# conservado en todo el linaje, restringido a un clado o presente de forma
# dispersa (indicio de transferencia horizontal o de perdida recurrente). Sin
# arbol, la "distribucion y conservacion entre cepas" que plantea el objetivo
# general solo puede describirse, no interpretarse.
#
#   GToTree  : extrae y alinea los HMM de genes de copia unica (Bacteria, 74)
#   IQ-TREE  : maxima verosimilitud, ModelFinder (-m MFP) y soporte por
#              ultrafast bootstrap (-B 1000) + SH-aLRT (-alrt 1000)
#
# Salidas: results/03c_filogenia/gtotree/   (alineamiento concatenado, particiones)
#          results/03c_filogenia/iqtree/arbol_core.treefile  <- arbol final
# =============================================================================
source "$(dirname "$0")/config.sh"
start_log "07_filogenia_core"

mkdir -p "$PHYLO/iqtree"

n_in=$(ls "$GENFIN"/*.fna 2>/dev/null | wc -l)
[[ $n_in -gt 0 ]] || die "No hay genomas en $GENFIN"
log "Genomas para la filogenia: $n_in"

# Lista de rutas de genomas: formato de entrada que espera GToTree (-f)
ls "$GENFIN"/*.fna > "$PHYLO/lista_fasta.txt"

# ---------------------------------------------------------------- 1. GToTree
# -f  : lista de genomas en FASTA de nucleotidos
# -H  : juego de HMM (Bacteria = 74 genes de copia unica)
# -t  : anade los nombres de taxon a las etiquetas del arbol
# -G 0.2 : admite que falte hasta el 20 % de los genes en un genoma antes de
#          descartarlo (equilibrio entre numero de taxones y datos faltantes)
# -n/-j  : hilos para alineamiento y para trabajos en paralelo
# -N  : no construye el arbol (lo hara IQ-TREE con mejores parametros)
if [[ -s "$PHYLO/gtotree/Aligned_SCGs_mod_names.faa" ]]; then
  log "[1/2] GToTree ya ejecutado; se reutiliza el alineamiento"
else
  log "[1/2] GToTree: extraccion y alineamiento de genes de copia unica"
  mm_run "$ENV_PHYLO" GToTree \
      -f "$PHYLO/lista_fasta.txt" \
      -H Bacteria \
      -t \
      -G 0.2 \
      -n 4 -j "$((THREADS/4))" \
      -N \
      -o "$PHYLO/gtotree" 2>&1 | tee -a "$LOGFILE" \
    || die "GToTree fallo (revisa el log). ¿Estan descargados los HMM? 'gtt-hmms'"
fi

ALN=$(ls "$PHYLO"/gtotree/Aligned_SCGs*.faa 2>/dev/null | head -1)
[[ -s "$ALN" ]] || die "No encuentro el alineamiento concatenado en $PHYLO/gtotree"
log "Alineamiento: $ALN"

# --------------------------------------------------------------- 2. IQ-TREE
# -s         : alineamiento concatenado de proteinas
# -m MFP     : ModelFinder Plus elige el modelo de sustitucion por BIC
# -B 1000    : ultrafast bootstrap (soporte de ramas)
# -alrt 1000 : prueba SH-aLRT (segundo estadistico de soporte, mas conservador)
# -T         : hilos | --seed : semilla fija -> arbol reproducible
# --prefix   : nombre base de todos los ficheros de salida
log "[2/2] IQ-TREE: maxima verosimilitud con ModelFinder y 1000 UFBoot"
mm_run "$ENV_PHYLO" iqtree \
    -s "$ALN" \
    -m MFP \
    -B 1000 -alrt 1000 \
    -T "$THREADS" \
    --seed "$SEMILLA" \
    --prefix "$PHYLO/iqtree/arbol_core" \
    -redo 2>&1 | tee -a "$LOGFILE"

log "Arbol final (Newick): $PHYLO/iqtree/arbol_core.treefile"
log "Modelo seleccionado: $(grep -m1 'Best-fit model' "$PHYLO/iqtree/arbol_core.log" 2>/dev/null || echo 'ver .iqtree')"
log "Este arbol se usa en el paso 12 para mapear la presencia de BGC por clado."
log "=== Fin ==="
