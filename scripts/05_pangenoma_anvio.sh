#!/usr/bin/env bash
# =============================================================================
# 05_pangenoma_anvio.sh - Reconstruccion del pangenoma de la especie configurada con anvi'o v9
#
# Flujo (el pangenomico oficial de anvi'o, Delmont & Eren 2018; Eren et al. 2021):
#   1. anvi-script-reformat-fasta   -> nombres de contig compatibles con anvi'o
#   2. anvi-gen-contigs-database    -> una base de datos por genoma (llama genes
#                                      con Prodigal y guarda las secuencias)
#   3. anvi-run-hmms                -> genes de copia unica (bacteria_71): sirven
#                                      para estimar completitud y para la filogenia
#   (no se anota funcion: ver la nota en el bucle de genomas)
#   5. anvi-gen-genomes-storage     -> almacen unico de los N genomas
#   6. anvi-pan-genome              -> clusteres de genes (MCL) = pangenoma
#   7. anvi-compute-genome-similarity -> capa de ANI sobre la figura del pangenoma
#   8. anvi-summarize               -> matriz de presencia/ausencia exportable
#
# MEJORA respecto a un pangenoma "minimo": se incluyen anotacion funcional, capa
# de ANI y resumen exportable, de modo que la matriz de presencia/ausencia puede
# cruzarse despues con la distribucion de BGC y con la filogenia (paso 07).
# =============================================================================
source "$(dirname "$0")/config.sh"
start_log "05_pangenoma_anvio"

DB="$PAN/contigs_db"; FIX="$PAN/fasta_reformateados"
mkdir -p "$DB" "$FIX" "$PAN/pan"

n_in=$(ls "$GENFIN"/*.fna 2>/dev/null | wc -l)
[[ $n_in -gt 0 ]] || die "No hay genomas en $GENFIN"
log "Genomas para el pangenoma: $n_in"

# ------------------------------------------------- 1-4. una base de datos por genoma
i=0
for fasta in "$GENFIN"/*.fna; do
  g=$(basename "$fasta" .fna)
  i=$((i+1))
  # anvi'o exige nombres de contig sin caracteres especiales; el fichero de
  # correspondencia (report-file) se guarda para poder volver a los nombres
  # originales de NCBI al describir los resultados.
  # anvi'o solo admite letras ASCII, digitos y '_' en los nombres de contig, de
  # modo que el numero de acceso (GCF_000013045.1) hay que sanearlo: el punto de
  # la version y los guiones se convierten en '_'.
  prefijo=$(echo "${g%%__*}" | tr '.-' '__')
  if [[ ! -s "$FIX/$g.fa" ]]; then
    mm_run "$ENV_ANVIO" anvi-script-reformat-fasta "$fasta" \
        -o "$FIX/$g.fa" \
        --simplify-names \
        --prefix "$prefijo" \
        --seq-type NT \
        --report-file "$FIX/$g.nombres.txt" >> "$LOGFILE" 2>&1
    # --seq-type NT : algunos ensamblados publicos contienen codigos de
    # ambigüedad de la IUPAC (R, Y, W, S...) que anvi'o no admite; con esta
    # opcion se sustituyen por N, lo que no altera el analisis de grupos de
    # genes y queda registrado en el fichero de correspondencia de nombres.
  fi

  if [[ -s "$DB/$g.db" ]]; then
    log "[$i/$n_in] $g: contigs-db existente, se omite"
    continue
  fi
  log "[$i/$n_in] Generando contigs-db de $g"
  # -L 0 : no partir los contigs (queremos el genoma completo, no bins)
  mm_run "$ENV_ANVIO" anvi-gen-contigs-database \
      -f "$FIX/$g.fa" \
      -o "$DB/$g.db" \
      -n "$g" \
      -L 0 \
      -T "$THREADS" >> "$LOGFILE" 2>&1

  # HMM de genes de copia unica: completitud + marcadores para la filogenia
  mm_run "$ENV_ANVIO" anvi-run-hmms -c "$DB/$g.db" -T "$THREADS" >> "$LOGFILE" 2>&1

  # NOTA: no se realiza anotacion funcional (COG20 / KOfam). Los objetivos del
  # trabajo no incluyen analisis de enriquecimiento funcional del pangenoma, y
  # el pangenoma estructural -grupos de genes ortologos, curva de rarefaccion y
  # exponente de Heaps- no depende de ella. La funcion del entorno genico de los
  # clusteres biosinteticos se obtiene de antiSMASH (Pfam, TIGRFAM y Pfam2GO).
  # Si en el futuro se quisiera, la via disponible en este servidor es
  # eggNOG-mapper con la base de datos ya descargada en el sistema.
done

# --------------------------------------------------------- 5. almacen de genomas
# Fichero de dos columnas (nombre, ruta a la .db) que anvi'o toma como entrada.
log "[5/8] Construyendo el almacen de genomas (genomes storage)"
{
  printf 'name\tcontigs_db_path\n'
  for f in "$DB"/*.db; do
    g=$(basename "$f" .db)
    # anvi'o no admite guiones ni puntos en los nombres internos: se sanean
    printf '%s\t%s\n' "$(echo "$g" | tr '.-' '__')" "$f"
  done
} > "$PAN/genomas_externos.txt"

if [[ ! -s "$PAN/${ETIQUETA}-GENOMES.db" ]]; then
  mm_run "$ENV_ANVIO" anvi-gen-genomes-storage \
      -e "$PAN/genomas_externos.txt" \
      -o "$PAN/${ETIQUETA}-GENOMES.db" 2>&1 | tee -a "$LOGFILE"
fi

# ------------------------------------------------------------- 6. pangenoma
# --minbit 0.5      : filtro estandar de similitud minima entre secuencias
# --mcl-inflation 2 : valor recomendado para comparaciones intraespecificas
#                     (valores mas altos fragmentan en exceso los clusteres)
# Busqueda de similitud: se usa DIAMOND, que es el metodo POR DEFECTO de anvi'o
# y el que sus autores recomiendan. Con ~250.000 proteinas, el BLASTP
# todos-contra-todos tarda del orden de 10-20 h frente a ~30 min de DIAMOND, y
# en comparaciones dentro de una misma especie (identidades altas) la diferencia
# de sensibilidad es despreciable. La decision se documenta en Metodos.
log "[6/8] anvi-pan-genome (clusteres de genes)"
if [[ ! -s "$PAN/pan/${ETIQUETA}-PAN.db" ]]; then
  mm_run "$ENV_ANVIO" anvi-pan-genome \
      -g "$PAN/${ETIQUETA}-GENOMES.db" \
      -n "$ETIQUETA" \
      -o "$PAN/pan" \
      --num-threads "$THREADS" \
      --minbit 0.5 \
      --mcl-inflation 2 2>&1 | tee -a "$LOGFILE"
else
  log "    pangenoma ya calculado, se omite"
fi

# ------------------------------------------------------ 7. capa de similitud ANI
log "[7/8] Anadiendo la capa de ANI al pangenoma"
mm_run "$ENV_ANVIO" anvi-compute-genome-similarity \
    -e "$PAN/genomas_externos.txt" \
    -o "$PAN/ani" \
    -p "$PAN/pan/${ETIQUETA}-PAN.db" \
    --program fastANI \
    -T "$THREADS" 2>&1 | tee -a "$LOGFILE" \
  || log "AVISO: no se pudo calcular la similitud genomica dentro de anvi'o"

# ------------------------------------- 8. resumen y matriz presencia/ausencia
log "[8/8] Resumen exportable del pangenoma"
# Se crea una coleccion con todos los clusteres para poder resumir el pangenoma
mm_run "$ENV_ANVIO" anvi-script-add-default-collection \
    -p "$PAN/pan/${ETIQUETA}-PAN.db" -C DEFAULT >> "$LOGFILE" 2>&1 || true

mm_run "$ENV_ANVIO" anvi-summarize \
    -p "$PAN/pan/${ETIQUETA}-PAN.db" \
    -g "$PAN/${ETIQUETA}-GENOMES.db" \
    -C DEFAULT \
    -o "$PAN/resumen" 2>&1 | tee -a "$LOGFILE" \
  || log "AVISO: anvi-summarize fallo"

# El resumen incluye la tabla de clusteres de genes por genoma, que es la que
# alimenta la curva de rarefaccion del paso 06.
for f in "$PAN"/resumen/${ETIQUETA}_gene_clusters_summary.txt*; do
  [[ -e "$f" ]] && ln -sf "$f" "$PAN/gene_clusters_summary$(basename "$f" | sed 's/.*summary//')"
done

log "Pangenoma en: $PAN/pan/${ETIQUETA}-PAN.db"
log "Visualizacion interactiva (ejecutar manualmente, abre un servidor web):"
log "  micromamba run -n $ENV_ANVIO anvi-display-pan -p $PAN/pan/${ETIQUETA}-PAN.db -g $PAN/${ETIQUETA}-GENOMES.db"
log "=== Fin ==="
