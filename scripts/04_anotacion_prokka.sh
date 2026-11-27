#!/usr/bin/env bash
# =============================================================================
# 04_anotacion_prokka.sh - Reanotacion homogenea de todos los genomas (Prokka)
#
# MOTIVO: los genomas de NCBI vienen anotados con versiones distintas de PGAP a
# lo largo de los anos. Comparar pangenomas o BGC entre anotaciones heterogeneas
# introduce diferencias que son artefactos del anotador, no biologia. Se reanota
# TODO con la misma version y los mismos parametros.
#
# Ademas se usa el proteoma de la cepa tipo como base de evidencia primaria
# (--proteins), lo que homogeneiza los nombres de gen dentro de la especie.
#
# Salidas: results/02_prokka/<genoma>/<genoma>.{gbk,gff,faa,ffn,fna,tsv,txt}
#          results/02_prokka/gbk/      <- todos los .gbk juntos (entrada antiSMASH)
#          results/tables/tabla_S3_anotacion_prokka.tsv
# =============================================================================
source "$(dirname "$0")/config.sh"
start_log "04_anotacion_prokka"

mkdir -p "$PROKKA_DIR/gbk" "$PROKKA_DIR/faa" "$PROKKA_DIR/gff"

n_in=$(ls "$GENFIN"/*.fna 2>/dev/null | wc -l)
[[ $n_in -gt 0 ]] || die "No hay genomas en $GENFIN. Ejecuta antes 03_taxonomia_derreplicacion.sh"
log "Genomas a anotar: $n_in"

# --- Proteoma de referencia (opcional pero recomendable): mejora la consistencia
# de los nombres de gen y reduce los "hypothetical protein" entre cepas.
PROT_REF="$REF/${GENOMA_REFERENCIA}_proteinas.faa"
OPT_PROT=()
if [[ -s "$PROT_REF" ]]; then
  OPT_PROT=(--proteins "$PROT_REF")
  log "Usando evidencia primaria: $PROT_REF"
else
  log "AVISO: sin proteoma de referencia en $PROT_REF; Prokka usara solo sus bases de datos."
  log "       (para generarlo: descargar el .faa de $GENOMA_REFERENCIA de NCBI a \$REF)"
fi

# ------------------------- sello de configuracion de la anotacion
# La comparabilidad entre genomas exige que TODOS se anoten con los mismos
# parametros. Si la evidencia usada cambia (p. ej. se incorpora el proteoma de
# la cepa tipo), una anotacion mixta introduciria diferencias que son artefacto
# del anotador y no biologia. Para evitarlo se guarda un sello con la
# configuracion: si no coincide con la actual, se rehace la anotacion completa.
SELLO="$PROKKA_DIR/.configuracion_anotacion"
CONFIG_ACTUAL="proteinas=${PROT_REF:-ninguna}|kingdom=Bacteria|genus=$PROKKA_GENUS|species=$PROKKA_SPECIES|rfam=si"
[[ -s "$PROT_REF" ]] || CONFIG_ACTUAL="proteinas=ninguna|kingdom=Bacteria|genus=$PROKKA_GENUS|species=$PROKKA_SPECIES|rfam=si"

if [[ -s "$SELLO" ]] && [[ "$(cat "$SELLO")" != "$CONFIG_ACTUAL" ]]; then
  log "La configuracion de anotacion ha cambiado:"
  log "  anterior: $(cat "$SELLO")"
  log "  actual:   $CONFIG_ACTUAL"
  log "Se rehace la anotacion de TODOS los genomas para que sea homogenea."
  rm -rf "$PROKKA_DIR"/*/ "$PROKKA_DIR"/gbk/* "$PROKKA_DIR"/faa/* "$PROKKA_DIR"/gff/*
  mkdir -p "$PROKKA_DIR/gbk" "$PROKKA_DIR/faa" "$PROKKA_DIR/gff"
fi
printf '%s' "$CONFIG_ACTUAL" > "$SELLO"

# Los directorios de enlaces centralizados (gbk/faa/gff) son la entrada de los
# pasos siguientes: se purgan los enlaces de genomas que ya no pertenecen al
# conjunto final, para que antiSMASH y BiG-SCAPE no analicen material obsoleto.
purgados=0
for enlace in "$PROKKA_DIR"/gbk/*.gbk; do
  [[ -e "$enlace" ]] || continue
  g=$(basename "$enlace" .gbk)
  if [[ ! -s "$GENFIN/$g.fna" ]]; then
    rm -f "$PROKKA_DIR/gbk/$g.gbk" "$PROKKA_DIR/faa/$g.faa" "$PROKKA_DIR/gff/$g.gff"
    purgados=$((purgados+1))
  fi
done
[[ $purgados -gt 0 ]] && log "Purgados $purgados enlaces de genomas ya no incluidos"

i=0
for fasta in "$GENFIN"/*.fna; do
  g=$(basename "$fasta" .fna)
  i=$((i+1))
  salida="$PROKKA_DIR/$g"

  # Idempotencia: si el .gbk ya existe y no esta vacio, no se repite el genoma.
  # Asi se puede relanzar el script tras una interrupcion sin perder trabajo.
  if [[ -s "$salida/$g.gbk" ]]; then
    log "[$i/$n_in] $g: ya anotado, se omite"
  else
    log "[$i/$n_in] Anotando $g"
    # --kingdom Bacteria : juegos de HMM y codigo genetico bacteriano
    # --genus/--species  : solo afecta a los metadatos del GenBank resultante
    # --locustag         : prefijo unico de identificadores; imprescindible para
    #                      que BiG-SCAPE y anvi'o no confundan genes homonimos
    # --prefix           : nombre base de los ficheros de salida
    # --rfam             : anota tambien ARN no codificantes (contexto del cluster)
    # --force            : sobreescribe una ejecucion previa incompleta
    # --cpus             : hilos
    mm_run "$ENV_PROKKA" prokka \
        --outdir "$salida" \
        --prefix "$g" \
        --locustag "${g%%__*}" \
        --kingdom Bacteria \
        --genus "$PROKKA_GENUS" \
        --species "$PROKKA_SPECIES" \
        --strain "${g#*__}" \
        --rfam \
        --cpus "$THREADS" \
        --force \
        "${OPT_PROT[@]}" \
        "$fasta" >> "$LOGFILE" 2>&1 \
      || { log "AVISO: Prokka fallo en $g (ver log); se continua con el resto"; continue; }
  fi

  # Centralizar los ficheros clave con enlaces simbolicos facilita los pasos
  # siguientes (antiSMASH necesita los .gbk; anvi'o y BiG-SCAPE, los .faa/.gff)
  ln -sf "$salida/$g.gbk" "$PROKKA_DIR/gbk/$g.gbk"
  ln -sf "$salida/$g.faa" "$PROKKA_DIR/faa/$g.faa"
  ln -sf "$salida/$g.gff" "$PROKKA_DIR/gff/$g.gff"
done

# ------------------------------------------------- Tabla resumen de anotacion
# Se extraen los recuentos del fichero <genoma>.txt que genera Prokka: numero de
# CDS, ARNt, ARNr, etc. Es la tabla que documenta el conjunto anotado.
log "Generando tabla resumen de la anotacion"
{
  printf 'genoma\tcontigs\tbases\tCDS\trRNA\ttRNA\ttmRNA\trepeat_region\n'
  # Se recorre el conjunto FINAL de genomas ($GENFIN), no todos los directorios
  # de $PROKKA_DIR: las anotaciones de genomas descartados en pasos anteriores
  # (fuera de especie, clones o excedentes del tope) siguen en disco y no deben
  # entrar en la tabla, que describe exactamente las cepas analizadas.
  for fasta in "$GENFIN"/*.fna; do
    g=$(basename "$fasta" .fna)
    txt="$PROKKA_DIR/$g/$g.txt"
    [[ -s "$txt" ]] || continue
    # awk recorre el .txt (formato "clave: valor") y lo vuelca en una sola fila
    awk -v g="$g" -F': ' '
      {v[$1]=$2}
      END{printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n", g, v["contigs"], v["bases"],
                 v["CDS"], v["rRNA"], v["tRNA"], v["tmRNA"], v["repeat_region"]}' "$txt"
  done
} > "$TABLES/tabla_S3_anotacion_prokka.tsv"

log "Anotaciones completadas: $(ls "$PROKKA_DIR"/gbk/*.gbk 2>/dev/null | wc -l)"
log "Tabla S3: $TABLES/tabla_S3_anotacion_prokka.tsv"
log "=== Fin ==="
