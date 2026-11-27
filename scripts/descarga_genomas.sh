#!/usr/bin/env bash

#descarga_genomas.sh
#Descarga de los genomas ensamblados de Salinibacter ruber desde NCBI
#mediante ncbi-genome-download v0.3.3 (Blin, 2023).

#Fase 1: --dry-run  -> inventario de los genomas disponible sin consumir 
#                      ancho de banda ni disco (optimizacion de memoria 
#                      y tiempo, tal como se describe en el TFM).
#Fase 2: descarga   -> FASTA + GenBank + assembly report, secciones
#                      RefSeq y GenBank, con tabla de metadatos.
#Fase 3: reorganizacion -> data/genomes_fasta/<accession>_<cepa>.fna

# Uso:  bash scripts/descarga_genomas.sh [--dry-run-only] [--solo-refseq]

source "$(dirname "$0")/config.sh"
start_log "descarga_genomas"

DRY_ONLY=0
SECCIONES="$NCBI_SECTIONS"
for arg in "$@"; do
  case "$arg" in
    --dry-run-only) DRY_ONLY=1 ;;
    --solo-refseq)  SECCIONES="refseq" ;;
    *) die "Argumento no reconocido: $arg" ;;
  esac
done

NGD=(mm_run "$ENV_DL" ncbi-genome-download)

#FASE 1
log "FASE 1: dry-run - inventario de genomas disponibles en NCBI"
for sec in $SECCIONES; do
  log "  seccion: $sec"
  "${NGD[@]}" bacteria \
      --section "$sec" \
      --genera "$TAXON_GENERA" \
      --assembly-levels all \
      --dry-run \
      > "$META/dryrun_${sec}.tsv" 2> >(tee -a "$LOGFILE" >&2) || \
      log "  AVISO: dry-run de $sec devolvio error (ver log)"
  n=$(grep -c '^GC' "$META/dryrun_${sec}.tsv" || true)
  log "  genomas listados en $sec: $n"
done

#Inventario combinado y sin duplicados de accesion
cat "$META"/dryrun_*.tsv 2>/dev/null | grep '^GC' | sort -u > "$META/inventario_disponible.tsv" || true
log "Inventario total (unico): $(wc -l < "$META/inventario_disponible.tsv") ensamblados"
log "  -> $META/inventario_disponible.tsv"

if [[ $DRY_ONLY -eq 1 ]]; then
  log "Modo --dry-run-only: se detiene aqui. Revisa el inventario antes de descargar."
  exit 0
fi

#FASE 2
log "FASE 2: descarga efectiva (formatos: $NCBI_FORMATS)"
for sec in $SECCIONES; do
  log "  descargando seccion $sec ..."
  "${NGD[@]}" bacteria \
      --section "$sec" \
      --genera "$TAXON_GENERA" \
      --assembly-levels all \
      --formats "$NCBI_FORMATS" \
      --parallel "$PARALLEL_DL" \
      --retries 3 \
      --metadata-table "$META/metadata_${sec}.tsv" \
      --output-folder "$RAW" 2>&1 | tail -5 | tee -a "$LOGFILE" || log "  AVISO: fallos parciales en $sec"
done

#Metadatos combinados (cabecera una sola vez)
head -1 "$(ls "$META"/metadata_*.tsv | head -1)" > "$META/metadata_todos.tsv"
tail -q -n +2 "$META"/metadata_*.tsv | sort -u >> "$META/metadata_todos.tsv"
log "Metadatos combinados: $META/metadata_todos.tsv ($(($(wc -l < "$META/metadata_todos.tsv")-1)) registros)"

#FASE 3
log "FASE 3: reorganizacion -> $GEN  (<accession>__<cepa>.fna)"
mm_run "$ENV_DL" python - "$META/metadata_todos.tsv" "$RAW" "$GEN" <<'PY' 2>&1 | tee -a "$LOGFILE"
import csv, gzip, os, re, shutil, sys

meta_f, raw, dest = sys.argv[1:4]
os.makedirs(dest, exist_ok=True)

def slug(s):
    s = re.sub(r'[^A-Za-z0-9._-]+', '_', (s or '').strip())
    return re.sub(r'_+', '_', s).strip('_') or 'NA'

#Mapa accession -> (organismo, cepa) desde la tabla de metadatos de NGD
info = {}
with open(meta_f, newline='') as fh:
    for row in csv.DictReader(fh, delimiter='\t'):
        acc = row.get('assembly_accession', '')
        if acc:
            info[acc] = (row.get('organism_name', ''), row.get('infraspecific_name', '') or row.get('isolate', ''))

#Un mismo ensamblado esta depositado dos veces: en RefSeq (GCF_xxxxxxxxx) y en
#GenBank (GCA_xxxxxxxxx) con el MISMO numero. Conservar las dos copias
#duplicaria cada genoma en el pangenoma, en el catalogo de BGC y en el tiempo
#de calculo, asi que cuando existe el par se mantiene solo la version RefSeq
#(curada) y se descarta la de GenBank.
candidatos = {}
for root, _dirs, files in os.walk(raw):
    for f in files:
        if not f.endswith('_genomic.fna.gz') or 'cds_from' in f or '_rna_' in f:
            continue
        acc = '_'.join(f.split('_')[:2])            #GCF_000013045.1
        num = acc.split('_', 1)[1]                  #000013045.1
        prev = candidatos.get(num)
        #GCF (RefSeq) tiene prioridad sobre GCA (GenBank)
        if prev is None or (acc.startswith('GCF') and not prev[0].startswith('GCF')):
            candidatos[num] = (acc, os.path.join(root, f))

n_dup = sum(1 for _root, _d, fs in os.walk(raw)
            for x in fs if x.endswith('_genomic.fna.gz')) - len(candidatos)
print(f"Ensamblados duplicados RefSeq/GenBank descartados: {n_dup}")

n = 0
for num, (acc, ruta) in sorted(candidatos.items()):
    org, strain = info.get(acc, ('', ''))
    strain = re.sub(r'^strain=', '', strain or '')
    #Nombre final: <accession>__<cepa>.fna (la accesion permite cruzar con los
    #metadatos; la cepa hace legibles las tablas y figuras de la memoria)
    name = f"{acc}__{slug(strain) if strain else slug(org)}.fna"
    with gzip.open(ruta, 'rb') as gi, open(os.path.join(dest, name), 'wb') as fo:
        shutil.copyfileobj(gi, fo)
    n += 1
print(f"FASTA descomprimidos y renombrados: {n}")
PY

log "Genomas listos: $(ls "$GEN"/*.fna 2>/dev/null | wc -l)"
log "La descarga cruda se conserva intacta en: $RAW"
log "=== Fin ==="
