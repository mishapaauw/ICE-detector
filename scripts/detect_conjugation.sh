#!/usr/bin/env bash
# Detect conjugation systems and relaxases with MacSyFinder + CONJScan.
# Runs on whole contigs (ordered replicons, one MacSyFinder run per contig) so
# systems are not cut at region borders, and never span two contigs;
# summarize_conjugation.py maps hits onto regions afterwards.
# Output: <outdir>/macsyfinder/<genome>/<contig>/
# Usage: detect_conjugation.sh <ppanggolin_dir> <outdir> [cpu] [models_dir] [topology]
#        [use_pangenome: yes|no]
set -euo pipefail

PPG=$1
OUTDIR=$2
CPU=${3:-4}
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
MODELS_DIR=${4:-$ROOT/db/macsy_models}
TOPOLOGY=${5:-circular}
# "no" in single-genome mode: the proteins in $OUTDIR are authoritative and any
# pangenome.h5 in $PPG is a leftover from an earlier run, whose gene calls would
# silently disagree with the gene table this run wrote.
USE_PANGENOME=${6:-yes}

if [ ! -d "$MODELS_DIR/CONJScan" ]; then
  echo "CONJScan models not found in $MODELS_DIR." >&2
  echo "Install with: msf_data install CONJScan==2.1.0 -t $MODELS_DIR" >&2
  exit 1
fi

mkdir -p "$OUTDIR/proteins" "$OUTDIR/macsyfinder"
{
  echo "date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "macsyfinder: $(macsyfinder --version 2>&1 | awk '/MacSyFinder/{print $2; exit}')"
  echo "hmmer: $(hmmsearch -h | awk '/^# HMMER/{print $3; exit}')"
  echo "CONJScan: $(awk '/^vers:/{print $2}' "$MODELS_DIR/CONJScan/metadata.yml")"
  echo "models: CONJScan/Chromosome all"
  echo "replicon_topology: $TOPOLOGY"
  echo "cpu: $CPU"
  echo "protein_source: $([ "$USE_PANGENOME" = yes ] && echo pangenome.h5 || echo "pre-annotated (single-genome mode)")"
  echo "seed: not applicable (MacSyFinder is deterministic)"
} > "$OUTDIR/versions.txt"

# Single-genome mode (run_all.py --no-pangenome) has no pangenome to extract genes from:
# annotate_genomes.py has already written the proteins in this very layout. The mode decides,
# not whether a pangenome.h5 happens to be on disk -- a stale one from an earlier run in the
# same folder would otherwise be preferred, and its gene calls disagree with this run's table.
if [ "$USE_PANGENOME" = yes ] && [ -s "$PPG/pangenome.h5" ]; then
  ppanggolin fasta -p "$PPG/pangenome.h5" -o "$OUTDIR/proteins" --genes all -f \
    --log "$OUTDIR/ppanggolin_fasta.log"
  python "$ROOT/scripts/make_proteins.py" --genes "$OUTDIR/proteins/all_genes.fna" \
    --tables "$PPG/table" -o "$OUTDIR/proteins"
  rm "$OUTDIR/proteins/all_genes.fna"
elif ls "$OUTDIR"/proteins/by_contig/*/*.faa > /dev/null 2>&1; then
  echo "using the proteins already in $OUTDIR/proteins (single-genome mode)"
else
  echo "no usable proteins: $PPG/pangenome.h5 not used (use_pangenome=$USE_PANGENOME) and" >&2
  echo "no proteins in $OUTDIR/proteins" >&2
  exit 1
fi

rm -rf "${OUTDIR:?}/macsyfinder"
for faa in "$OUTDIR"/proteins/by_contig/*/*.faa; do
  genome=$(basename "$(dirname "$faa")")
  contig=$(basename "$faa" .faa)
  echo "MacSyFinder: $genome $contig"
  macsyfinder --db-type ordered_replicon --replicon-topology "$TOPOLOGY" \
    --sequence-db "$faa" --models-dir "$MODELS_DIR" \
    --models CONJScan/Chromosome all \
    -o "$OUTDIR/macsyfinder/$genome/$contig" -w "$CPU" --mute --force
done
echo "Conjugation detection finished: $OUTDIR"
