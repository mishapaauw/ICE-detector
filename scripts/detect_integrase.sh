#!/usr/bin/env bash
# Search integrase / recombinase Pfam profiles in all proteins of each genome.
# Uses the per-genome protein FASTA made by detect_conjugation.sh (PPanGGOLiN gene IDs).
# Cutoff: Pfam's curated *sequence* gathering threshold, applied by
# filter_integrase_hits.py to a permissive search (-E 10). The per-domain gathering
# threshold that --cut_ga also enforces is deliberately not applied: it rejects diverged
# recombinases whose match is spread over the profile instead of concentrated in one
# domain (e.g. the integrase of the AICE SLP1). See filter_integrase_hits.py.
# Usage: detect_integrase.sh <proteins_dir> <outdir> [cpu] [integrase.hmm]
set -euo pipefail

PROT=$1
OUTDIR=$2
CPU=${3:-4}
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
HMM=${4:-$ROOT/db/pfam/integrase.hmm}

if [ ! -s "$HMM" ]; then
  echo "Pfam integrase HMMs not found: $HMM. Run: python scripts/download_pfam_hmms.py -o db/pfam" >&2
  exit 1
fi
ls "$PROT"/*.faa > /dev/null 2>&1 || { echo "No protein FASTA (*.faa) in $PROT" >&2; exit 1; }

mkdir -p "$OUTDIR/hmmsearch/raw"
{
  echo "date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "hmmer: $(hmmsearch -h | awk '/^# HMMER/{print $3; exit}')"
  echo "integrase_hmm: $HMM ($(grep -c '^HMMER3' "$HMM") profiles)"
  echo "pfam: $(head -1 "$(dirname "$HMM")/manifest.tsv" 2>/dev/null | sed 's/^# //')"
  echo "cutoff: -E 10, then filter_integrase_hits.py (Pfam sequence GA, no per-domain GA)"
  echo "cpu: $CPU"
  echo "seed: hmmsearch default (--seed 42)"
} > "$OUTDIR/versions.txt"

# The raw search goes under hmmsearch/raw/, which the consumers' *.domtbl glob does not
# reach; hmmsearch/<genome>.domtbl is the filtered table they read.
for faa in "$PROT"/*.faa; do
  genome=$(basename "$faa" .faa)
  echo "hmmsearch: $genome"
  hmmsearch -E 10 --cpu "$CPU" --seed 42 --noali \
    --domtblout "$OUTDIR/hmmsearch/raw/$genome.domtbl" -o /dev/null "$HMM" "$faa"
  python "$ROOT/scripts/filter_integrase_hits.py" \
    --domtbl "$OUTDIR/hmmsearch/raw/$genome.domtbl" --hmm "$HMM" \
    -o "$OUTDIR/hmmsearch/$genome.domtbl"
done
echo "Integrase search finished: $OUTDIR"
