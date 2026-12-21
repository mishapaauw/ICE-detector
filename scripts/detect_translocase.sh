#!/usr/bin/env bash
# Search FtsK/SpoIIIE-family DNA translocase profiles (TraB of AICEs, TraE of Mollicute
# ICEs) in all proteins of each genome. Separate from detect_integrase.sh because this
# search must report hits BELOW Pfam's gathering threshold: TraE of Mycoplasma ICEs scores
# 20-22 bits against PF01580 (GA = 24). summarize_translocase.py applies the score rules.
# Usage: detect_translocase.sh <proteins_dir> <outdir> [cpu] [translocase.hmm] [evalue]
set -euo pipefail

PROT=$1
OUTDIR=$2
CPU=${3:-4}
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
HMM=${4:-$ROOT/db/pfam/translocase.hmm}
EVALUE=${5:-1e-3}

if [ ! -s "$HMM" ]; then
  echo "FtsK/translocase HMMs not found: $HMM. Run: python scripts/download_pfam_hmms.py -o db/pfam" >&2
  exit 1
fi
ls "$PROT"/*.faa > /dev/null 2>&1 || { echo "No protein FASTA (*.faa) in $PROT" >&2; exit 1; }

mkdir -p "$OUTDIR/hmmsearch"
{
  echo "date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "hmmer: $(hmmsearch -h | awk '/^# HMMER/{print $3; exit}')"
  echo "translocase_hmm: $HMM ($(grep -c '^HMMER3' "$HMM") profiles)"
  echo "cutoff: -E $EVALUE (below the Pfam gathering threshold on purpose; score rules are"
  echo "        applied by summarize_translocase.py)"
  echo "cpu: $CPU"
  echo "seed: 42"
} > "$OUTDIR/versions.txt"

for faa in "$PROT"/*.faa; do
  genome=$(basename "$faa" .faa)
  echo "hmmsearch (translocase): $genome"
  hmmsearch -E "$EVALUE" --cpu "$CPU" --seed 42 --noali \
    --domtblout "$OUTDIR/hmmsearch/$genome.domtbl" -o /dev/null "$HMM" "$faa"
done
echo "Translocase search finished: $OUTDIR"
