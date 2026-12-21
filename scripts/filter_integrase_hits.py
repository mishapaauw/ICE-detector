#!/usr/bin/env python
"""Keep Pfam's sequence gathering threshold for integrase hits, drop the per-domain one.

hmmsearch --cut_ga reports a protein only when its full-sequence score clears the family's
sequence GA *and* at least one single domain clears the domain GA (the two numbers on the
profile's GA line). The second test exists to stop a long protein from qualifying by
summing many weak, scattered matches until the total looks respectable.

It also rejects genuinely diverged members whose match is spread over the profile rather
than concentrated in one block. The integrase of the AICE SLP1 is one: 455 aa, PF00589 at
E = 1.9e-09, full-sequence score 27.7 against a sequence GA of 27.1, but its best domain
scores 24.8 against a domain GA of 27.1, so --cut_ga does not report it at all.

This script therefore runs on a permissive search (hmmsearch -E 10) and keeps every hit
whose *sequence* score reaches the family's sequence GA, whatever its domain scores. Pfam's
curated number is still the threshold; only the second, stricter test is dropped.

Measured over the 260 benchmark proteomes, this adds 69 proteins to 3,582 (+1.9%) in 51 of
260 genomes. They are 469 aa in the median (min 79, max 789; not one over 1000 aa, so the
accumulation artefact the domain test guards against does not show up) and fall short of
the domain GA by a median of 2.1 bits. 58 are Tyr and 11 Ser recombinases.

The filtered table keeps the --domtblout format, so every consumer of <genome>.domtbl
(summarize_integrase.py, extract_regions.py, find_marker_regions.py, split_regions.py,
refine_edges.py) reads one table that has already had the threshold applied. The raw search
is kept alongside, under raw/, for auditing; it is not in the *.domtbl glob those consumers
use.

Usage: filter_integrase_hits.py --domtbl <raw.domtbl> --hmm <integrase.hmm> -o <out.domtbl>
"""
import argparse
from pathlib import Path


def sequence_cutoffs(hmm_path):
    """accession (no version) -> Pfam sequence gathering threshold.

    The GA line carries two numbers, "GA <sequence> <domain>;"; only the first is used here.
    """
    acc, ga = None, {}
    for line in Path(hmm_path).read_text().splitlines():
        if line.startswith("ACC "):
            acc = line.split()[1].split(".")[0]
        elif line.startswith("GA ") and acc:
            ga[acc] = float(line.split()[1])
    if not ga:
        raise SystemExit(f"no GA cutoffs found in {hmm_path}")
    return ga


def filter_domtbl(lines, ga):
    """Rows whose full-sequence score reaches the profile's sequence GA, comments kept."""
    out = []
    for line in lines:
        if line.startswith("#") or not line.strip():
            out.append(line)
            continue
        f = line.split()
        accession = f[4].split(".")[0]          # query accession, e.g. PF00589.28
        seq_score = float(f[7])                 # full-sequence score
        if seq_score >= ga.get(accession, float("inf")):
            out.append(line)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--domtbl", required=True, help="raw --domtblout file (permissive search)")
    ap.add_argument("--hmm", required=True, help="the HMM file the search used (for the GA line)")
    ap.add_argument("-o", "--out", required=True)
    args = ap.parse_args()

    ga = sequence_cutoffs(args.hmm)
    lines = Path(args.domtbl).read_text().splitlines(keepends=True)
    kept = filter_domtbl(lines, ga)
    Path(args.out).write_text("".join(kept))
    n_in = sum(1 for line in lines if not line.startswith("#") and line.strip())
    n_out = sum(1 for line in kept if not line.startswith("#") and line.strip())
    print(f"{Path(args.domtbl).name}: {n_in} rows -> {n_out} at or above the sequence GA")


if __name__ == "__main__":
    main()
