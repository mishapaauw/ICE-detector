#!/usr/bin/env python3
"""Choose the genetic code to annotate each genome with, from coding density alone.

Prodigal, pyrodigal and PPanGGOLiN all default to translation table 11, which is right for
most bacteria and wrong for Mollicutes and a few other lineages that read UGA as tryptophan
rather than as a stop. Annotating those with table 11 truncates a gene at every in-frame
UGA: on Mycoplasma agalactiae it yields 1,728 genes of median 101 aa at 68.7% coding
density, against 831 of median 301 aa at 88.9% with table 4. Half-length proteins score
below the HMM thresholds ICE-detector relies on, so mobility genes are missed or called
degenerate.

Coding density separates the two cases without anything being known about the organism: a
correctly annotated bacterial genome is ~85-90% coding, and a genome annotated with the
wrong code falls well below that. So: annotate with 11, and only if the density is under the
threshold try the fallback table and keep it when it does better. A genome that is simply
unusual - draft, repeat-rich, phage-heavy - fails the threshold too, but then table 4 does
not improve it either and table 11 is kept, so the check costs such a genome nothing but
time.

The densities here are an estimate used to pick the table; the annotation itself is done
afterwards by PPanGGOLiN or annotate_genomes.py with the table chosen here.
"""
import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

import pyrodigal
from Bio import SeqIO

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import read_fasta_list, write_versions

COLS = ["genome", "n_contigs", "total_bp", "density_default", "density_fallback",
        "chosen_table", "reason"]
# Same short-input threshold as annotate_genomes.py: below this pyrodigal has too little
# sequence to train on, and a density from its metagenomic models says nothing about the
# genetic code, so such genomes keep the default table.
MIN_TRAIN_BP = 20000


def coding_density(contigs, table):
    """Fraction of the genome covered by predicted genes, with this translation table.

    Overlapping genes are counted twice, so this is a relative measure rather than a true
    coding fraction - which is all it needs to be, since it is only ever compared between
    two tables on the same genome.
    """
    finder = pyrodigal.GeneFinder()
    finder.train(*contigs, translation_table=table)
    coding = sum(g.end - g.begin + 1 for c in contigs for g in finder.find_genes(c))
    return coding / sum(len(c) for c in contigs)


def choose_table(density_default, density_fallback, threshold):
    """(table, reason) from the two densities; density_fallback is None when not measured."""
    if density_default >= threshold:
        return "default", f"density {density_default:.1%} >= {threshold:.0%}"
    if density_fallback is None:
        return "default", f"density {density_default:.1%} < {threshold:.0%}, not measured"
    if density_fallback > density_default:
        return "fallback", (f"density {density_default:.1%} < {threshold:.0%}, fallback "
                            f"better ({density_fallback:.1%})")
    return "default", (f"density {density_default:.1%} < {threshold:.0%}, fallback no better "
                       f"({density_fallback:.1%})")


def majority_table(tables):
    """The table most genomes chose; ties go to the lower number, for reproducibility."""
    counts = Counter(tables)
    return min(counts, key=lambda t: (-counts[t], t))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta-list", required=True, help="<genome>\\t<path> per line")
    ap.add_argument("-o", "--outdir", required=True)
    ap.add_argument("--density-threshold", type=float, default=0.80,
                    help="try the fallback table below this coding density (default: 0.80)")
    ap.add_argument("--default-table", type=int, default=11,
                    help="table to annotate with first (default: 11)")
    ap.add_argument("--fallback-table", type=int, default=4,
                    help="table to try when the density is low (default: 4, Mollicute)")
    ap.add_argument("--translation-table", type=int,
                    help="force this table for every genome and skip the density check")
    args = ap.parse_args()

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    genomes, _circular = read_fasta_list(args.fasta_list)

    rows = []
    for genome, path in genomes.items():
        contigs = [str(r.seq) for r in SeqIO.parse(path, "fasta")]
        total = sum(len(c) for c in contigs)
        row = {"genome": genome, "n_contigs": len(contigs), "total_bp": total,
               "density_default": "", "density_fallback": "", "chosen_table": "",
               "reason": ""}
        if args.translation_table:
            row["chosen_table"] = args.translation_table
            row["reason"] = "forced by --translation-table"
        elif total < MIN_TRAIN_BP:
            row["chosen_table"] = args.default_table
            row["reason"] = f"{total:,} bp < {MIN_TRAIN_BP:,}, too short to train on"
        else:
            d_default = coding_density(contigs, args.default_table)
            d_fallback = (coding_density(contigs, args.fallback_table)
                          if d_default < args.density_threshold else None)
            which, reason = choose_table(d_default, d_fallback, args.density_threshold)
            row["density_default"] = f"{d_default:.4f}"
            row["density_fallback"] = "" if d_fallback is None else f"{d_fallback:.4f}"
            row["chosen_table"] = (args.default_table if which == "default"
                                   else args.fallback_table)
            row["reason"] = reason
        rows.append(row)
        print(f"{genome}: table {row['chosen_table']} ({row['reason']})", flush=True)

    with open(out / "translation_table.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    chosen = [int(r["chosen_table"]) for r in rows]
    table = majority_table(chosen)
    if len(set(chosen)) > 1:
        counts = sorted(Counter(chosen).items())
        print(f"[pick_translation_table] WARNING: genomes in this run disagree on the "
              f"genetic code ({', '.join(f'{n} genome(s) want table {t}' for t, n in counts)}"
              f"). PPanGGOLiN annotates a whole run with one table, so table {table} is used "
              f"for all of them; the per-genome verdicts are in translation_table.tsv. "
              f"Genomes of different genetic codes do not belong in one pangenome.",
              flush=True)

    (out / "chosen_table.txt").write_text(f"{table}\n")
    write_versions(out / "versions.txt", pyrodigal=pyrodigal.__version__,
                   density_threshold=args.density_threshold,
                   default_table=args.default_table, fallback_table=args.fallback_table,
                   forced_table=args.translation_table or "none",
                   chosen_table=table, n_genomes=len(rows))
    print(f"[pick_translation_table] table {table} for {len(rows)} genome(s) "
          f"-> {out / 'translation_table.tsv'}")


if __name__ == "__main__":
    main()
