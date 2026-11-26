#!/usr/bin/env python
"""Build a PPanGGOLiN fasta list from a folder of genome assemblies.

Output is tab-separated: genome_name, absolute_path[, circular contig names...].
Genome name = file name without extension. Fails if a contig name occurs in
more than one genome, because PPanGGOLiN needs unique contig names.

All contigs of every genome are used; the list points to the input files,
which are only read. --report writes one row per contig (length, rank by size,
fraction of the assembly).
"""
import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

FASTA_EXT = {".fasta", ".fa", ".fna", ".fas"}


def contig_names(path):
    with open(path) as handle:
        return [line[1:].split()[0] for line in handle if line.startswith(">")]


def contig_lengths(path):
    """[(name, length)] in file order."""
    records = []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                records.append([line[1:].split()[0], 0])
            elif records:
                records[-1][1] += len(line.strip())
    return [tuple(r) for r in records]


def contig_report(input_dir):
    """One row per contig: genome, input file, contig, length, rank (1 = largest),
    fraction of the assembly. Warns when the largest contig is < 50% of the
    assembly (draft genome?)."""
    report = []
    for path in genome_files(input_dir):
        records = contig_lengths(path)
        if not records:
            sys.exit(f"No sequences in {path}")
        total = sum(l for _, l in records)
        ranked = sorted(records, key=lambda r: -r[1])  # stable: ties keep file order
        rank = {name: i + 1 for i, (name, _) in enumerate(ranked)}
        if ranked[0][1] < 0.5 * total:
            print(f"WARNING: {path.stem}: largest contig {ranked[0][0]} is only "
                  f"{ranked[0][1] / total:.0%} of the assembly; is this a draft genome? "
                  "Elements may be split over contigs.", file=sys.stderr)
        for name, length in records:
            report.append({"genome": path.stem, "input_file": str(path.resolve()),
                           "contig": name, "length": length, "rank": rank[name],
                           "assembly_fraction": round(length / total, 4)})
    return report


def genome_files(input_dir):
    genomes = sorted(p for p in Path(input_dir).iterdir() if p.suffix in FASTA_EXT)
    if not genomes:
        sys.exit(f"No FASTA files ({', '.join(sorted(FASTA_EXT))}) found in {input_dir}")
    return genomes


def build_list(input_dir, circular=True):
    genomes = genome_files(input_dir)
    rows, seen = [], defaultdict(list)
    for path in genomes:
        contigs = contig_names(path)
        for c in contigs:
            seen[c].append(path.stem)
        row = [path.stem, str(path.resolve())]
        if circular:
            row += contigs
        rows.append(row)

    dups = {c: g for c, g in seen.items() if len(g) > 1}
    if dups:
        lines = "\n".join(f"  {c}: {', '.join(g)}" for c, g in sorted(dups.items()))
        sys.exit(f"Contig names must be unique across genomes (PPanGGOLiN needs this; "
                 f"NCBI accessions always are). Rename them in the input. Duplicates:\n{lines}")
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("input_dir", help="folder with one FASTA per genome")
    ap.add_argument("-o", "--output", required=True, help="output fasta list (TSV)")
    ap.add_argument("--linear", action="store_true",
                    help="do not mark contigs as circular (default: all circular)")
    ap.add_argument("--report", help="TSV with one row per contig (lengths, rank)")
    args = ap.parse_args()

    rows = build_list(args.input_dir, circular=not args.linear)  # fails on duplicate names
    if args.report:
        report = contig_report(args.input_dir)
        Path(args.report).parent.mkdir(parents=True, exist_ok=True)
        with open(args.report, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(report[0]), delimiter="\t")
            w.writeheader()
            w.writerows(report)
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w") as out:
        for row in rows:
            out.write("\t".join(row) + "\n")
    print(f"Wrote {len(rows)} genomes to {args.output}")


if __name__ == "__main__":
    main()
