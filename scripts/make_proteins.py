#!/usr/bin/env python
"""Translate PPanGGOLiN gene sequences into protein FASTA files.

Writes <outdir>/<genome>.faa (all contigs; used by hmmsearch) and
<outdir>/by_contig/<genome>/<contig>.faa (one file per contig). MacSyFinder's
ordered_replicon mode treats one file as one replicon, so it runs per contig:
otherwise a system could span two contigs, and a circular topology would join
the last contig to the first.
Proteins are written in genomic order (sorted by contig, then start in
table/<genome>.tsv) with PPanGGOLiN gene IDs.
Translation uses NCBI table 11; the first codon is always written as M and the
trailing stop is removed. Internal stops (rare; fragmented genes) become X.
"""
import argparse
import csv
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq


def translate(nt):
    aa = str(Seq(nt).translate(table=11))
    aa = aa.rstrip("*")
    return ("M" + aa[1:]).replace("*", "X") if aa else aa


def write_faa(path, records):
    with open(path, "w") as fh:
        for gene, aa in records:
            fh.write(f">{gene}\n")
            for i in range(0, len(aa), 60):
                fh.write(aa[i:i + 60] + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genes", required=True, help="all_genes.fna from `ppanggolin fasta --genes all`")
    ap.add_argument("--tables", required=True, help="PPanGGOLiN table/ folder (one TSV per genome)")
    ap.add_argument("-o", "--outdir", required=True)
    args = ap.parse_args()

    seqs = {rec.id: str(rec.seq) for rec in SeqIO.parse(args.genes, "fasta")}
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    for table in sorted(Path(args.tables).glob("*.tsv")):
        with open(table) as fh:
            genes = sorted(csv.DictReader(fh, delimiter="\t"),
                           key=lambda g: (g["contig"], int(g["start"])))
        by_contig = {}
        for g in genes:
            if g["gene"] not in seqs:
                continue  # non-CDS features (e.g. RNA genes)
            by_contig.setdefault(g["contig"], []).append((g["gene"], translate(seqs[g["gene"]])))
        write_faa(out / f"{table.stem}.faa", [r for recs in by_contig.values() for r in recs])
        cdir = out / "by_contig" / table.stem
        cdir.mkdir(parents=True, exist_ok=True)
        for contig, recs in by_contig.items():
            write_faa(cdir / f"{contig}.faa", recs)
        print(f"{table.stem}: {sum(map(len, by_contig.values()))} proteins "
              f"on {len(by_contig)} contigs")


if __name__ == "__main__":
    main()
