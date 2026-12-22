#!/usr/bin/env python
"""Single-genome mode: annotate with pyrodigal and write a PPanGGOLiN-shaped folder.

Marker mode (find_marker_regions.py) does not need a pangenome: it starts from the mobility
genes themselves. It does need PPanGGOLiN's *output*, and `ppanggolin all` cannot run on one
genome at all -- on a single genome it dies in the U-shaped plot step ("The number of
observations cannot be determined on an empty distance matrix") and on two it dies in
partitioning ("The gene family has not been associated to a partition"). In neither case is
table/ written, so nothing downstream has gene coordinates to work with.

This script produces the three things marker mode and its evidence steps actually read:

  table/<genome>.tsv   gene, contig, start, stop, strand, family, nb_copy_in_genome,
                       partition, *_neighbors, RGP -- the columns PPanGGOLiN writes.
                       find_marker_regions.py uses the coordinates and strand, plus family
                       to count in how many genomes an element occurs (trivially one here);
                       summarize_conjugation.py reads the RGP column, which stays empty.
  proteins/            <genome>.faa and by_contig/<genome>/<contig>.faa, the layout
                       make_proteins.py builds for MacSyFinder, so detect_conjugation.sh
                       can skip extracting genes from pangenome.h5.
  spots.tsv, regions_of_genomic_plasticity.tsv
                       empty, with headers: build_table.py reads them unconditionally and
                       region_spot_genomes() already falls back to 1 genome per spot.

partition is written as "cloud" for every gene. With one genome there is no frequency
across genomes to estimate, so no partition claim would be meaningful; "cloud" is the
honest default (accessory until shown otherwise) and nothing in marker mode branches on it.

pyrodigal is already an environment dependency (PPanGGOLiN brings it), and it is the same
gene caller PPanGGOLiN uses, so genes are called the same way in both modes.

Usage: annotate_genomes.py --fasta-list genomes.fasta.list -o <outdir> [--proteins <dir>]
"""
import argparse
import csv
from pathlib import Path

import pyrodigal
from Bio import SeqIO

from common import read_fasta_list, write_versions

TABLE_COLS = ["gene", "contig", "start", "stop", "strand", "family", "nb_copy_in_genome",
              "partition", "persistent_neighbors", "shell_neighbors", "cloud_neighbors", "RGP"]
# A bacterial genome under this many bp is treated as a draft/short input, where pyrodigal's
# self-training has too little sequence and its metagenomic models are the documented
# fallback (the same threshold Prodigal itself uses for -p meta).
MIN_TRAIN_BP = 20000


def annotate(contigs, meta=False, translation_table=11):
    """contig -> list of pyrodigal genes, using one model trained on the whole genome."""
    finder = pyrodigal.GeneFinder(meta=meta)
    if not meta:
        finder.train(*[str(s) for s in contigs.values()],
                     translation_table=translation_table)
    return {name: finder.find_genes(str(seq)) for name, seq in contigs.items()}


def gene_rows(genome, genes_by_contig):
    """PPanGGOLiN-shaped table rows; gene ids match its <genome>_CDS_<n> style."""
    rows, n = [], 0
    for contig, genes in genes_by_contig.items():
        for g in genes:
            n += 1
            gid = f"{genome}_CDS_{n:04d}"
            rows.append({"gene": gid, "contig": contig, "start": g.begin, "stop": g.end,
                         "strand": "+" if g.strand > 0 else "-", "family": gid,
                         "nb_copy_in_genome": 1, "partition": "cloud",
                         "persistent_neighbors": 0, "shell_neighbors": 0,
                         "cloud_neighbors": 0, "RGP": ""})
    return rows


def write_faa(path, records):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        for gene, aa in records:
            fh.write(f">{gene}\n")
            for i in range(0, len(aa), 60):
                fh.write(aa[i:i + 60] + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta-list", required=True, help="<genome>\\t<path> per line")
    ap.add_argument("-o", "--outdir", required=True, help="written in PPanGGOLiN's layout")
    ap.add_argument("--translation-table", type=int, default=11,
                    help="genetic code to call and translate genes with (default: 11); "
                         "pick_translation_table.py chooses it")
    ap.add_argument("--proteins", help="protein output folder (default: <outdir>/../conjugation"
                                       "/proteins, where detect_conjugation.sh looks)")
    args = ap.parse_args()

    out = Path(args.outdir)
    (out / "table").mkdir(parents=True, exist_ok=True)
    prot = Path(args.proteins) if args.proteins else out.parent / "conjugation" / "proteins"
    prot.mkdir(parents=True, exist_ok=True)

    genomes, _circular = read_fasta_list(args.fasta_list)
    n_genes = 0
    for genome, path in genomes.items():
        contigs = {r.id: r.seq for r in SeqIO.parse(path, "fasta")}
        total = sum(len(s) for s in contigs.values())
        meta = total < MIN_TRAIN_BP
        genes_by_contig = annotate(contigs, meta=meta,
                                   translation_table=args.translation_table)
        rows = gene_rows(genome, genes_by_contig)
        n_genes += len(rows)
        with open(out / "table" / f"{genome}.tsv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=TABLE_COLS, delimiter="\t")
            w.writeheader()
            w.writerows(rows)

        # proteins, in the layout make_proteins.py produces for MacSyFinder
        by_contig, i = {}, 0
        for contig, genes in genes_by_contig.items():
            for g in genes:
                i += 1
                by_contig.setdefault(contig, []).append(
                    (f"{genome}_CDS_{i:04d}",
                     g.translate(translation_table=args.translation_table).rstrip("*")))
        for contig, recs in by_contig.items():
            write_faa(prot / "by_contig" / genome / f"{contig}.faa", recs)
        write_faa(prot / f"{genome}.faa",
                  [r for recs in by_contig.values() for r in recs])
        print(f"{genome}: {len(rows)} genes on {len(contigs)} contig(s), "
              f"{total:,} bp, table {args.translation_table}"
              f"{' (metagenomic model: short input)' if meta else ''}", flush=True)

    # Empty spot/RGP tables: there is no pangenome, so there are no spots or RGPs, but
    # build_table.py reads both and expects the headers.
    with open(out / "spots.tsv", "w", newline="") as fh:
        csv.DictWriter(fh, fieldnames=["spot_id", "rgp_id"], delimiter="\t").writeheader()
    with open(out / "regions_of_genomic_plasticity.tsv", "w", newline="") as fh:
        csv.DictWriter(fh, fieldnames=["region", "genome", "contig", "start", "stop"],
                       delimiter="\t").writeheader()

    write_versions(out / "versions.txt", pyrodigal=pyrodigal.__version__,
                   mode="single-genome (no pangenome)", genomes=len(genomes), genes=n_genes,
                   note="gene calls only; no gene families, partitions, RGPs or spots")
    print(f"{len(genomes)} genome(s), {n_genes} genes -> {out}/table, {prot}/")


if __name__ == "__main__":
    main()
