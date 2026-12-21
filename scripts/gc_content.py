#!/usr/bin/env python
"""GC content of each region compared to its genome (milestone 2d).

The host background is the largest contig of the genome (the chromosome, in a
complete assembly): plasmids often differ in GC and would bias it, and a small
contig has too few windows for a z-score.

For each region:
  region_gc    GC fraction of the region (over A/C/G/T only)
  genome_gc    GC fraction of the largest contig (host background)
  gc_diff      region_gc - genome_gc
  gc_zscore    z-score of region_gc against all same-length windows of the
               largest contig (step --step bp; windows wrap around circular contigs).
               Strongly negative/positive = atypical composition, as expected
               for recently acquired elements.
  flank_up_gc, flank_down_gc
               GC fraction of the --flank bp (default 35 kb) directly upstream
               (before start) and downstream (after end) of the region. Flanks
               wrap around circular contigs and are truncated at linear contig ends.
  flank_gc     GC of both flanks together
  gc_diff_flank  region_gc - flank_gc (local contrast, independent of
               genome-wide GC variation)
"""
import argparse
from pathlib import Path

import numpy as np
from Bio import SeqIO

from common import parse_coordinates, read_fasta_list, read_tsv, write_tsv, write_versions


def counts(seq):
    arr = np.frombuffer(seq.upper().encode(), dtype=np.uint8)
    gc = (arr == ord("G")) | (arr == ord("C"))
    acgt = gc | (arr == ord("A")) | (arr == ord("T"))
    return gc.astype(np.int64), acgt.astype(np.int64)


def window_gc(gc, acgt, length, step, circular):
    """GC fraction of all windows of `length` bp, every `step` bp."""
    n = len(gc)
    if circular:
        gc = np.concatenate([gc, gc[:length]])
        acgt = np.concatenate([acgt, acgt[:length]])
        starts = np.arange(0, n, step)
    else:
        starts = np.arange(0, max(n - length, 0) + 1, step)
    cgc = np.concatenate([[0], np.cumsum(gc)])
    cat = np.concatenate([[0], np.cumsum(acgt)])
    g = cgc[starts + length] - cgc[starts]
    t = cat[starts + length] - cat[starts]
    ok = t > 0
    return g[ok] / t[ok]


def flank_gc(gc, acgt, start, end, flank, circular):
    """GC of `flank` bp before `start` and after `end` (1-based, inclusive).

    Returns (up_gc, down_gc, both_gc); None where a flank has no bases.
    """
    n = len(gc)
    up = np.arange(start - 1 - flank, start - 1)
    down = np.arange(end, end + flank)
    if circular:
        up, down = up % n, down % n
    else:
        up, down = up[up >= 0], down[down < n]

    def frac(idx):
        t = int(acgt[idx].sum())
        return int(gc[idx].sum()) / t if t else None

    both = np.concatenate([up, down])
    return frac(up), frac(down), frac(both)


GC_COLS = ["region_id", "region_gc", "genome_gc", "gc_diff", "gc_zscore", "flank_up_gc", "flank_down_gc", "flank_gc", "gc_diff_flank"]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--regions", required=True, help="regions/regions.tsv")
    ap.add_argument("--fasta-list", required=True)
    ap.add_argument("-o", "--outdir", required=True)
    ap.add_argument("--step", type=int, default=1000, help="window step in bp (default: 1000)")
    ap.add_argument("--flank", type=int, default=35000,
                    help="flank size up- and downstream of each region in bp (default: 35000)")
    args = ap.parse_args()

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    regions = read_tsv(args.regions)
    genomes, circular = read_fasta_list(args.fasta_list)

    rows = []
    for genome in sorted({r["genome"] for r in regions}):
        contigs = {rec.id: str(rec.seq) for rec in SeqIO.parse(genomes[genome], "fasta")}
        cnt = {c: counts(s) for c, s in contigs.items()}
        host = max(contigs, key=lambda c: len(contigs[c]))  # first largest on ties
        host_gc, host_acgt = cnt[host]
        genome_gc = int(host_gc.sum()) / int(host_acgt.sum())
        for r in (r for r in regions if r["genome"] == genome):
            gc, acgt = cnt[r["contig"]]
            segs = parse_coordinates(r["coordinates"])
            rg = sum(int(gc[s - 1:e].sum()) for s, e in segs)
            ra = sum(int(acgt[s - 1:e].sum()) for s, e in segs)
            region_gc = rg / ra
            up, down, both = flank_gc(gc, acgt, segs[0][0], segs[-1][1], args.flank,
                                      r["contig"] in circular)
            rnd = lambda x: round(x, 4) if x is not None else ""
            win = window_gc(host_gc, host_acgt, int(r["length"]), args.step, host in circular)
            sd = win.std()
            rows.append({
                "region_id": r["region_id"],
                "region_gc": round(region_gc, 4),
                "genome_gc": round(genome_gc, 4),
                "gc_diff": round(region_gc - genome_gc, 4),
                "gc_zscore": round((region_gc - win.mean()) / sd, 2) if sd > 0 else "",
                "flank_up_gc": rnd(up),
                "flank_down_gc": rnd(down),
                "flank_gc": rnd(both),
                "gc_diff_flank": rnd(region_gc - both) if both is not None else "",
            })

    write_tsv(out / "gc.tsv", rows, list(rows[0]) if rows else GC_COLS)
    write_versions(out / "versions.txt", numpy=np.__version__, background="largest contig",
                   window_step=args.step,
                   flank_bp=args.flank, seed="not applicable (deterministic)")
    print(f"GC computed for {len(rows)} regions -> {out / 'gc.tsv'}")


if __name__ == "__main__":
    main()
