#!/usr/bin/env python
"""Trim a region back to its attachment site, using the edge that is already right.

Integration duplicates a short sequence, so a real element carries the same ~18-20 bp at
both ends (attL and attR). A region is often much wider than the element on ONE side while
the other side is right: the benchmark's ICE-GI6 region ends 1 bp from the published end
and starts 140,387 bp before the published start.

So: read the short repeat at the trusted edge, look for a second copy inside the region,
and pull the far edge in to it. Three rules keep that safe:

  - it can only make a region smaller, never larger;
  - the trusted edge must have an integrase within --integrase-dist (500 bp), because an
    integrase sits beside the att site. On the benchmark's over-wide candidates this is
    what separates the one case the search gets exactly right (ICE-GI6: integrase 240 bp
    away, trimmed edge +0 bp from the published start) from the three it gets wrong
    (no integrase at all; 5,514 bp; 28,306 bp away, implied edges off by -2.7 kb,
    +27.7 kb and -12.9 kb);
  - the trimmed region must keep a T4SS or relaxase gene, so the element is trimmed and
    not cut away.

The gate rests on four observed cases, so it is deliberately conservative: a region is
left alone unless everything lines up. Most regions are not touched, because the second
att copy usually is not findable at all. Where a DR pair IS findable by direct_repeats.py,
our edges already agree with ICEberg's to 10-30 bp, which is why this step only looks at
regions whose att search needs the asymmetric, anchored form.

Inputs:  --regions and --region-genes (after split_regions.py), --fasta-list, --integrase
         the whole-genome hmmsearch folder, --macsyfinder the MacSyFinder output (for the
         module check).
Outputs: regions.tsv and region_genes.tsv in --outdir (input format plus the att columns),
         refine_log.tsv (one row per region examined, with the reason), versions.txt.
         The region FASTA of a trimmed region is rewritten in place.
"""
import argparse
from pathlib import Path

from Bio import SeqIO

from common import read_fasta_list, read_tsv, write_tsv, write_versions
from direct_repeats import dr_copies, low_complexity, maximal_matches
from extract_regions import REGION_COLS, GENE_COLS, mobility_genes, INTEGRASE_LABELS

REFINE_COLS = ["att_trimmed", "att_seq", "att_len", "att_trim_left", "att_trim_right"]
MODULE_LABELS = {"T4SS"}            # plus any relaxase family (MOB*)
LOG_COLS = ["region_id", "contig", "start", "end", "anchor", "integrase_dist", "att_len",
            "att_seq", "new_start", "new_end", "trimmed_bp", "trimmed", "reason"]


def has_module(genes, lo, hi, labels_of):
    """Does [lo, hi] still contain a T4SS or relaxase gene?"""
    for g in genes:
        if lo <= int(g["start"]) <= hi:
            labels = labels_of(g["gene"])
            if labels & MODULE_LABELS or any(l.startswith("MOB") for l in labels):
                return True
    return False


def nearest_integrase(position, integrases, contig):
    dists = [min(abs(position - lo), abs(position - hi))
             for c, lo, hi in integrases if c == contig]
    return min(dists) if dists else None


def att_partner(contigs, contig, lo, hi, anchor, window, min_len, max_copies, tol):
    """The att at the anchor and its copy inside the region: (len, seq, pos, partner).

    The window is taken from the contig, not from the region, because the att at a correct
    edge can start just outside it (ICE-GI6's attR starts 1 bp past the region end).
    """
    seq = contigs[contig]
    seqs = list(contigs.values())
    w_lo = max(0, anchor - window - 1)
    win = seq[w_lo:anchor + window]
    region = seq[lo - 1:hi]
    best = None
    for mlen, i, j in maximal_matches(win, region, min_len):
        pos = w_lo + i + 1                              # 1-based position of this copy
        partner = lo + j
        if abs(pos - partner) < max(window, mlen):      # the window matching itself
            continue
        if not pos - tol <= anchor <= pos + mlen + tol:  # the copy must sit at the anchor
            continue
        s = win[i:i + mlen]
        if low_complexity(s):
            continue
        exact, trimmed = dr_copies(s, seqs)
        if exact > max_copies or trimmed > max_copies + 1:
            continue
        if best is None or mlen > best[0]:
            best = (mlen, s, pos, partner)
    return best


def refine(region, genes, contigs, integrases, labels_of, args):
    """Trim one region to its att site. Returns (new_region, log rows)."""
    contig, lo, hi = region["contig"], int(region["start"]), int(region["end"])
    plain = {**region, **{c: "" for c in REFINE_COLS}, "att_trimmed": False}
    simple = ".." in region.get("coordinates", "") and "," not in region.get("coordinates", "")
    if not simple:
        return plain, []
    logs = []
    for anchor_name, anchor in (("end", hi), ("start", lo)):
        dist = nearest_integrase(anchor, integrases, contig)
        if dist is None or dist > args.integrase_dist:
            logs.append({"region_id": region["region_id"], "contig": contig, "start": lo,
                         "end": hi, "anchor": anchor_name,
                         "integrase_dist": dist if dist is not None else "",
                         "trimmed": False,
                         "reason": f"no integrase within {args.integrase_dist} bp"})
            continue
        found = att_partner(contigs, contig, lo, hi, anchor, args.att_window,
                            args.att_min_len, args.max_copies, args.att_tol)
        row = {"region_id": region["region_id"], "contig": contig, "start": lo, "end": hi,
               "anchor": anchor_name, "integrase_dist": dist, "trimmed": False}
        if not found:
            logs.append({**row, "reason": "no second copy of the att inside the region"})
            continue
        mlen, s, _, partner = found
        new_lo, new_hi = (partner, hi) if anchor_name == "end" else (lo, partner + mlen - 1)
        row.update({"att_len": mlen, "att_seq": s, "new_start": new_lo, "new_end": new_hi})
        if not (lo <= new_lo and new_hi <= hi) or (new_lo, new_hi) == (lo, hi):
            logs.append({**row, "reason": "would not shrink the region"})
            continue
        if new_hi - new_lo + 1 < args.min_length:
            logs.append({**row, "reason": f"shorter than --min-length ({args.min_length})"})
            continue
        if not has_module(genes, new_lo, new_hi, labels_of):
            logs.append({**row, "reason": "no T4SS or relaxase left after trimming"})
            continue
        trimmed_bp = (new_lo - lo) + (hi - new_hi)
        logs.append({**row, "trimmed_bp": trimmed_bp, "trimmed": True,
                     "reason": "trimmed to the att copy"})
        kept = [g for g in genes if new_lo <= int(g["start"]) <= new_hi]
        new = {**region,
               "start": new_lo, "end": new_hi, "length": new_hi - new_lo + 1,
               "coordinates": f"{new_lo}..{new_hi}", "n_orfs": len(kept),
               "att_trimmed": True, "att_seq": s, "att_len": mlen,
               "att_trim_left": new_lo - lo, "att_trim_right": hi - new_hi}
        return new, logs
    return plain, logs


def rewrite_fasta(fasta_dir, region, old_lo):
    """Rewrite a trimmed region's FASTA by slicing the old one."""
    path = Path(fasta_dir) / f"{region['region_id']}.fasta"
    if not path.is_file():
        return
    lines = path.read_text().splitlines()
    seq = "".join(l.strip() for l in lines[1:] if not l.startswith(">"))
    lo, hi = int(region["start"]), int(region["end"])
    piece = seq[lo - old_lo:hi - old_lo + 1]
    body = "\n".join(piece[i:i + 60] for i in range(0, len(piece), 60))
    path.write_text(f">{region['region_id']} {region['contig']}:{lo}-{hi}\n{body}\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--regions", required=True)
    ap.add_argument("--region-genes", required=True)
    ap.add_argument("--fasta-list", required=True)
    ap.add_argument("--integrase", required=True, help="integrase/hmmsearch folder")
    ap.add_argument("--macsyfinder", required=True, help="MacSyFinder output (module check)")
    ap.add_argument("-o", "--outdir", required=True)
    ap.add_argument("--fasta-dir", help="region FASTA folder (default: <regions>/../fasta)")
    ap.add_argument("--integrase-dist", type=int, default=500,
                    help="an integrase this close to an edge makes it the trusted edge "
                         "(default: 500)")
    ap.add_argument("--att-min-len", type=int, default=15,
                    help="shortest repeat accepted as an att site (default: 15)")
    ap.add_argument("--att-window", type=int, default=60,
                    help="bp either side of the edge searched for the att (default: 60)")
    ap.add_argument("--att-tol", type=int, default=60,
                    help="how far the att copy may sit from the edge (default: 60)")
    ap.add_argument("--max-copies", type=int, default=2,
                    help="an att may occur at most this often in the genome (default: 2)")
    ap.add_argument("--min-length", type=int, default=5000,
                    help="never trim a region below this length (default: 5000)")
    args = ap.parse_args()

    regions = read_tsv(args.regions)
    genes = read_tsv(args.region_genes)
    genome_fasta, _ = read_fasta_list(args.fasta_list)

    per_region = {}
    for g in genes:
        per_region.setdefault(g["region_id"], []).append(g)

    mob_int = mobility_genes(integrase_dir=args.integrase)
    mob_msf = mobility_genes(msf_dir=args.macsyfinder)
    region_genome = {r["region_id"]: r["genome"] for r in regions}
    integrases = {}
    for rid, rgenes in per_region.items():
        genome = region_genome.get(rid, "")
        for g in rgenes:
            if INTEGRASE_LABELS & mob_int.get(genome, {}).get(g["gene"], set()):
                integrases.setdefault(genome, []).append(
                    (g["contig"], int(g["start"]), int(g["stop"])))

    out_regions, out_genes, log = [], [], []
    contigs, loaded = {}, None
    n_trimmed, bp_trimmed = 0, 0
    fasta_dir = args.fasta_dir or Path(args.regions).parent / "fasta"
    for r in regions:
        rgenes = per_region.get(r["region_id"], [])
        genome = r["genome"]
        if loaded != genome:
            contigs = {rec.id: str(rec.seq).upper()
                       for rec in SeqIO.parse(genome_fasta[genome], "fasta")}
            loaded = genome
        labels_of = lambda gene, g=genome: mob_msf.get(g, {}).get(gene, set())
        old_lo = int(r["start"])
        new, logs = refine(r, rgenes, contigs, integrases.get(genome, []), labels_of, args)
        log.extend(logs)
        if new.get("att_trimmed"):
            n_trimmed += 1
            bp_trimmed += int(new["att_trim_left"]) + int(new["att_trim_right"])
            rewrite_fasta(fasta_dir, new, old_lo)
            lo, hi = int(new["start"]), int(new["end"])
            rgenes = [g for g in rgenes if lo <= int(g["start"]) <= hi]
        out_regions.append(new)
        out_genes.extend(rgenes)

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    cols = (list(regions[0].keys()) if regions else REGION_COLS)
    cols = cols + [c for c in REFINE_COLS if c not in cols]
    write_tsv(out / "regions.tsv", out_regions, cols)
    write_tsv(out / "region_genes.tsv", out_genes,
              list(genes[0].keys()) if genes else GENE_COLS)
    write_tsv(out / "refine_log.tsv", log, LOG_COLS)
    write_versions(out / "versions.txt", integrase_dist=args.integrase_dist,
                   att_min_len=args.att_min_len, att_window=args.att_window,
                   att_tol=args.att_tol, max_copies=args.max_copies,
                   min_length=args.min_length,
                   rule="trim to a second att copy, from an edge that has an integrase "
                        "within --integrase-dist; shrink only; keep a T4SS or relaxase")
    print(f"{len(regions)} regions: {n_trimmed} trimmed to an att site "
          f"({bp_trimmed:,} bp removed) -> {out / 'regions.tsv'}")


if __name__ == "__main__":
    main()
