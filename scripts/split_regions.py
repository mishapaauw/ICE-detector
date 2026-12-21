#!/usr/bin/env python
"""Split a spot region that covers a tandem array of elements into one region per element.

A pangenome spot is one locus, so a run of elements integrated next to each other becomes
a single enormous region: in Bordetella petrii one 569 kb RGP covers ICE-GI1, ICE-GI2 and
ICE-GI3, and no candidate then corresponds to any of them. Each element of such an array
has its own integration site, its own integrase and its own mobility module, and those
signals are already computed by the rest of the pipeline.

Trigger (a region is only considered when all hold):
  - it contains at least --min-cores (2) marker-mode cores that carry a mobility marker of
    their own (conj, relaxase or oriT) and do not overlap each other,
  - it is at least --min-length (50 kb) long, and
  - its coordinates are one segment (a region wrapping the origin is left alone).

Cut points are integration sites, never arbitrary midpoints, and come from two rules:

  trna  an internal tRNA or tmRNA with an integrase within --integrase-dist (10 kb).
        Marker cores say *that* a region is an array; the tRNA says *where* a join is.
        The two are not interchangeable: in B. petrii the GI1|GI2 junction lies inside a
        marker core, so cutting between cores would have missed it, while the midpoint of
        the gap between cores would have cut ICE-GI1 in half.

  att   the attachment site, found from a tRNA cut and then followed. Tandem elements
        share the att at their junction -- ICEberg's GI2 ends at 1,493,558 and GI3 starts
        at 1,493,541, an overlap of exactly one att -- so only one copy sits there and the
        pair search of direct_repeats.py structurally cannot find it. Instead: take the
        longest exact repeat (>= --att-min-len) that spans a tRNA cut and recurs in the
        region (in B. petrii an 18-mer whose second copy is ICE-GI1's published start, to
        the base), then scan the region for copies with up to --att-max-mismatch
        mismatches. Successive integration into one site family is why arrays form, so the
        junctions are near-copies: 4 copies genome-wide, 3 in the region, each on a
        published boundary. Searching for repeat families without that anchor is hopeless
        -- the same region holds 21,758 duplicated 18-mers.

Both rules require an integrase near the cut, which is what makes a repeat copy an
integration site rather than any repeat. A child that ends up without a mobility module of
its own simply fails build_table's mobility filter and never becomes a candidate, which is
what keeps an island from being reported as evidence-free pieces. Requiring a
module-bearing core on *each* side of a cut was tried and rejected: it also blocks the cut
at ICE-GI6's published end, where the element is followed by 211 kb with no module.

Children replace their parent: each gets region_id <parent>_S1, _S2 ..., the parent's
rgp_ids, and split_from / split_by / split_parent_start / split_parent_end so the original
extent stays visible. Regions that are not split keep their row unchanged, with empty
split columns.

Inputs:  --regions and --region-genes from extract_regions.py, --cores from
         find_marker_regions.py (its core_start/core_end/marker_types), --trnas from
         predict_trnas.py, --integrase the whole-genome hmmsearch folder, --fasta-list the
         genome FASTAs (for the att search).
Outputs: regions.tsv and region_genes.tsv in --outdir (the input format plus the split
         columns), split_log.tsv (one row per candidate cut, used or not, with the
         reason), versions.txt.
"""
import argparse
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import reverse_complement

from common import read_fasta_list, read_tsv, write_tsv, write_versions
from direct_repeats import low_complexity, maximal_matches
from extract_regions import REGION_COLS, GENE_COLS, mobility_genes, INTEGRASE_LABELS

SPLIT_COLS = ["split_from", "split_by", "split_parent_start", "split_parent_end"]
MODULE_MARKERS = {"conj", "relaxase", "oriT"}
LOG_COLS = ["region_id", "contig", "region_start", "region_end", "n_module_cores",
            "cut_position", "method", "label", "integrase_dist", "used", "reason"]


def module_cores(cores, contig, start, end):
    """Non-overlapping marker cores inside contig:start..end that carry a mobility marker.

    Overlapping cores are collapsed to the widest one: two cores describing the same
    cluster must not count as two elements.
    """
    inside = []
    for c in cores:
        if c["contig"] != contig or not c.get("core_start"):
            continue
        lo, hi = int(c["core_start"]), int(c["core_end"])
        if lo < start or hi > end:
            continue
        if not (set(c.get("marker_types", "").split(",")) & MODULE_MARKERS):
            continue
        inside.append((lo, hi, c["region_id"]))
    inside.sort()
    kept = []
    for lo, hi, rid in inside:
        if kept and lo <= kept[-1][1]:                      # overlaps the previous core
            if hi - lo > kept[-1][1] - kept[-1][0]:
                kept[-1] = (lo, hi, rid)
            continue
        kept.append((lo, hi, rid))
    return kept


def integrase_near(position, integrases, contig, max_dist):
    """Distance from position to the nearest integrase on the contig, or None."""
    dists = [min(abs(position - lo), abs(position - hi))
             for c, lo, hi in integrases if c == contig]
    if not dists:
        return None
    best = min(dists)
    return best if best <= max_dist else None


def cut(position, method, label, dist, used, reason):
    return {"position": position, "method": method, "label": label,
            "integrase_dist": dist if dist is not None else "", "used": used,
            "reason": reason}


def trna_cuts(region, trnas, integrases, max_dist, edge_margin):
    """Cuts at internal tRNAs/tmRNAs that have an integrase nearby."""
    contig, lo, hi = region["contig"], int(region["start"]), int(region["end"])
    out = []
    for t in trnas:
        if t["contig"] != contig:
            continue
        t_lo, t_hi = int(t["start"]), int(t["end"])
        if t_lo < lo + edge_margin or t_hi > hi - edge_margin:
            continue                                        # too close to an edge to split
        dist = integrase_near(t_lo, integrases, contig, max_dist)
        if dist is None:
            out.append(cut(t_lo, "trna", t["name"], None, False,
                           f"no integrase within {max_dist} bp"))
            continue
        out.append(cut(t_lo, "trna", t["name"], dist, True,
                       "integration site inside an array region"))
    return out


def att_from_anchor(seq, region_lo, region_hi, anchor, min_len, window):
    """The attachment site at a cut: the longest exact repeat spanning it, or None.

    Compares a window around the anchor with the whole region and keeps the longest
    non-low-complexity match that covers the anchor itself and recurs elsewhere.
    Returns (sequence, position of the copy at the anchor, position of the other copy).
    """
    region = seq[region_lo - 1:region_hi]
    a_off = anchor - region_lo
    w_lo = max(0, a_off - window)
    win = region[w_lo:a_off + window]
    best = None
    for mlen, i, j in maximal_matches(win, region, min_len):
        w_pos = w_lo + i
        if abs(w_pos - j) < max(window, mlen):              # the window matching itself
            continue
        if not w_pos <= a_off <= w_pos + mlen:              # must span the integration site
            continue
        s = win[i:i + mlen]
        if low_complexity(s):
            continue
        if best is None or mlen > len(best[0]):
            best = (s, region_lo + w_pos, region_lo + j)
    return best


def att_cuts(seq, region, att, max_mm, edge_margin, integrases, max_dist, known):
    """Cuts at copies of att inside the region, allowing up to max_mm mismatches."""
    contig, lo, hi = region["contig"], int(region["start"]), int(region["end"])
    region_seq = seq[lo - 1:hi]
    k = len(att)
    rc = reverse_complement(att)
    out = []
    for i in range(len(region_seq) - k + 1):
        w = region_seq[i:i + k]
        mm = min(sum(a != b for a, b in zip(w, att)),
                 sum(a != b for a, b in zip(w, rc)))
        if mm > max_mm:
            continue
        pos = lo + i
        if pos < lo + edge_margin or pos + k > hi - edge_margin:
            continue
        if any(abs(pos - p) < k for p in known):            # the anchor's own copy
            continue
        dist = integrase_near(pos, integrases, contig, max_dist)
        if dist is None:
            out.append(cut(pos, "att", f"{att}/{mm}mm", None, False,
                           f"no integrase within {max_dist} bp"))
            continue
        out.append(cut(pos, "att", f"{att}/{mm}mm", dist, True,
                       "attachment-site copy with an integrase nearby"))
    return out


def dedupe(cuts, min_gap):
    """Drop a used cut that falls within min_gap of an earlier one (the same junction)."""
    kept, taken = [], []
    for c in sorted(cuts, key=lambda c: (not c["used"], c["position"])):
        if c["used"]:
            if any(abs(c["position"] - p) < min_gap for p in taken):
                kept.append({**c, "used": False,
                             "reason": "same junction as an earlier cut"})
                continue
            taken.append(c["position"])
        kept.append(c)
    return sorted(kept, key=lambda c: c["position"])


def split_region(region, genes, cuts):
    """One region and its genes -> children at the used cut positions."""
    lo, hi = int(region["start"]), int(region["end"])
    used = sorted((c for c in cuts if c["used"]), key=lambda c: c["position"])
    bounds = [lo] + [c["position"] for c in used] + [hi + 1]
    children, child_genes = [], []
    for i in range(len(bounds) - 1):
        c_lo, c_hi = bounds[i], bounds[i + 1] - 1
        mine = [g for g in genes if c_lo <= int(g["start"]) <= c_hi]
        methods = [used[j]["method"] for j in (i - 1, i) if 0 <= j < len(used)]
        child = dict(region)
        child.update({
            "region_id": f"{region['region_id']}_S{i + 1}",
            "start": c_lo, "end": c_hi, "length": c_hi - c_lo + 1,
            "coordinates": f"{c_lo}..{c_hi}", "n_orfs": len(mine),
            "split_from": region["region_id"], "split_by": "+".join(dict.fromkeys(methods)),
            "split_parent_start": lo, "split_parent_end": hi,
        })
        children.append(child)
        for g in mine:
            child_genes.append({**g, "region_id": child["region_id"]})
    return children, child_genes


def write_child_fasta(fasta_dir, parent, children):
    """Each child's FASTA, sliced out of the parent's (children never cross segments)."""
    src = Path(fasta_dir) / f"{parent['region_id']}.fasta"
    if not src.is_file():
        return 0
    lines = src.read_text().splitlines()
    seq = "".join(l.strip() for l in lines[1:] if not l.startswith(">"))
    p_lo = int(parent["start"])
    written = 0
    for c in children:
        lo, hi = int(c["start"]) - p_lo, int(c["end"]) - p_lo + 1
        piece = seq[lo:hi]
        if not piece:
            continue
        body = "\n".join(piece[i:i + 60] for i in range(0, len(piece), 60))
        (Path(fasta_dir) / f"{c['region_id']}.fasta").write_text(
            f">{c['region_id']} {c['contig']}:{c['start']}-{c['end']}\n{body}\n")
        written += 1
    return written


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--regions", required=True, help="spots/regions/regions.tsv")
    ap.add_argument("--region-genes", required=True, help="spots/regions/region_genes.tsv")
    ap.add_argument("--cores", required=True,
                    help="markers/regions/regions.tsv (its core_start/core_end columns)")
    ap.add_argument("--trnas", required=True, help="trna/trnas.tsv")
    ap.add_argument("--integrase", required=True, help="integrase/hmmsearch folder")
    ap.add_argument("--fasta-list", required=True, help="genomes.fasta.list (att search)")
    ap.add_argument("-o", "--outdir", required=True)
    ap.add_argument("--fasta-dir",
                    help="region FASTA folder to add the children to "
                         "(default: <regions>/../fasta)")
    ap.add_argument("--min-cores", type=int, default=2,
                    help="a region is an array candidate from this many module-bearing "
                         "marker cores (default: 2)")
    ap.add_argument("--min-length", type=int, default=50000,
                    help="only consider regions at least this long (default: 50000)")
    ap.add_argument("--integrase-dist", type=int, default=10000,
                    help="an integrase this close to a tRNA or att copy makes it an "
                         "integration site (default: 10000)")
    ap.add_argument("--edge-margin", type=int, default=5000,
                    help="ignore cut points within this distance of the region edges, "
                         "where a cut would only shave the edge (default: 5000)")
    ap.add_argument("--min-cut-gap", type=int, default=1000,
                    help="treat two cuts closer than this as the same junction "
                         "(default: 1000)")
    ap.add_argument("--no-att", action="store_true",
                    help="use only tRNA cut points, not attachment-site copies")
    ap.add_argument("--att-min-len", type=int, default=15,
                    help="shortest exact repeat accepted as an attachment site "
                         "(default: 15)")
    ap.add_argument("--att-max-mismatch", type=int, default=2,
                    help="mismatches allowed in an att copy (default: 2; at 3 the search "
                         "stops being specific)")
    ap.add_argument("--att-window", type=int, default=60,
                    help="bp either side of a tRNA cut searched for the att (default: 60)")
    args = ap.parse_args()

    regions = read_tsv(args.regions)
    genes = read_tsv(args.region_genes)
    cores_all = read_tsv(args.cores)
    trnas = read_tsv(args.trnas)
    genome_fasta, _ = read_fasta_list(args.fasta_list)

    per_region = {}
    for g in genes:
        per_region.setdefault(g["region_id"], []).append(g)

    # integrase positions per genome; gene rows carry no genome column, so map each
    # through its region
    mob = mobility_genes(integrase_dir=args.integrase)
    region_genome = {r["region_id"]: r["genome"] for r in regions}
    integrases = {}
    for rid, rgenes in per_region.items():
        genome = region_genome.get(rid, "")
        for g in rgenes:
            if INTEGRASE_LABELS & mob.get(genome, {}).get(g["gene"], set()):
                integrases.setdefault(genome, []).append(
                    (g["contig"], int(g["start"]), int(g["stop"])))

    out_regions, out_genes, log = [], [], []
    n_split, n_att = 0, 0
    contigs, loaded = {}, None
    for r in regions:
        rgenes = per_region.get(r["region_id"], [])
        cores = module_cores(cores_all, r["contig"], int(r["start"]), int(r["end"]))
        simple = ".." in r.get("coordinates", "") and "," not in r.get("coordinates", "")
        done = bool(r.get("split_from"))        # already split: re-running must not re-cut
        if (len(cores) < args.min_cores or int(r["length"]) < args.min_length
                or not simple or done):
            out_regions.append({**r, **{c: "" for c in SPLIT_COLS}})
            out_genes.extend(rgenes)
            continue

        genome_integrases = integrases.get(r["genome"], [])
        cuts = trna_cuts(r, trnas, genome_integrases, args.integrase_dist,
                         args.edge_margin)
        if not args.no_att and any(c["used"] for c in cuts):
            if loaded != r["genome"]:
                contigs = {rec.id: str(rec.seq).upper()
                           for rec in SeqIO.parse(genome_fasta[r["genome"]], "fasta")}
                loaded = r["genome"]
            seq = contigs[r["contig"]]
            anchors = [c["position"] for c in cuts if c["used"]]
            for anchor in list(anchors):
                found = att_from_anchor(seq, int(r["start"]), int(r["end"]), anchor,
                                        args.att_min_len, args.att_window)
                if not found:
                    continue
                att = found[0]
                extra = att_cuts(seq, r, att, args.att_max_mismatch, args.edge_margin,
                                 genome_integrases, args.integrase_dist, anchors)
                n_att += sum(1 for c in extra if c["used"])
                cuts += extra
        cuts = dedupe(cuts, args.min_cut_gap)
        for c in cuts:
            log.append({"region_id": r["region_id"], "contig": r["contig"],
                        "region_start": r["start"], "region_end": r["end"],
                        "n_module_cores": len(cores), "cut_position": c["position"],
                        "method": c["method"], "label": c["label"],
                        "integrase_dist": c["integrase_dist"], "used": c["used"],
                        "reason": c["reason"]})
        if not any(c["used"] for c in cuts):
            out_regions.append({**r, **{c: "" for c in SPLIT_COLS}})
            out_genes.extend(rgenes)
            continue
        children, child_genes = split_region(r, rgenes, cuts)
        out_regions.extend(children)
        out_genes.extend(child_genes)
        write_child_fasta(args.fasta_dir or Path(args.regions).parent / "fasta", r, children)
        n_split += 1

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    cols = list(regions[0].keys()) if regions else REGION_COLS
    cols = cols + [c for c in SPLIT_COLS if c not in cols]
    write_tsv(out / "regions.tsv", out_regions, cols)
    write_tsv(out / "region_genes.tsv", out_genes,
              list(genes[0].keys()) if genes else GENE_COLS)
    write_tsv(out / "split_log.tsv", log, LOG_COLS)
    write_versions(out / "versions.txt", min_cores=args.min_cores,
                   min_length=args.min_length, integrase_dist=args.integrase_dist,
                   edge_margin=args.edge_margin, min_cut_gap=args.min_cut_gap,
                   att=not args.no_att, att_min_len=args.att_min_len,
                   att_max_mismatch=args.att_max_mismatch, att_window=args.att_window,
                   cut_rules="tRNA/tmRNA with an integrase nearby; copies of the "
                             "attachment site found from such a tRNA")
    used = [c for c in log if c["used"]]
    print(f"{len(regions)} regions -> {len(out_regions)}: split {n_split} tandem "
          f"region(s) at {len(used)} integration site(s) "
          f"({len(used) - n_att} tRNA, {n_att} att) -> {out / 'regions.tsv'}")


if __name__ == "__main__":
    main()
