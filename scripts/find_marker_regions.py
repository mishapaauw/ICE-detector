#!/usr/bin/env python
"""Marker mode (milestone 8): ICE/IME candidates from clusters of mobility genes.

Spot mode starts from PPanGGOLiN regions of genomic plasticity, so it misses
elements present in all (or nearly all) genomes of the set: their genes are
called persistent and no RGP is made. Marker mode starts from the mobility
genes themselves and then delineates the element without spots.

1. Selection. Markers per contig, in gene order (PPanGGOLiN gene tables):
     conj       conjugation-system gene (CONJScan T4SS or dCONJ model)
     relaxase   MOB relaxase (CONJScan)
     integrase  tyrosine or serine recombinase (Pfam, --cut_ga)
     oriT       oriT hit passing the E-value / profile-coverage filters
     translocase  FtsK/SpoIIIE-family TraB/TraE passing the translocase filters
                (only when --translocase-hmmsearch is given)
   Markers at most --seed-gap genes apart are clustered (single linkage). A
   cluster is kept when it has a relaxase or a translocase (either is enough on
   its own: phages do not carry MOB relaxases, and AICE/Mollicute elements have
   no other marker to pair a translocase with), or >= --min-markers distinct
   marker types including conj or oriT (conjugation genes alone can be a secretion system such as a
   VirB T4SS; integrase-only clusters are mostly prophages). The core of a candidate runs from its first to its last marker:
   the smallest the element can be.

2. Delineation, outward from the core, at most --max-extend bp per side (and
   never into the core of a neighbouring candidate or past a contig end):
     dr     direct-repeat pair (attL/attR): an exact same-strand repeat with one
            copy left and one right of the core, unique in the genome (as in
            direct_repeats.py). >= --dr-min-len bp (20), or >= --dr-min-len-trna
            (15) when a copy overlaps a tRNA/tmRNA. A copy must lie on a tRNA or
            within --dr-integrase-dist of a core integrase: without that support,
            pairs found in 250 kb windows were chance or paralog matches in the
            test genomes. Preferred: a copy on a tRNA, then near an integrase,
            then the longest repeat.
            Repeats > --dr-max-len (500) bp are ignored. Sets both edges.
     trna   a Tyr/Ser integrase among the --trim-gap outermost core genes with a
            tRNA/tmRNA at most --trna-dist bp beyond it: the edge is the tRNA end
            (as the spot-mode trim rule).
     gc     only if the core's GC differs from the host (|z| >= --gc-min-z):
            the edge is moved over 1 kb bins while the GC keeps deviating in the
            core's direction (maximum-scoring extension, score per bin =
            (bin GC - host GC) * sign - --gc-delta, stopped once the score drops
            --gc-xdrop below its best). Snapped outward to gene edges.
     core   none of the above: the core edge (low confidence).
   Each side records its method (boundary_left / boundary_right).
   boundary_at_limit = an edge stopped at the --max-extend limit.

3. Output in the same format as extract_regions.py, so all evidence steps are
   reused: regions.tsv, region_genes.tsv, fasta/, excluded_plasmid_regions.tsv,
   versions.txt. Extra columns: core_start, core_end, marker_types, n_markers,
   boundary_left, boundary_right, boundary_at_limit, n_genomes_with_element
   (genomes with a candidate sharing >= 50% of this core's gene families),
   spot_region_overlap (spot-mode region IDs it overlaps, with --spot-regions).
   Whole-plasmid regions (--max-contig-frac) are dropped; --min-orfs applies.

Limitation: clusters are not joined across the origin of a circular contig.
"""
import argparse
import bisect
from pathlib import Path

import Bio
import numpy as np
from Bio import SeqIO

from common import (parse_coordinates, read_fasta_list, read_tsv, region_segments, write_tsv,
                    write_versions)
from direct_repeats import dr_copies, low_complexity, maximal_matches
from extract_regions import (EXCLUDED_COLS, REGION_COLS, cut_sequence, is_whole_plasmid,
                             mobility_genes)
from gc_content import counts, window_gc
from summarize_orit import profile_lengths, read_tblout

MARKER_COLS = ["core_start", "core_end", "marker_types", "n_markers", "boundary_left",
               "boundary_right", "boundary_at_limit", "n_genomes_with_element",
               "spot_region_overlap"]
GENE_COLS = ["region_id", "gene", "contig", "start", "stop", "strand", "family", "partition"]
MOBILITY_TYPES = {"conj", "relaxase", "oriT"}
# markers specific enough to seed a candidate on their own (see keep_cluster)
SUFFICIENT_TYPES = {"relaxase", "translocase"}
INTEGRASE = {"Tyr", "Ser"}


# --- 1. selection ---------------------------------------------------------------------

def marker_type(labels):
    """Marker types of one gene from its mobility labels (MOBQ, T4SS, dCONJ, Tyr, Ser)."""
    types = set()
    for lab in labels:
        if lab.startswith("MOB"):
            types.add("relaxase")
        elif lab in ("T4SS", "dCONJ"):
            types.add("conj")
        elif lab in INTEGRASE:
            types.add("integrase")
    return types


def cluster_markers(markers, gap):
    """markers: [(index, start, end, types)] on one contig. Single-linkage clusters of
    markers at most `gap` genes apart (index difference - 1 <= gap)."""
    clusters = []
    for m in sorted(markers):
        if clusters and m[0] - clusters[-1][-1][0] - 1 <= gap:
            clusters[-1].append(m)
        else:
            clusters.append([m])
    return clusters


def keep_cluster(cluster, min_markers):
    """A relaxase or a translocase is enough on its own; otherwise >= min_markers types
    including conj or oriT (conj alone can be a secretion system, integrase alone is
    mostly a prophage).

    A relaxase is sufficient because phages do not carry MOB relaxases. A translocase is
    sufficient because it has already passed strict filters (no chromosomal FtsK alpha or
    gamma domain, length and score), and because the elements it exists for cannot be
    seeded any other way: AICEs and Mollicute ICEs carry no relaxase, no classical T4SS
    and no recognised oriT, and their recombinase is a DDE transposase, which this
    pipeline deliberately does not count as an integrase. Requiring a second marker type
    would leave them with no seed at all.

    A translocase next to a conj marker is the one exception: it neither qualifies the
    cluster nor counts toward min_markers. The rule that a conjugation cluster needs a
    second marker type exists because a T4SS on its own may be a secretion system, and an
    FtsK/SpoIIIE translocase beside one is most often the host's own cell-division or
    segregation machinery rather than an element's. Keeping it out of that count makes
    translocase seeding strictly additive: it can only add clusters that no other marker
    type could have seeded."""
    types = set().union(*(m[3] for m in cluster))
    other = types - {"translocase"}
    if "relaxase" in types:
        return True
    if "translocase" in types and "conj" not in other:
        return True
    return len(other) >= min_markers and bool(other & MOBILITY_TYPES)


def translocase_markers(hmmsearch_dir, hmm, max_len, min_score, msf_dir=None):
    """genome -> {gene} of FtsK-family translocases kept by the translocase filters.

    Same rule as summarize_translocase.py, which is imported rather than reimplemented so
    the seed and the evidence column can never disagree.
    """
    from summarize_integrase import read_domtbl
    from summarize_translocase import (TRANSLOCASE_ROLES, candidate_translocases,
                                       conjugation_system_genes, ga_cutoff)
    ga = {acc: ga_cutoff(hmm, acc) for acc in TRANSLOCASE_ROLES}
    hits = []
    for tbl in sorted(Path(hmmsearch_dir).glob("*.domtbl")):
        for h in read_domtbl(tbl):
            if h["accession"] in TRANSLOCASE_ROLES:
                hits.append({"genome": tbl.stem, **h})
    verdict, _, _ = candidate_translocases(hits, max_len, ga, min_score,
                                           conjugation_system_genes(msf_dir))
    out = {}
    for (genome, gene), reason in verdict.items():
        if not reason:
            out.setdefault(genome, set()).add(gene)
    return out


def orit_markers(nhmmscan_dir, hmm, max_evalue, min_cov):
    """genome -> [(contig, start, end)] of oriT hits passing both filters."""
    plen = profile_lengths(hmm)
    out = {}
    for tbl in sorted(Path(nhmmscan_dir).glob("*.tbl")):
        for h in read_tblout(tbl):
            cov = (int(h["hmm_to"]) - int(h["hmm_from"]) + 1) / plen[h["profile"]]
            if float(h["evalue"]) <= max_evalue and cov >= min_cov:
                a, b = int(h["ali_from"]), int(h["ali_to"])
                out.setdefault(tbl.stem, []).append((h["contig"], min(a, b), max(a, b)))
    return out


# --- 2. delineation ----------------------------------------------------------------------

def find_dr_pair(seq, contigs, left_win, right_win, trnas, integrases, args):
    """Best DR pair with one copy in left_win and one in right_win (1-based inclusive).

    trnas / integrases: [(start, end)] on this contig. Returns dict or None.
    """
    (l0, l1), (r0, r1) = left_win, right_win
    if l1 - l0 < args.dr_min_len_trna or r1 - r0 < args.dr_min_len_trna:
        return None
    left, right = seq[l0 - 1:l1], seq[r0 - 1:r1]

    def on_trna(s, e):
        return any(ts <= e and te >= s for ts, te in trnas)

    def near_integrase(s, e):
        return any(abs((s + e) // 2 - (a + b) // 2) <= args.dr_integrase_dist
                   for a, b in integrases)

    seen, best = {}, None
    for mlen, i, j in maximal_matches(left, right, args.dr_min_len_trna):
        ls, rs = l0 + i, r0 + j
        le, re_ = ls + mlen - 1, rs + mlen - 1
        trna = on_trna(ls, le) or on_trna(rs, re_)
        if (mlen < args.dr_min_len and not trna) or mlen > args.dr_max_len:
            continue
        s = left[i:i + mlen]
        if low_complexity(s):
            continue
        if s not in seen:
            seen[s] = dr_copies(s, contigs)
        exact, trimmed = seen[s]
        if exact > args.dr_max_copies or trimmed > args.dr_max_copies + 1:
            continue
        integ = near_integrase(ls, le) or near_integrase(rs, re_)
        if not (trna or integ):
            continue  # unsupported pairs in 250 kb windows are mostly chance / paralog matches
        key = (trna, integ, mlen, -(re_ - ls))
        if best is None or key > best[0]:
            best = (key, {"dr_start": ls, "dr_end": re_, "dr_length": mlen, "dr_seq": s,
                          "dr_on_trna": trna, "dr_near_integrase": integ})
    return best[1] if best else None


def trna_edge(genes, core_lo, core_hi, side, integrase_genes, trnas, gap, max_dist):
    """Edge at a tRNA just beyond an integrase among the `gap` outermost core genes.

    genes: contig genes in order; core_lo/core_hi: gene indices of the core.
    Returns the bp edge (just inside the tRNA) or None.
    """
    if side == "left":
        idx = range(core_lo, min(core_lo + gap, core_hi + 1))
    else:
        idx = range(core_hi, max(core_hi - gap, core_lo - 1), -1)
    for k in idx:
        g = genes[k]
        if g["gene"] not in integrase_genes:
            continue
        gs, ge = int(g["start"]), int(g["stop"])
        if side == "left":
            cand = [(gs - te, te) for ts, te in trnas if te < gs and gs - te <= max_dist]
            if cand:
                return min(cand)[1] + 1
        else:
            cand = [(ts - ge, ts) for ts, te in trnas if ts > ge and ts - ge <= max_dist]
            if cand:
                return min(cand)[1] - 1
    return None


def gc_extension(gc, acgt, edge, limit, direction, host_gc, sign, bin_size, delta, xdrop):
    """Maximum-scoring extension of a core edge over GC bins, with an X-drop stop.

    gc, acgt: per-base 0/1 arrays of the contig (0-based); edge: 1-based core edge;
    limit: farthest allowed 1-based position; direction: -1 (left) or +1 (right).
    Bin score = (bin GC - host_gc) * sign - delta. The scan stops when the running
    score falls more than `xdrop` below its best, so it does not bridge a stretch
    of host DNA to reach the next atypical island. Returns the new 1-based edge.
    """
    best, score, best_edge = 0.0, 0.0, edge
    pos = edge
    while True:
        if direction < 0:
            a, b = max(limit, pos - bin_size), pos - 1      # 1-based inclusive bin
            if b < a:
                break
        else:
            a, b = pos + 1, min(limit, pos + bin_size)
            if b < a:
                break
        t = int(acgt[a - 1:b].sum())
        if t:
            score += (int(gc[a - 1:b].sum()) / t - host_gc) * sign - delta
        pos = a if direction < 0 else b
        if score > best:
            best, best_edge = score, pos
        elif best - score > xdrop:
            break
        if (direction < 0 and a == limit) or (direction > 0 and b == limit):
            break
    return best_edge


def snap_out(genes, start, end):
    """Extend start/end outward so no gene overlapping them is cut."""
    for g in genes:
        gs, ge = int(g["start"]), int(g["stop"])
        if gs < start <= ge:
            start = gs
        if gs <= end < ge:
            end = ge
    return start, end


# --- per genome -------------------------------------------------------------------------------

def candidates_for_genome(genome, genes, contigs, circular, mobility, orits, trnas, args,
                          translocases=()):
    """Delineated candidates of one genome: list of dicts (internal fields included).

    translocases: genes of this genome that passed the translocase filters, used as an
    extra marker type (empty when no translocase search was given)."""
    host = max(contigs, key=lambda c: len(contigs[c]))
    host_gc_arr, host_acgt = counts(contigs[host])
    host_gc = int(host_gc_arr.sum()) / int(host_acgt.sum())
    by_contig = {}
    for g in sorted(genes, key=lambda g: int(g["start"])):
        by_contig.setdefault(g["contig"], []).append(g)
    all_seqs = list(contigs.values())
    found = []
    for contig, cgenes in by_contig.items():
        seq = contigs[contig]
        n = len(seq)
        starts = [int(g["start"]) for g in cgenes]
        markers = []
        for k, g in enumerate(cgenes):
            types = marker_type(mobility.get(g["gene"], ()))
            if g["gene"] in translocases:
                types = types | {"translocase"}
            if types:
                markers.append((k, int(g["start"]), int(g["stop"]), types))
        for c, s, e in orits.get(genome, []):
            if c == contig:
                k = bisect.bisect_left(starts, s) - 0.5   # between genes
                markers.append((k, s, e, {"oriT"}))
        kept = [cl for cl in cluster_markers(markers, args.seed_gap)
                if keep_cluster(cl, args.min_markers)]
        if not kept:
            continue
        cores = [(min(m[1] for m in cl), max(m[2] for m in cl)) for cl in kept]
        ctrnas = [(int(t["start"]), int(t["end"])) for t in trnas.get(contig, [])]
        integ_genes = {g["gene"] for g in cgenes
                       if set(mobility.get(g["gene"], ())) & INTEGRASE}
        gc_arr, acgt = counts(seq)
        for i, cl in enumerate(kept):
            core_s, core_e = cores[i]
            lim_lo = max(1, core_s - args.max_extend,
                         cores[i - 1][1] + 1 if i > 0 else 1)
            lim_hi = min(n, core_e + args.max_extend,
                         cores[i + 1][0] - 1 if i + 1 < len(cores) else n)
            core_idx = [k for k, g in enumerate(cgenes)
                        if int(g["start"]) >= core_s and int(g["stop"]) <= core_e]
            core_lo, core_hi = (min(core_idx), max(core_idx)) if core_idx else (None, None)
            core_integrases = [(int(cgenes[k]["start"]), int(cgenes[k]["stop"]))
                               for k in core_idx if cgenes[k]["gene"] in integ_genes]
            inside = min(args.dr_inside, (core_e - core_s + 1) // 2)
            dr = find_dr_pair(seq, all_seqs, (lim_lo, core_s + inside - 1),
                              (core_e - inside + 1, lim_hi), ctrnas, core_integrases, args)
            if dr:
                start, end, how = dr["dr_start"], dr["dr_end"], ("dr", "dr")
            else:
                start, end, how = core_s, core_e, ["core", "core"]
                if core_idx:
                    for side in ("left", "right"):
                        edge = trna_edge(cgenes, core_lo, core_hi, side, integ_genes, ctrnas,
                                         args.trim_gap, args.trna_dist)
                        if edge is not None and side == "left" and edge >= lim_lo:
                            start, how[0] = edge, "trna"
                        elif edge is not None and side == "right" and edge <= lim_hi:
                            end, how[1] = edge, "trna"
                if "core" in how:
                    z = core_gc_z(gc_arr, acgt, core_s, core_e, host_gc_arr, host_acgt,
                                  host in circular)
                    if z is not None and abs(z) >= args.gc_min_z:
                        sign = 1 if z > 0 else -1
                        if how[0] == "core":
                            new = gc_extension(gc_arr, acgt, core_s, lim_lo, -1, host_gc, sign,
                                               args.gc_bin, args.gc_delta, args.gc_xdrop)
                            if new != core_s:
                                start, how[0] = new, "gc"
                        if how[1] == "core":
                            new = gc_extension(gc_arr, acgt, core_e, lim_hi, +1, host_gc, sign,
                                               args.gc_bin, args.gc_delta, args.gc_xdrop)
                            if new != core_e:
                                end, how[1] = new, "gc"
                        s2, e2 = snap_out(cgenes, start, end)
                        if how[0] == "gc":
                            start = max(s2, lim_lo)
                        if how[1] == "gc":
                            end = min(e2, lim_hi)
            at_limit = ((start <= lim_lo and lim_lo == core_s - args.max_extend) or
                        (end >= lim_hi and lim_hi == core_e + args.max_extend))
            found.append({
                "genome": genome, "contig": contig, "contig_length": n,
                "start": start, "end": end, "core_start": core_s, "core_end": core_e,
                "marker_types": ",".join(sorted(set().union(*(m[3] for m in cl)))),
                "n_markers": len(cl), "boundary_left": how[0], "boundary_right": how[1],
                "boundary_at_limit": at_limit,
                "genes": [g for g in cgenes
                          if start <= (int(g["start"]) + int(g["stop"])) // 2 <= end],
                "core_genes": [cgenes[k] for k in core_idx],
            })
    return found


def core_gc_z(gc, acgt, s, e, host_gc, host_acgt, host_circular, step=1000):
    t = int(acgt[s - 1:e].sum())
    if not t:
        return None
    win = window_gc(host_gc, host_acgt, e - s + 1, step, host_circular)
    sd = win.std()
    return (int(gc[s - 1:e].sum()) / t - win.mean()) / sd if sd > 0 else None


def genomes_with_element(cands):
    """Per candidate: genomes having a candidate that shares >= 50% of its core families."""
    fams = [{g["family"] for g in c["genes"]} for c in cands]
    for c in cands:
        core = {g["family"] for g in c["core_genes"]}
        if not core:
            c["n_genomes_with_element"] = 1
            continue
        hits = {d["genome"] for d, f in zip(cands, fams) if len(core & f) / len(core) >= 0.5}
        c["n_genomes_with_element"] = len(hits | {c["genome"]})


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ppanggolin", required=True, help="PPanGGOLiN output folder (table/)")
    ap.add_argument("--fasta-list", required=True)
    ap.add_argument("--macsyfinder", required=True, help="MacSyFinder output (<genome>/<contig>/)")
    ap.add_argument("--integrase", required=True, help="folder with <genome>.domtbl")
    ap.add_argument("--nhmmscan", required=True, help="folder with <genome>.tbl (oriT)")
    ap.add_argument("--translocase-hmmsearch",
                    help="folder with <genome>.domtbl (detect_translocase.sh); without it "
                         "no translocase markers are used")
    ap.add_argument("--translocase-hmm", help="db/pfam/translocase.hmm (for the GA cutoffs)")
    ap.add_argument("--translocase-max-len", type=int, default=900,
                    help="maximum translocase protein length in aa (default: 900)")
    ap.add_argument("--translocase-min-score", type=float, default=20.0,
                    help="minimum PF01580 score (default: 20)")
    ap.add_argument("--orit-hmm", required=True)
    ap.add_argument("--orit-max-evalue", type=float, default=0.01)
    ap.add_argument("--orit-min-cov", type=float, default=0.7)
    ap.add_argument("--trnas", required=True, help="trnas.tsv (predict_trnas.py)")
    ap.add_argument("--spot-regions", help="spot-mode regions.tsv, for spot_region_overlap")
    ap.add_argument("-o", "--outdir", required=True)
    ap.add_argument("--seed-gap", type=int, default=30,
                    help="cluster markers at most this many genes apart (default: 30)")
    ap.add_argument("--min-markers", type=int, default=2,
                    help="min distinct marker types per candidate (default: 2)")
    ap.add_argument("--max-extend", type=int, default=250000,
                    help="max bp searched outward from each core edge (default: 250000)")
    ap.add_argument("--dr-min-len", type=int, default=20)
    ap.add_argument("--dr-min-len-trna", type=int, default=15,
                    help="min DR length when a copy overlaps a tRNA (default: 15)")
    ap.add_argument("--dr-max-len", type=int, default=500,
                    help="ignore longer repeats (2-copy host paralogs; default: 500)")
    ap.add_argument("--dr-max-copies", type=int, default=2)
    ap.add_argument("--dr-inside", type=int, default=1000,
                    help="bp inside each core edge also searched for a DR copy (default: 1000)")
    ap.add_argument("--dr-integrase-dist", type=int, default=5000,
                    help="a DR copy must lie on a tRNA or this close to a core integrase "
                         "(default: 5000)")
    ap.add_argument("--trim-gap", type=int, default=3)
    ap.add_argument("--trna-dist", type=int, default=1000)
    ap.add_argument("--gc-min-z", type=float, default=1.0)
    ap.add_argument("--gc-bin", type=int, default=1000)
    ap.add_argument("--gc-delta", type=float, default=0.02,
                    help="GC deviation per bin that just breaks even (default: 0.02)")
    ap.add_argument("--gc-xdrop", type=float, default=0.1,
                    help="stop GC extension when the score drops this far below its best "
                         "(default: 0.1)")
    ap.add_argument("--min-orfs", type=int, default=10)
    ap.add_argument("--max-contig-frac", type=float, default=0.9)
    args = ap.parse_args()

    ppg, out = Path(args.ppanggolin), Path(args.outdir)
    (out / "fasta").mkdir(parents=True, exist_ok=True)
    genome_paths, circular = read_fasta_list(args.fasta_list)
    mobility = mobility_genes(args.macsyfinder, args.integrase)
    orits = orit_markers(args.nhmmscan, args.orit_hmm, args.orit_max_evalue, args.orit_min_cov)
    translocases = {}
    if (args.translocase_hmmsearch and args.translocase_hmm
            and Path(args.translocase_hmmsearch).is_dir()):   # absent with --skip-hmmsearch
        translocases = translocase_markers(args.translocase_hmmsearch, args.translocase_hmm,
                                           args.translocase_max_len,
                                           args.translocase_min_score, args.macsyfinder)
    trnas = {}
    for t in read_tsv(args.trnas):
        trnas.setdefault(t["genome"], {}).setdefault(t["contig"], []).append(t)

    cands, seqs = [], {}
    for genome in sorted(genome_paths):
        genes = read_tsv(ppg / "table" / f"{genome}.tsv")
        contigs = {rec.id: str(rec.seq).upper()
                   for rec in SeqIO.parse(genome_paths[genome], "fasta")}
        seqs[genome] = contigs
        found = candidates_for_genome(genome, genes, contigs, circular, mobility.get(genome, {}),
                                      orits, trnas.get(genome, {}), args,
                                      translocases=translocases.get(genome, ()))
        print(f"{genome}: {len(found)} marker candidates", flush=True)
        cands += found
    genomes_with_element(cands)

    spot_segs = region_segments(read_tsv(args.spot_regions)) if args.spot_regions else {}
    rows, gene_rows, excluded, numbers = [], [], [], {}
    for c in cands:
        numbers[c["contig"]] = numbers.get(c["contig"], 0) + 1
        rid = f"{c['contig']}_MRK_{numbers[c['contig']]}"
        length = c["end"] - c["start"] + 1
        n_orfs = len(c["genes"])
        if is_whole_plasmid(length, c["contig_length"], False, args.max_contig_frac):
            excluded.append({"region_id": rid, "genome": c["genome"], "contig": c["contig"],
                             "contig_length": c["contig_length"], "start": c["start"],
                             "end": c["end"], "length": length, "n_orfs": n_orfs,
                             "contig_fraction": round(length / c["contig_length"], 4),
                             "whole_contig": False, "rgp_ids": ""})
            continue
        if n_orfs < args.min_orfs:
            continue
        overlap = sorted({r for s, e, r in spot_segs.get(c["contig"], [])
                          if s <= c["end"] and e >= c["start"]})
        coords = f"{c['start']}..{c['end']}"
        seq = cut_sequence(seqs[c["genome"]][c["contig"]], parse_coordinates(coords))
        with open(out / "fasta" / f"{rid}.fasta", "w") as fh:
            fh.write(f">{rid} genome={c['genome']} contig={c['contig']} coords={coords} "
                     f"mode=markers\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
        rows.append({
            "region_id": rid, "spot_id": "no_spot", "genome": c["genome"],
            "contig": c["contig"], "contig_length": c["contig_length"],
            "start": c["start"], "end": c["end"], "length": length, "n_orfs": n_orfs,
            "coordinates": coords,
            "contig_border": c["start"] == 1 or c["end"] == c["contig_length"],
            "whole_contig": False, "rgp_ids": "", "n_merged": 0, "rgp_start": "",
            "rgp_end": "", "extended_left": 0, "extended_right": 0, "extended_by": "",
            "trimmed_left": 0, "trimmed_right": 0,
            **{k: c[k] for k in MARKER_COLS[:-1]},
            "spot_region_overlap": ";".join(overlap),
        })
        gene_rows += [{"region_id": rid, **{k: g[k] for k in GENE_COLS[1:]}} for g in c["genes"]]
    if not rows:
        # No mobility gene clusters in this genome set (e.g. minimal genomes such as
        # Mycoplasma). That is a valid answer, not an error: write the empty tables so the
        # rest of the pipeline runs and `combined/` still reports the spot-mode candidates.
        print("No marker candidates: writing empty tables.")

    write_tsv(out / "regions.tsv", rows, REGION_COLS + MARKER_COLS)
    write_tsv(out / "region_genes.tsv", gene_rows, GENE_COLS)
    write_tsv(out / "excluded_plasmid_regions.tsv", excluded, EXCLUDED_COLS)
    write_versions(out / "versions.txt", biopython=Bio.__version__, numpy=np.__version__,
                   mode="markers", seed="not applicable (deterministic)",
                   **{k: v for k, v in vars(args).items()
                      if k not in ("outdir",)})
    methods = {}
    for r in rows:
        for side in ("boundary_left", "boundary_right"):
            methods[r[side]] = methods.get(r[side], 0) + 1
    print(f"{len(cands)} marker candidates; {len(rows)} kept (>= {args.min_orfs} genes), "
          f"{len(excluded)} dropped as whole plasmids; edges by method: "
          + ", ".join(f"{k}={v}" for k, v in sorted(methods.items()))
          + f"; {sum(r['boundary_at_limit'] for r in rows)} at the --max-extend limit "
          f"-> {out}/regions.tsv")


if __name__ == "__main__":
    main()
