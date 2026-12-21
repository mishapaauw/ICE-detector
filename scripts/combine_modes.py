#!/usr/bin/env python
"""Combine spot-mode and marker-mode candidates into the final result (combined/).

Spot mode is primary: its edges come from the pangenome and suit elements that
vary between genomes. Marker mode adds what spot mode cannot see: elements
present in all genomes, which form no spot. So combined/ice_candidates.tsv has
  - every spot candidate (source = spots),
  - every marker candidate of which less than --min-overlap (50%) is covered by
    spot candidates (source = markers): spot mode did not see this element, and
  - every marker candidate that IS covered by a spot candidate but is at most
    --max-nested-frac of its length and carries its own conjugation module
    (T4SS, relaxase or oriT). These are the tandem arrays: a spot region can
    cover several elements in a row, each with its own integration site and
    module, and only marker mode separates them. They are reported next to the
    covering candidate, not instead of it (columns nested_in, nested_frac,
    nested_size_ratio; the covering candidate gets n_nested), so a coarse region
    and the elements inside it are both visible. In Bordetella petrii one 569 kb
    spot region covers ICE-GI1, GI2 and GI3; the nested marker candidates
    recover GI1 and GI2 individually.
Spot candidates that marker mode also delineated get marker mode's edges as a
second opinion: marker_region, marker_start, marker_end, marker_boundary_left,
marker_boundary_right (the marker region with the largest overlap, candidate
or not).

When only one mode ran, combined/ holds that mode's candidates.

Inputs: <results>/spots/final/ and/or <results>/markers/final/
Outputs (in <results>/combined/):
  ice_candidates.tsv   the final candidate table (column source = spots / markers)
  mode_comparison.tsv  (both modes) each spot candidate vs the overlapping marker
                       region: edges, methods, diff_left/diff_right (marker - spot,
                       bp; spot edges = DR pair when found, else region edges)
  ice_fasta/           FASTA of every combined candidate
  versions.txt
"""
import argparse
import shutil
import sys
from pathlib import Path

import pandas as pd

from common import write_versions

MARKER_EDGE_COLS = ["marker_region", "marker_start", "marker_end", "marker_boundary_left",
                    "marker_boundary_right"]


def overlap_bp(a_start, a_end, b_start, b_end):
    return max(0, min(a_end, b_end) - max(a_start, b_start) + 1)


def spot_edges(s):
    """Spot candidate edges: the DR pair when spot mode found one, else the region."""
    if s.get("dr") in (True, "True") and pd.notna(s.get("element_start")):
        return int(s["element_start"]), int(s["element_end"]), "dr"
    return int(s["start"]), int(s["end"]), "region"


MODULE_COLS = ["t4ss", "relaxase", "orit"]
NESTED_COLS = ["nested_in", "nested_frac", "nested_size_ratio"]


def has_module(row):
    """A conjugation/mobilization module of its own: T4SS, relaxase or oriT.

    Deliberately stricter than build_table's mobility test, which also counts a
    DNA translocase: a translocase alone (often degenerate) is not enough to call a
    piece of a larger region a separate element.
    """
    return any(row.get(c) in (True, "True") for c in MODULE_COLS)


def new_marker_candidates(spot_cands, mark_cands, min_overlap=0.5, max_nested_frac=0.5):
    """Marker candidates to add to the spot candidates, with their nesting columns.

    Kept when < min_overlap of the candidate lies in spot candidates (spot mode missed
    the element), or when it does lie inside one but is at most max_nested_frac of that
    candidate's length and has a module of its own (a tandem element inside a coarse
    region). Everything else is the same element as a spot candidate, already reported.
    """
    keep, nested = [], {}
    for i, m in mark_cands.iterrows():
        same = spot_cands[spot_cands["contig"] == m["contig"]]
        length = m["end"] - m["start"] + 1
        per_spot = {s["region_id"]: (overlap_bp(m["start"], m["end"], s["start"], s["end"]),
                                     s["end"] - s["start"] + 1)
                    for _, s in same.iterrows()}
        covered = sum(ov for ov, _ in per_spot.values())
        frac = covered / length
        if frac < min_overlap:
            keep.append(i)
            continue
        # the spot candidate it sits in: the one covering most of it
        host, (ov, host_len) = max(per_spot.items(), key=lambda kv: kv[1][0])
        ratio = length / host_len
        if ratio <= max_nested_frac and has_module(m):
            keep.append(i)
            nested[i] = {"nested_in": host, "nested_frac": round(frac, 4),
                         "nested_size_ratio": round(ratio, 4)}
    kept = mark_cands.loc[keep].copy()
    for col in NESTED_COLS:
        kept[col] = [nested.get(i, {}).get(col) for i in kept.index]
    return kept


def best_marker_region(contig, start, end, markers):
    """Marker region with the largest overlap with contig:start..end, or None."""
    m = markers[(markers["contig"] == contig) & (markers["start"] <= end) &
                (markers["end"] >= start)]
    if not len(m):
        return None
    ov = m.apply(lambda r: overlap_bp(r["start"], r["end"], start, end), axis=1)
    return m.loc[ov.idxmax()]


def compare(spot_cands, mark_all):
    """mode_comparison rows and, per spot candidate, the marker edge columns."""
    rows, edges = [], {}
    for _, s in spot_cands.iterrows():
        s_start, s_end, how = spot_edges(s)
        row = {"spot_region": s["region_id"], "genome": s["genome"],
               "spot_category": s["category"], "spot_edge": how,
               "spot_start": s_start, "spot_end": s_end}
        b = best_marker_region(s["contig"], s_start, s_end, mark_all)
        if b is not None:
            e = {"marker_region": b["region_id"], "marker_start": int(b["start"]),
                 "marker_end": int(b["end"]), "marker_boundary_left": b["boundary_left"],
                 "marker_boundary_right": b["boundary_right"]}
            edges[s["region_id"]] = e
            row.update(e)
            row.update({"diff_left": int(b["start"]) - s_start,
                        "diff_right": int(b["end"]) - s_end})
        rows.append(row)
    return pd.DataFrame(rows), edges


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", required=True, help="run folder (with spots/ and/or markers/)")
    ap.add_argument("--modes", choices=["spots", "markers", "both"],
                    help="modes to combine (run_all.py passes the modes of this run, so stale "
                         "results of an earlier run are not mixed in); default: those present")
    ap.add_argument("--min-overlap", type=float, default=0.5,
                    help="a marker candidate is the same element as spot candidates covering "
                         "at least this fraction of it (default: 0.5)")
    ap.add_argument("--max-nested-frac", type=float, default=0.5,
                    help="such a marker candidate is still reported, as a nested element, "
                         "when it is at most this fraction of the length of the spot "
                         "candidate covering it and has a T4SS, relaxase or oriT of its own "
                         "(default: 0.5); this is what separates tandem elements")
    args = ap.parse_args()
    res = Path(args.results)
    out = res / "combined"
    out.mkdir(parents=True, exist_ok=True)

    spots, markers = res / "spots" / "final", res / "markers" / "final"
    have_s, have_m = (spots / "ice_candidates.tsv").exists(), (markers / "ice_candidates.tsv").exists()
    if args.modes:
        want_s, want_m = args.modes in ("spots", "both"), args.modes in ("markers", "both")
        if (want_s and not have_s) or (want_m and not have_m):
            sys.exit(f"Results for --modes {args.modes} missing in {res}")
        have_s, have_m = want_s, want_m
    if not (have_s or have_m):
        sys.exit(f"No spots/final or markers/final in {res}")
    read = lambda d, f: pd.read_csv(d / f, sep="\t")
    parts, fasta_dirs = [], {}
    stale = out / "mode_comparison.tsv"
    if stale.exists():
        stale.unlink()
    if have_s:
        spot_cands = read(spots, "ice_candidates.tsv").assign(source="spots")
        if have_m:
            cmp_, edges = compare(spot_cands, read(markers, "all_regions.tsv"))
            cmp_.to_csv(out / "mode_comparison.tsv", sep="\t", index=False)
            for col in MARKER_EDGE_COLS:
                spot_cands[col] = spot_cands["region_id"].map(
                    lambda r, c=col: edges.get(r, {}).get(c))
        parts.append(spot_cands)
        fasta_dirs["spots"] = spots / "ice_fasta"
    if have_m:
        mark_cands = read(markers, "ice_candidates.tsv").assign(source="markers")
        if have_s:
            mark_cands = new_marker_candidates(spot_cands, mark_cands, args.min_overlap,
                                               args.max_nested_frac)
            counts = mark_cands["nested_in"].value_counts()
            spot_cands["n_nested"] = spot_cands["region_id"].map(counts).fillna(0).astype(int)
        parts.append(mark_cands)
        fasta_dirs["markers"] = markers / "ice_fasta"

    combined = pd.concat(parts, ignore_index=True)
    combined.insert(1, "source", combined.pop("source"))
    for col in ("marker_start", "marker_end"):
        if col in combined:
            combined[col] = combined[col].astype("Int64")
    combined.to_csv(out / "ice_candidates.tsv", sep="\t", index=False)

    fasta_out = out / "ice_fasta"
    if fasta_out.exists():
        shutil.rmtree(fasta_out)
    fasta_out.mkdir()
    for _, r in combined.iterrows():
        shutil.copy(fasta_dirs[r["source"]] / f"{r['region_id']}.fasta", fasta_out)

    write_versions(out / "versions.txt", pandas=pd.__version__, min_overlap=args.min_overlap,
                   max_nested_frac=args.max_nested_frac,
                   modes="+".join(k for k, v in (("spots", have_s), ("markers", have_m)) if v))
    with open(out / "versions.txt", "a") as fh:
        for mode, d in (("spots", spots), ("markers", markers)):
            if (d / "versions.txt").exists():
                fh.write(f"\n# ===== {mode}/final/versions.txt =====\n{(d / 'versions.txt').read_text()}")

    n = combined["source"].value_counts().to_dict()
    n_nested = int(combined["nested_in"].notna().sum()) if "nested_in" in combined else 0
    print(f"combined candidates: {len(combined)} (from spots: {n.get('spots', 0)}, "
          f"{'added by' if have_s else 'from'} markers: {n.get('markers', 0)}"
          f"{f', of which nested in a spot candidate: {n_nested}' if n_nested else ''})")
    if have_s and have_m:
        found = cmp_["marker_region"].notna() if "marker_region" in cmp_ else pd.Series(dtype=bool)
        print(f"spot candidates also delineated by marker mode: {int(found.sum())} of {len(cmp_)}")
        if found.any():
            f = cmp_[found]
            for side in ("left", "right"):
                for method, g in f.groupby(f"marker_boundary_{side}"):
                    d = g[f"diff_{side}"].abs()
                    print(f"  {side} edges by {method}: n={len(g)}, |diff| median {d.median():.0f} bp, "
                          f"max {d.max():.0f} bp, exact {int((d == 0).sum())}")
    print(f"-> {out / 'ice_candidates.tsv'}, {fasta_out}/")


if __name__ == "__main__":
    main()
