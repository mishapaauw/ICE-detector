#!/usr/bin/env python
"""Compare spot-mode and marker-mode results; write a combined candidate table.

Spot-mode candidates serve as positive controls for marker mode: each should be
found by marker mode (if it has >= 2 marker types), with similar edges. The spot
edge used is the DR pair (element_start/element_end) when spot mode found one,
otherwise the region edges.

Inputs (from a run with --mode both): <results>/final/ and <results>/markers/final/
Outputs (in --outdir, default <results>/final):
  mode_comparison.tsv   one row per spot candidate: overlapping marker region,
                        edges, boundary methods, diff_left/diff_right
                        (marker edge - spot edge, bp; negative left / positive
                        right = marker region is larger)
  combined_candidates.tsv  all spot candidates plus the marker candidates that
                        overlap no spot candidate (column mode = spots / markers)
"""
import argparse
from pathlib import Path

import pandas as pd


def overlapping(row, regions):
    m = regions[(regions["contig"] == row["contig"]) & (regions["start"] <= row["end"]) &
                (regions["end"] >= row["start"])]
    return m


def compare(spot_cands, markers):
    rows = []
    for _, s in spot_cands.iterrows():
        has_dr = pd.notna(s.get("element_start")) and s.get("dr") in (True, "True")
        s_start = int(s["element_start"]) if has_dr else int(s["start"])
        s_end = int(s["element_end"]) if has_dr else int(s["end"])
        row = {"spot_region": s["region_id"], "genome": s["genome"],
               "spot_category": s["category"], "spot_edge": "dr" if has_dr else "region",
               "spot_start": s_start, "spot_end": s_end}
        m = overlapping({"contig": s["contig"], "start": s_start, "end": s_end}, markers)
        if len(m):
            # the marker region with the largest overlap
            ov = m.apply(lambda r: min(r["end"], s_end) - max(r["start"], s_start), axis=1)
            b = m.loc[ov.idxmax()]
            row.update({"marker_region": b["region_id"], "marker_start": int(b["start"]),
                        "marker_end": int(b["end"]), "boundary_left": b["boundary_left"],
                        "boundary_right": b["boundary_right"],
                        "diff_left": int(b["start"]) - s_start,
                        "diff_right": int(b["end"]) - s_end})
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", required=True, help="run folder made with --mode both")
    ap.add_argument("-o", "--outdir", help="default: <results>/final")
    args = ap.parse_args()
    res = Path(args.results)
    out = Path(args.outdir) if args.outdir else res / "final"
    out.mkdir(parents=True, exist_ok=True)

    spot_all = pd.read_csv(res / "final" / "all_regions.tsv", sep="\t")
    spot_cands = pd.read_csv(res / "final" / "ice_candidates.tsv", sep="\t")
    mark_all = pd.read_csv(res / "markers" / "final" / "all_regions.tsv", sep="\t")
    mark_cands = pd.read_csv(res / "markers" / "final" / "ice_candidates.tsv", sep="\t")

    cmp_ = compare(spot_cands, mark_all)
    cmp_.to_csv(out / "mode_comparison.tsv", sep="\t", index=False)

    spot_ids = set(spot_cands["region_id"])
    new = mark_cands[mark_cands["spot_region_overlap"].fillna("").map(
        lambda s: not (set(s.split(";")) & spot_ids))]
    combined = pd.concat([spot_cands.assign(mode="spots"), new.assign(mode="markers")],
                         ignore_index=True)
    combined.insert(1, "mode", combined.pop("mode"))
    combined.to_csv(out / "combined_candidates.tsv", sep="\t", index=False)

    found = cmp_["marker_region"].notna() if "marker_region" in cmp_ else pd.Series(False)
    print(f"spot candidates found by marker mode: {found.sum()} of {len(cmp_)}")
    if found.any():
        f = cmp_[found]
        for side in ("left", "right"):
            for method, g in f.groupby(f"boundary_{side}"):
                d = g[f"diff_{side}"].abs()
                print(f"  {side} edges by {method}: n={len(g)}, |diff| median {d.median():.0f} bp, "
                      f"max {d.max():.0f} bp, exact {int((d == 0).sum())}")
    print(f"marker candidates not overlapping a spot candidate: {len(new)}")
    print(f"-> {out / 'mode_comparison.tsv'}, {out / 'combined_candidates.tsv'}")


if __name__ == "__main__":
    main()
