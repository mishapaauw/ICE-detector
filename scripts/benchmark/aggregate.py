#!/usr/bin/env python
"""Aggregate the per-group benchmark scores into one set of tables and a printed summary.

    python scripts/benchmark/aggregate.py

Reads results/benchmark/<group_id>/scoring/ for every group that finished and writes, in
results/benchmark/:
    element_hits_all.tsv     every element x scored table, all groups
    miss_diagnosis_all.tsv   every element the final candidate table does not hit
    benchmark_summary.tsv    one row per group
    breakdowns.tsv           hit rate by assembly level, element size, mode and boundary type

Sensitivity and boundary accuracy only: comparator genomes are not verified negatives.
"""
import argparse
from collections import Counter, defaultdict

from bench_common import (GROUPS_TSV, MANIFEST, OUT, git_version, load_groups, load_truth,
                          median, read_tsv, write_tsv)

SIZE_BINS = [(0, 20_000, "<20 kb"), (20_000, 50_000, "20-50 kb"),
             (50_000, 100_000, "50-100 kb"), (100_000, 10**12, ">100 kb")]


def size_bin(length):
    for lo, hi, label in SIZE_BINS:
        if lo <= length < hi:
            return label
    return "?"


def rate(hit, total):
    return f"{hit}/{total}" + (f" ({hit / total:.0%})" if total else "")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", default=str(OUT))
    args = ap.parse_args()

    groups = load_groups()
    hits, misses, summaries, missing = [], [], [], []
    for g in groups:
        d = OUT / g["group_id"] / "scoring"
        if not (d / "summary.tsv").exists():
            if g["run_mode"] != "blocked":   # "single" groups do run
                missing.append(g["group_id"])
            continue
        for row in read_tsv(d / "element_hits.tsv"):
            row["group_id"] = g["group_id"]
            row["species"] = g["species"]
            hits.append(row)
        if (d / "miss_diagnosis.tsv").exists():
            for row in read_tsv(d / "miss_diagnosis.tsv"):
                row["group_id"] = g["group_id"]
                row["species"] = g["species"]
                misses.append(row)
        summaries.append(read_tsv(d / "summary.tsv")[0])

    if not summaries:
        raise SystemExit("[aggregate] no scored group found; run run_all_species.py first")

    cand = [h for h in hits if h["table"] == "candidates"]
    regions = [h for h in hits if h["table"] == "all_regions"]
    spots = [h for h in hits if h["table"] == "spots_regions"]
    markers = [h for h in hits if h["table"] == "markers_regions"]
    yes = lambda rows: sum(1 for r in rows if r["hit"] == "True")          # noqa: E731
    n = len(cand)

    # breakdowns -----------------------------------------------------------------------
    manifest = {r["accession"]: r for r in read_tsv(MANIFEST) if r["role"] == "focal"}
    truth = {(t["iceberg_id"], t["focal_accession"]): t for t in load_truth()}
    rows = []

    def add(dimension, value, subset):
        rows.append({"dimension": dimension, "value": value, "n_elements": len(subset),
                     "n_hit": yes(subset),
                     "hit_rate": round(yes(subset) / len(subset), 3) if subset else "",
                     "median_jaccard": median([float(r["jaccard"]) for r in subset])})

    by = defaultdict(list)
    for r in cand:
        key = (r["iceberg_id"], r["focal_accession"])
        t = truth.get(key)
        by[("assembly_level", manifest[r["focal_accession"]]["assembly_level"])].append(r)
        by[("element_size", size_bin(int(r["truth_length"])))].append(r)
        by[("type", t["type"] if t else "?")].append(r)
        by[("source_of_call", r["source"] or "none")].append(r)
        if r["boundary_left"] or r["boundary_right"]:
            by[("marker_boundary", f"{r['boundary_left']}/{r['boundary_right']}")].append(r)
        by[("score_boundaries", r["score_boundaries"])].append(r)
    for (dim, val), subset in sorted(by.items()):
        add(dim, val, subset)

    out = OUT
    write_tsv(out / "element_hits_all.tsv", hits, ["group_id", "species"] + [
        k for k in hits[0] if k not in ("group_id", "species")])
    if misses:
        write_tsv(out / "miss_diagnosis_all.tsv", misses, ["group_id", "species"] + [
            k for k in misses[0] if k not in ("group_id", "species")])
    write_tsv(out / "benchmark_summary.tsv", summaries, list(summaries[0]))
    write_tsv(out / "breakdowns.tsv", rows,
              ["dimension", "value", "n_elements", "n_hit", "hit_rate", "median_jaccard"])

    # printed summary ------------------------------------------------------------------
    scorable = [r for r in cand if r["score_boundaries"] == "True" and r["hit"] == "True"]
    print(f"[aggregate] {len(summaries)} group(s) scored, {n} element(s)"
          + (f"; NOT scored yet: {len(missing)} group(s)" if missing else ""))
    print(f"[aggregate] hits (reciprocal >= 50%)      {rate(yes(cand), n)}")
    print(f"[aggregate]   in all_regions (ceiling)    {rate(yes(regions), n)}")
    print(f"[aggregate]   spot regions                {rate(yes(spots), len(spots))}")
    print(f"[aggregate]   marker regions              {rate(yes(markers), len(markers))}")
    print(f"[aggregate] partial (>=10% or >=1 kb)     "
          f"{rate(sum(1 for r in cand if r['partial'] == 'True'), n)}")
    print(f"[aggregate] not overlapped at all         "
          f"{rate(sum(1 for r in cand if r['verdict'] == 'missed'), n)}")
    print(f"[aggregate] median jaccard                "
          f"{median([float(r['jaccard']) for r in cand])}")
    print(f"[aggregate] median |delta start| (hits)   "
          f"{median([abs(int(r['delta_start'])) for r in scorable if r['delta_start']])} bp")
    print(f"[aggregate] median |delta end| (hits)     "
          f"{median([abs(int(r['delta_end'])) for r in scorable if r['delta_end']])} bp")
    print(f"[aggregate] diagnoses: {dict(Counter(m['diagnosis'] for m in misses))}")
    print(f"[aggregate] categories: "
          f"{dict(Counter(r['category'] for r in cand if r['category']))}")
    print(f"[aggregate] wrote {out}/benchmark_summary.tsv, element_hits_all.tsv, "
          f"miss_diagnosis_all.tsv, breakdowns.tsv (code: "
          f"{git_version()['icedetector_describe']})")
    if missing:
        print(f"[aggregate] groups without scores: {missing}")


if __name__ == "__main__":
    main()
