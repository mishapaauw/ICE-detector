#!/usr/bin/env python
"""Score one benchmark species group against the ICEberg ground truth.

    python scripts/benchmark/score_species.py 1423_Bacillus_subtilis

Compares the ICE-detector calls for the group's focal genomes with the experimentally
validated elements in results/benchmark/ground_truth.tsv and writes
results/benchmark/<group_id>/scoring/:

    element_hits.tsv    one row per element per scored table (candidates / all_regions)
    miss_diagnosis.tsv  why an element is not hit in the final candidate table
    summary.tsv         one row for the group

Tables scored: combined/ice_candidates.tsv (what the tool actually reports),
<mode>/final/all_regions.tsv (every delineated region, before the evidence filter) as a
recall ceiling, and the same regions per mode (spots_regions, markers_regions) to show which
mode delineates an element better -- combined/ keeps the spot region when both modes find an
element, which can hide a better marker-mode boundary. A hit is a single candidate with >= 50% reciprocal overlap; `partial` means
>= 10% of the element or >= 1 kb. Comparator genomes are NOT verified negatives: their
candidates are counted for context only, never as false positives.
"""
import argparse
import sys
from pathlib import Path

from bench_common import (GIT_FIELDS, HIT_RECIPROCAL, OUT, compare, get_group,
                          git_version, load_truth, median, read_tsv, union_span, write_tsv)

HIT_FIELDS = ["table", "iceberg_id", "name", "type", "family", "focal_accession", "contig",
              "truth_start", "truth_end", "truth_length", "score_boundaries", "verdict",
              "hit", "partial", "best_region_id", "source", "cand_start", "cand_end",
              "cand_length", "overlap_bp", "frac_truth", "frac_cand", "jaccard",
              "delta_start", "delta_end", "delta_start_element", "delta_end_element",
              "n_overlapping", "union_start", "union_end", "union_frac_truth",
              "category", "evidence_count", "mobility_genes", "translocase_rule",
              "translocase_degenerate", "n_orfs", "spot_id",
              "boundary_left", "boundary_right", "dr_length", "trna_name", "trna_dist",
              "integrase_types", "relaxase_types", "conj_systems", "orit_profiles"]
MISS_FIELDS = ["iceberg_id", "name", "focal_accession", "contig", "truth_start", "truth_end",
               "truth_length", "diagnosis", "detail", "all_regions_verdict",
               "nearest_region_id", "nearest_source", "nearest_start", "nearest_end",
               "nearest_frac_truth", "nearest_frac_cand", "nearest_category",
               "nearest_evidence_count", "nearest_mobility_genes", "nearest_evidence"]
SUMMARY_FIELDS = ["group_id", "species", "n_genomes", "n_focal", "n_comparators", "run_mode",
                  "n_elements", "n_hit", "n_partial_only", "n_missed", "hit_rate",
                  "n_hit_all_regions", "n_hit_spots_regions", "n_hit_markers_regions",
                  "median_jaccard", "median_abs_delta_start",
                  "median_abs_delta_end", "median_abs_delta_start_element",
                  "median_abs_delta_end_element", "n_candidates_focal",
                  "n_candidates_comparators", "n_candidates_total",
                  "run_commit", "run_dirty"] + GIT_FIELDS
EVIDENCE_COLS = ["t4ss", "relaxase", "orit", "translocase", "integrase", "trna",
                 "gc_atypical", "dr"]


def segments(row):
    """Candidate intervals: more than one when the region wraps a circular origin."""
    coords = row.get("coordinates") or ""
    if ".." in coords:
        return [tuple(int(x) for x in part.split("..")) for part in coords.split(",")]
    return [(int(row["start"]), int(row["end"]))]


def load_candidates(rundir, modes):
    """{table name: [candidate rows]} for the two scored tables."""
    tables = {}
    final = Path(rundir) / "combined" / "ice_candidates.tsv"
    if not final.exists():
        sys.exit(f"[score] no run output: {final} (run run_species.py first)")
    tables["candidates"] = read_tsv(final)
    regions = []
    for mode in modes:
        path = Path(rundir) / mode / "final" / "all_regions.tsv"
        if path.exists():
            for r in read_tsv(path):
                r.setdefault("source", mode)
                r["source"] = r["source"] or mode
                regions.append(r)
    tables["all_regions"] = regions
    for mode in modes:                      # per-mode, to see which mode delineates better
        tables[f"{mode}_regions"] = [r for r in regions if r["source"] == mode]
    return tables


def score_element(truth, candidates):
    """Best candidate and union statistics for one element; candidates are same-contig."""
    scored = []
    for c in candidates:
        segs = segments(c)
        stats = compare(truth["coord_start"], truth["coord_end"],
                        int(c["start"]), int(c["end"]), segments=segs)
        if stats["overlap_bp"] > 0:
            scored.append((stats, c, segs))
    if not scored:
        return None, [], None
    # Rank by the hit rule first, then by jaccard: ranking by raw overlap_bp would always
    # pick the region that merely swallows the element (a 569 kb spot region over a 143 kb
    # ICE) over the one that actually corresponds to it, and since hit/partial are read off
    # the selected candidate, an element with a qualifying candidate was scored as a miss.
    scored.sort(key=lambda t: (t[0]["hit"], t[0]["jaccard"], t[0]["overlap_bp"]), reverse=True)
    overlapping = [(s, e) for _, _, segs in scored for s, e in segs]
    return scored[0], scored, union_span(overlapping)


def element_row(table, truth, best, scored, union):
    row = {"table": table, "iceberg_id": truth["iceberg_id"], "name": truth["name"],
           "type": truth["type"], "family": truth["family"],
           "focal_accession": truth["focal_accession"], "contig": truth["contig"],
           "truth_start": truth["coord_start"], "truth_end": truth["coord_end"],
           "truth_length": truth["coord_end"] - truth["coord_start"] + 1,
           "score_boundaries": truth["score_boundaries"], "n_overlapping": len(scored)}
    if best is None:
        row.update({"verdict": "missed", "hit": False, "partial": False, "overlap_bp": 0,
                    "frac_truth": 0.0, "frac_cand": 0.0, "jaccard": 0.0})
        return row
    stats, c, _ = best
    row.update({k: stats[k] for k in ("overlap_bp", "frac_truth", "frac_cand", "jaccard",
                                      "hit", "partial")})
    row["verdict"] = "hit" if stats["hit"] else ("partial" if stats["partial"] else "trace")
    row.update({
        "best_region_id": c.get("region_id", ""), "source": c.get("source", ""),
        "cand_start": c["start"], "cand_end": c["end"],
        "cand_length": int(c["end"]) - int(c["start"]) + 1,
        "category": c.get("category", ""), "evidence_count": c.get("evidence_count", ""),
        "mobility_genes": c.get("mobility_genes", ""),
        "translocase_rule": c.get("translocase_rule", ""),
        "translocase_degenerate": c.get("translocase_degenerate", ""),
        "n_orfs": c.get("n_orfs", ""),
        "spot_id": c.get("spot_id", ""), "boundary_left": c.get("boundary_left", ""),
        "boundary_right": c.get("boundary_right", ""), "dr_length": c.get("dr_length", ""),
        "trna_name": c.get("trna_name", ""), "trna_dist": c.get("trna_dist", ""),
        "integrase_types": c.get("integrase_types", ""),
        "relaxase_types": c.get("relaxase_types", ""),
        "conj_systems": c.get("conj_systems", ""), "orit_profiles": c.get("orit_profiles", ""),
    })
    if union:
        u_start, u_end, _ = union
        ov = sum(max(0, min(truth["coord_end"], e) - max(truth["coord_start"], s) + 1)
                 for _, _, segs in scored for s, e in segs)
        row.update({"union_start": u_start, "union_end": u_end,
                    "union_frac_truth": round(min(1.0, ov / row["truth_length"]), 4)})
    if truth["score_boundaries"]:
        row["delta_start"], row["delta_end"] = stats["delta_start"], stats["delta_end"]
        if c.get("element_start") and c.get("element_end"):
            row["delta_start_element"] = int(float(c["element_start"])) - truth["coord_start"]
            row["delta_end_element"] = int(float(c["element_end"])) - truth["coord_end"]
    return row


def diagnose(truth, cand_row, region_row, scored_regions):
    """Why the final candidate table has no hit for this element."""
    detail, diagnosis = "", ""
    if region_row.get("hit"):
        diagnosis = "filtered_out"
        detail = (f"delineated in all_regions ({region_row['best_region_id']}, jaccard "
                  f"{region_row['jaccard']}) but not in ice_candidates.tsv: category "
                  f"{region_row.get('category', '')}, evidence {region_row.get('evidence_count', '')}")
    elif cand_row["n_overlapping"] == 0 and region_row["n_overlapping"] == 0:
        diagnosis, detail = "not_detected", "no region overlaps the element at all"
    elif cand_row["n_overlapping"] >= 2 and float(cand_row.get("union_frac_truth") or 0) >= 0.5:
        diagnosis = "split"
        detail = (f"{cand_row['n_overlapping']} candidates together cover "
                  f"{cand_row['union_frac_truth']} of the element, none >= "
                  f"{HIT_RECIPROCAL} reciprocally")
    elif cand_row.get("frac_truth", 0) and float(cand_row["frac_truth"]) >= HIT_RECIPROCAL \
            and float(cand_row["frac_cand"]) < HIT_RECIPROCAL:
        contained = float(cand_row["frac_truth"]) >= 0.9
        if contained and not truth["score_boundaries"]:
            # ICEberg's record is a fragment of the real element ("partial ICE sequence"),
            # so a larger candidate containing all of it is not necessarily too large.
            diagnosis = "contains_partial_record"
            detail = (f"candidate {cand_row['best_region_id']} contains "
                      f"{cand_row['frac_truth']} of a partial ICEberg record "
                      f"({cand_row['truth_length']} bp of a larger element); "
                      f"candidate is {cand_row['cand_length']} bp -- "
                      f"not scorable on boundaries")
        else:
            diagnosis = "merged"
            detail = (f"candidate {cand_row['best_region_id']} contains the element but is "
                      f"{cand_row['cand_length']} bp vs {cand_row['truth_length']} bp "
                      f"(element covers {cand_row['frac_cand']} of it)")
    else:
        diagnosis = "partial_overlap"
        detail = (f"best candidate covers {cand_row.get('frac_truth', 0)} of the element and "
                  f"the element covers {cand_row.get('frac_cand', 0)} of it")
    best = scored_regions[0] if scored_regions else None
    evidence = ""
    if best:
        evidence = "+".join(k for k in EVIDENCE_COLS if best[1].get(k) == "True")
    return {
        "iceberg_id": truth["iceberg_id"], "name": truth["name"],
        "focal_accession": truth["focal_accession"], "contig": truth["contig"],
        "truth_start": truth["coord_start"], "truth_end": truth["coord_end"],
        "truth_length": truth["coord_end"] - truth["coord_start"] + 1,
        "diagnosis": diagnosis, "detail": detail,
        "all_regions_verdict": region_row["verdict"],
        "nearest_region_id": region_row.get("best_region_id", ""),
        "nearest_source": region_row.get("source", ""),
        "nearest_start": region_row.get("cand_start", ""),
        "nearest_end": region_row.get("cand_end", ""),
        "nearest_frac_truth": region_row.get("frac_truth", ""),
        "nearest_frac_cand": region_row.get("frac_cand", ""),
        "nearest_category": region_row.get("category", ""),
        "nearest_evidence_count": region_row.get("evidence_count", ""),
        "nearest_mobility_genes": region_row.get("mobility_genes", ""),
        "nearest_evidence": evidence,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("group_id")
    ap.add_argument("--outroot", default=str(OUT))
    args = ap.parse_args()

    group = get_group(args.group_id)
    truth = load_truth(args.group_id)
    if not truth:
        sys.exit(f"[score] no scorable ground-truth element for {args.group_id}")
    base = Path(args.outroot) / args.group_id
    # run_mode "single" (one genome, no pangenome) writes its regions under markers/, like
    # any marker-mode run; only the annotation step differs.
    run_mode = "markers" if group["run_mode"] == "single" else group["run_mode"]
    modes = ["spots", "markers"] if run_mode == "both" else [run_mode]
    tables = load_candidates(base / "run", modes)
    focal = set(group["focal"])

    n_focal_cands = sum(1 for c in tables["candidates"] if c["genome"] in focal)
    n_comp_cands = len(tables["candidates"]) - n_focal_cands

    hits, misses = [], []
    for t in sorted(truth, key=lambda r: r["iceberg_id"]):
        rows = {}
        for name, cands in tables.items():
            same = [c for c in cands
                    if c["genome"] == t["focal_accession"] and c["contig"] == t["contig"]]
            best, scored, union = score_element(t, same)
            rows[name] = (element_row(name, t, best, scored, union), scored)
            hits.append(rows[name][0])
        cand_row, _ = rows["candidates"]
        region_row, region_scored = rows["all_regions"]
        if not cand_row["hit"]:
            misses.append(diagnose(t, cand_row, region_row, region_scored))
        mark = {"hit": "HIT ", "partial": "part", "trace": "trac", "missed": "MISS"}[
            cand_row["verdict"]]
        deltas = ""
        if cand_row.get("delta_start") is not None and cand_row.get("best_region_id"):
            deltas = (f"  dstart {cand_row.get('delta_start', ''):+}"
                      f"  dend {cand_row.get('delta_end', ''):+}")
        print(f"[score] {mark} {t['iceberg_id']:>6} {t['name'][:28]:<28} "
              f"jaccard {cand_row['jaccard']:<6}{deltas}  "
              f"{cand_row.get('category', '-')} "
              f"({cand_row.get('evidence_count', '-')}/{len(EVIDENCE_COLS)})")

    cand_rows = [h for h in hits if h["table"] == "candidates"]
    region_rows = [h for h in hits if h["table"] == "all_regions"]
    scorable = [h for h in cand_rows if h["score_boundaries"] and h["hit"]]
    summary = {
        "group_id": args.group_id, "species": group["species"],
        "n_genomes": group["n_genomes"], "n_focal": group["n_focal"],
        "n_comparators": group["n_comparators"], "run_mode": group["run_mode"],
        "n_elements": len(cand_rows),
        "n_hit": sum(1 for h in cand_rows if h["hit"]),
        "n_partial_only": sum(1 for h in cand_rows if not h["hit"] and h["partial"]),
        "n_missed": sum(1 for h in cand_rows if not h["partial"]),
        "hit_rate": round(sum(1 for h in cand_rows if h["hit"]) / len(cand_rows), 3),
        "n_hit_all_regions": sum(1 for h in region_rows if h["hit"]),
        "n_hit_spots_regions": sum(1 for h in hits
                                   if h["table"] == "spots_regions" and h["hit"]),
        "n_hit_markers_regions": sum(1 for h in hits
                                     if h["table"] == "markers_regions" and h["hit"]),
        "median_jaccard": median([h["jaccard"] for h in cand_rows]),
        "median_abs_delta_start": median([abs(h["delta_start"]) for h in scorable
                                          if h.get("delta_start") is not None]),
        "median_abs_delta_end": median([abs(h["delta_end"]) for h in scorable
                                        if h.get("delta_end") is not None]),
        "median_abs_delta_start_element": median([abs(h["delta_start_element"]) for h in scorable
                                                  if h.get("delta_start_element") is not None]),
        "median_abs_delta_end_element": median([abs(h["delta_end_element"]) for h in scorable
                                                if h.get("delta_end_element") is not None]),
        "n_candidates_focal": n_focal_cands, "n_candidates_comparators": n_comp_cands,
        "n_candidates_total": len(tables["candidates"]),
    }
    run_info = base / "run_info.tsv"
    if run_info.exists():                 # the code that produced the run being scored
        ri = read_tsv(run_info)[0]
        summary["run_commit"] = ri.get("icedetector_commit_short", "")
        summary["run_dirty"] = ri.get("icedetector_dirty", "")
    summary.update(git_version())         # the code that produced this score
    scoring = base / "scoring"
    scoring.mkdir(parents=True, exist_ok=True)
    write_tsv(scoring / "element_hits.tsv", hits, HIT_FIELDS)
    write_tsv(scoring / "miss_diagnosis.tsv", misses, MISS_FIELDS)
    write_tsv(scoring / "summary.tsv", [summary], SUMMARY_FIELDS)
    print(f"[score] {args.group_id}: {summary['n_hit']}/{summary['n_elements']} hit "
          f"({summary['n_partial_only']} partial, {summary['n_missed']} missed); "
          f"{summary['n_hit_all_regions']}/{summary['n_elements']} hit in all_regions")
    print(f"[score] candidates: {n_focal_cands} in focal genome(s), {n_comp_cands} in "
          f"comparators (unlabelled, not false positives)")
    print(f"[score] wrote {scoring}/element_hits.tsv, miss_diagnosis.tsv, summary.tsv")


if __name__ == "__main__":
    main()
