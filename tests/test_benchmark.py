"""Unit tests for the ICEberg benchmark scripts (scripts/benchmark/).

Synthetic coordinates only: no genomes, no pipeline run, no network.
"""
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "benchmark"))

import bench_common as bc  # noqa: E402
from make_ground_truth import resolve_contig  # noqa: E402
from score_species import diagnose, score_element, element_row, segments  # noqa: E402


# --- overlap maths -------------------------------------------------------------------

def test_overlap_bp_inclusive():
    assert bc.overlap_bp(100, 200, 150, 250) == 51      # 150..200
    assert bc.overlap_bp(100, 200, 200, 300) == 1       # touching at one base
    assert bc.overlap_bp(100, 200, 201, 300) == 0
    assert bc.overlap_bp(100, 200, 100, 200) == 101


def test_compare_identical_is_a_hit():
    s = bc.compare(1000, 2000, 1000, 2000)
    assert s["hit"] and s["frac_truth"] == 1.0 and s["jaccard"] == 1.0
    assert s["delta_start"] == 0 and s["delta_end"] == 0


def test_reciprocal_rule_at_the_50_percent_edge():
    # Candidate inside the element, covering 51% of it: both fractions >= 0.5 -> hit.
    assert bc.compare(1, 1000, 1, 510)["hit"] is True
    assert bc.compare(1, 1000, 1, 510)["frac_truth"] == 0.51
    assert bc.compare(1, 1000, 1, 510)["frac_cand"] == 1.0
    # Just under half of the element -> not a hit, however exact the candidate.
    assert bc.compare(1, 1000, 1, 499)["hit"] is False
    # Element inside a candidate twice its size: frac_cand 0.5 exactly -> hit (>=).
    assert bc.compare(1, 1000, 1, 2000)["hit"] is True
    # Element inside a candidate 10x its size -> frac_cand 0.1, not a hit.
    assert bc.compare(1, 1000, 1, 10000)["hit"] is False


def test_signed_boundary_deltas():
    s = bc.compare(1000, 2000, 900, 2100)
    assert s["delta_start"] == -100 and s["delta_end"] == 100
    s = bc.compare(1000, 2000, 1100, 1900)
    assert s["delta_start"] == 100 and s["delta_end"] == -100


def test_compare_uses_segments_of_a_wrapped_region():
    # Region wrapping a circular origin: 9500..10000 + 1..500 on a 10 kb contig.
    s = bc.compare(1, 400, 9500, 500, segments=[(9500, 10000), (1, 500)])
    assert s["overlap_bp"] == 400 and s["frac_truth"] == 1.0
    assert s["frac_cand"] == round(400 / 1001, 4)


def test_union_span_merges_adjacent_intervals():
    assert bc.union_span([(100, 200), (201, 300)]) == (100, 300, 201)
    assert bc.union_span([(100, 200), (500, 600)]) == (100, 600, 202)
    assert bc.union_span([]) is None


def test_median():
    assert bc.median([3, 1, 2]) == 2
    assert bc.median([1, 2, 3, 4]) == 2.5
    assert bc.median([]) == ""


# --- candidate parsing ---------------------------------------------------------------

def test_segments_reads_wrapped_coordinates():
    assert segments({"start": "100", "end": "200"}) == [(100, 200)]
    assert segments({"start": "9500", "end": "500",
                     "coordinates": "9500..10000,1..500"}) == [(9500, 10000), (1, 500)]


# --- verdicts ------------------------------------------------------------------------

def candidate(region_id, start, end, **kw):
    row = {"region_id": region_id, "start": str(start), "end": str(end), "genome": "G",
           "contig": "c1", "source": "spots", "category": "ICE", "evidence_count": "5"}
    row.update({k: str(v) for k, v in kw.items()})
    return row


TRUTH = {"iceberg_id": "1", "name": "ICEtest", "type": "ICE", "family": "f",
         "focal_accession": "G", "contig": "c1", "coord_start": 1000, "coord_end": 11000,
         "score_boundaries": True}


def row_for(cands, truth=TRUTH, table="candidates"):
    best, scored, union = score_element(truth, cands)
    return element_row(table, truth, best, scored, union), scored


def test_best_candidate_is_the_one_with_most_overlap():
    cands = [candidate("small", 1000, 2000), candidate("big", 900, 11100)]
    row, _ = row_for(cands)
    assert row["best_region_id"] == "big" and row["hit"] is True
    assert row["n_overlapping"] == 2


def test_split_element_is_diagnosed_as_split_not_missed():
    # Two candidates, each 40% of the element, together 80%: no single reciprocal hit.
    cands = [candidate("left", 1000, 5000), candidate("right", 7000, 11000)]
    cand_row, _ = row_for(cands)
    assert cand_row["hit"] is False and cand_row["partial"] is True
    assert cand_row["union_frac_truth"] >= 0.5
    d = diagnose(TRUTH, cand_row, cand_row, [])
    assert d["diagnosis"] == "split"


def test_merged_element_is_diagnosed_as_merged():
    cands = [candidate("huge", 1, 150000)]
    cand_row, _ = row_for(cands)
    assert cand_row["frac_truth"] == 1.0 and cand_row["hit"] is False
    d = diagnose(TRUTH, cand_row, cand_row, [])
    assert d["diagnosis"] == "merged"


def test_partial_iceberg_record_inside_a_candidate_is_not_called_merged():
    # ICEberg stores a fragment of the real element: a bigger candidate is not a tool error.
    truth = dict(TRUTH, score_boundaries=False)
    cand_row, _ = row_for([candidate("r", 500, 40000)], truth=truth)
    assert cand_row["frac_truth"] == 1.0 and cand_row["hit"] is False
    assert diagnose(truth, cand_row, cand_row, [])["diagnosis"] == "contains_partial_record"
    # ... but with full coordinates the same geometry is still a merge.
    cand_row, _ = row_for([candidate("r", 500, 40000)])
    assert diagnose(TRUTH, cand_row, cand_row, [])["diagnosis"] == "merged"


def test_element_absent_is_not_detected():
    cand_row, _ = row_for([])
    assert cand_row["verdict"] == "missed" and cand_row["n_overlapping"] == 0
    d = diagnose(TRUTH, cand_row, cand_row, [])
    assert d["diagnosis"] == "not_detected"


def test_hit_in_all_regions_but_not_in_candidates_is_filtered_out():
    cand_row, _ = row_for([])
    region_row, scored = row_for([candidate("r1", 1000, 11000, evidence_count="1",
                                            category="none")], table="all_regions")
    d = diagnose(TRUTH, cand_row, region_row, scored)
    assert d["diagnosis"] == "filtered_out"
    assert "evidence 1" in d["detail"]


def test_boundary_deltas_are_blank_when_boundaries_are_not_scored():
    truth = dict(TRUTH, score_boundaries=False)
    row, _ = row_for([candidate("r", 1000, 11000)], truth=truth)
    assert row["hit"] is True
    assert "delta_start" not in row and "delta_end" not in row


def test_dr_refined_element_edges_give_their_own_deltas():
    row, _ = row_for([candidate("r", 1000, 11000, element_start="990.0",
                                element_end="11010.0")])
    assert row["delta_start"] == 0 and row["delta_start_element"] == -10
    assert row["delta_end_element"] == 10


# --- contig resolution ---------------------------------------------------------------

LENGTHS = {"chrom": 6_000_000, "plasmid": 100_000}


def test_contig_resolution_prefers_a_header_match():
    row = {"host_accession": "chrom", "assembly_gca": "GCA_1", "coord_end": "500"}
    assert resolve_contig(row, LENGTHS, {}) == ("chrom", "header_match")


def test_contig_resolution_uses_the_only_contig_long_enough():
    row = {"host_accession": "NC_9.1", "assembly_gca": "GCA_1", "coord_end": "5000000"}
    assert resolve_contig(row, LENGTHS, {}) == ("chrom", "length_unique")


def test_contig_resolution_is_unresolved_when_several_contigs_fit():
    row = {"host_accession": "NC_9.1", "assembly_gca": "GCA_1", "coord_end": "50000"}
    contig, how = resolve_contig(row, LENGTHS, {})
    assert contig == "" and how.startswith("unresolved")


def test_contig_resolution_takes_the_curated_map_first():
    row = {"host_accession": "NC_9.1", "assembly_gca": "GCA_1", "coord_end": "50000"}
    got = resolve_contig(row, LENGTHS, {("NC_9.1", "GCA_1"): "plasmid"})
    assert got == ("plasmid", "curated_map")


def test_curated_map_that_contradicts_the_coordinates_fails_loudly():
    row = {"host_accession": "NC_9.1", "assembly_gca": "GCA_1", "coord_end": "5000000"}
    with pytest.raises(SystemExit):
        resolve_contig(row, LENGTHS, {("NC_9.1", "GCA_1"): "plasmid"})


def test_single_contig_assembly_needs_no_map():
    row = {"host_accession": "NC_9.1", "assembly_gca": "GCA_1", "coord_end": "1000"}
    assert resolve_contig(row, {"only": 2_000_000}, {}) == ("only", "single_contig")


def test_committed_accession_map_covers_the_known_multi_contig_cases():
    m = bc.load_accession_map()
    assert m[("NC_014923.1", "GCA_000185905.1")] == "CP002447.1"
    assert m[("NC_003888.3", "GCA_000203835.1")] == "AL645882.2"


# --- best-match ranking (tandem elements) ---------------------------------------------

def _cand(rid, start, end, **kw):
    c = {"region_id": rid, "genome": "g", "contig": "c", "start": str(start), "end": str(end),
         "category": "ICE", "evidence_count": "5", "source": "spots"}
    c.update({k: str(v) for k, v in kw.items()})
    return c


def test_a_matching_candidate_outranks_one_that_merely_swallows_the_element():
    """B. petrii: a 569 kb spot region covers ICE-GI2 whole, but a 247 kb marker candidate
    is the one that corresponds to it. Ranking by raw overlap_bp picked the big region and
    scored the element as a partial, hiding a genuine hit."""
    truth = {"coord_start": 1350129, "coord_end": 1493558}
    swallow = _cand("RGP_0", 1026708, 1595424)
    match = _cand("MRK_3", 1368587, 1562633, source="markers")
    best, scored, _ = score_element(truth, [swallow, match])
    assert best[1]["region_id"] == "MRK_3"
    assert best[0]["hit"] is True
    assert len(scored) == 2                      # both still reported as overlapping
    # the swallowing region on its own is only a partial
    only_big, _, _ = score_element(truth, [swallow])
    assert only_big[0]["hit"] is False and only_big[0]["partial"] is True


def test_ranking_falls_back_to_jaccard_when_nothing_hits():
    truth = {"coord_start": 1000, "coord_end": 2000}
    near = _cand("A", 1500, 2600)                # jaccard 0.31
    far = _cand("B", 1, 1200)                    # jaccard 0.08
    best, _, _ = score_element(truth, [far, near])
    assert best[1]["region_id"] == "A" and best[0]["hit"] is False
