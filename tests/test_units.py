"""Fast unit tests for the pipeline scripts (no external tools needed).

Run inside the ICE-detector env:  pytest
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import annotate_genomes
import build_table
import common
import extract_regions
import filter_integrase_hits
import gc_content
import make_fasta_list
import pick_translation_table
import summarize_orit

ROOT = Path(__file__).resolve().parents[1]


# --- make_fasta_list ---------------------------------------------------------

def write_fasta(path, records):
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))


def test_fasta_list_marks_contigs_circular(tmp_path):
    write_fasta(tmp_path / "g1.fasta", [("c1", "ACGT"), ("c2", "ACGT")])
    write_fasta(tmp_path / "g2.fasta", [("c3", "ACGT")])
    rows = make_fasta_list.build_list(tmp_path)
    assert [r[0] for r in rows] == ["g1", "g2"]
    assert rows[0][2:] == ["c1", "c2"]
    assert make_fasta_list.build_list(tmp_path, circular=False)[0][2:] == []


def test_fasta_list_rejects_duplicate_contig_names(tmp_path):
    write_fasta(tmp_path / "g1.fasta", [("contig_1", "ACGT")])
    write_fasta(tmp_path / "g2.fasta", [("contig_1", "ACGT")])
    with pytest.raises(SystemExit, match="unique"):
        make_fasta_list.build_list(tmp_path)


def test_contig_report_lists_every_contig(tmp_path):
    inp = tmp_path / "in"
    inp.mkdir()
    write_fasta(inp / "g1.fna", [("p1", "ACGT"), ("chr1", "ACGTACGTAC\nGTAC"), ("p2", "AC")])
    write_fasta(inp / "g2.fasta", [("chr2", "AAAA"), ("p3", "CCCC")])  # tie: first is rank 1
    before = (inp / "g1.fna").read_text()
    report = make_fasta_list.contig_report(inp)
    assert (inp / "g1.fna").read_text() == before                 # input untouched
    assert [(r["genome"], r["contig"], r["length"], r["rank"]) for r in report] == [
        ("g1", "p1", 4, 2), ("g1", "chr1", 14, 1), ("g1", "p2", 2, 3),
        ("g2", "chr2", 4, 1), ("g2", "p3", 4, 2)]
    assert report[1]["assembly_fraction"] == 0.7
    # the fasta list points to the input files and lists all contigs
    rows = make_fasta_list.build_list(inp)
    assert rows[0][1] == str((inp / "g1.fna").resolve())
    assert rows[0][2:] == ["p1", "chr1", "p2"]


def test_fasta_list_rejects_same_plasmid_name_in_two_genomes(tmp_path):
    write_fasta(tmp_path / "g1.fasta", [("chr1", "ACGTACGT"), ("plasmid1", "ACG")])
    write_fasta(tmp_path / "g2.fasta", [("chr2", "ACGTACGT"), ("plasmid1", "ACG")])
    with pytest.raises(SystemExit, match="plasmid1"):
        make_fasta_list.build_list(tmp_path)


# --- extract_regions -----------------------------------------------------------

@pytest.mark.parametrize("length, whole, expected", [
    (950, False, True),     # covers 95% of the contig: a plasmid
    (900, False, True),     # exactly the cutoff
    (500, False, False),    # region within a plasmid or chromosome
    (100, True, True),      # PPanGGOLiN wholeContig flag
])
def test_is_whole_plasmid(length, whole, expected):
    assert extract_regions.is_whole_plasmid(length, 1000, whole, 0.9) is expected


def test_parse_and_cut_coordinates():
    seq = "ABCDEFGHIJ"
    assert extract_regions.cut_sequence(seq, common.parse_coordinates("2..4")) == "BCD"
    # region wrapping the origin of a circular contig
    segs = common.parse_coordinates("9..10,1..2")
    assert segs == [(9, 10), (1, 2)]
    assert extract_regions.cut_sequence(seq, segs) == "IJAB"


# --- common ---------------------------------------------------------------------

def test_tsv_roundtrip_and_comments(tmp_path):
    path = tmp_path / "x.tsv"
    common.write_tsv(path, [{"a": 1, "b": "x"}, {"a": 2}])        # missing b -> ""
    assert path.read_text() == "a\tb\n1\tx\n2\t\n"
    path.write_text("# note\na\tb\n1\t2\n")
    assert common.read_tsv(path, comment="#") == [{"a": "1", "b": "2"}]


def test_read_fasta_list(tmp_path):
    path = tmp_path / "list.tsv"
    path.write_text("g1\t/x/g1.fasta\tc1\tc2\ng2\t/x/g2.fasta\n\n")
    genomes, circular = common.read_fasta_list(path)
    assert genomes == {"g1": "/x/g1.fasta", "g2": "/x/g2.fasta"}
    assert circular == {"c1", "c2"}


def test_region_segments_wrapping_region():
    segs = common.region_segments([{"region_id": "R", "contig": "c", "coordinates": "90..100,1..10"}])
    assert common.find_region(segs, "c", 5, 6) == "R"
    assert common.find_region(segs, "c", 50, 60) == ""


# --- summarize_orit ------------------------------------------------------------

def test_orit_region_mapping():
    regions = [{"region_id": "R1", "contig": "c1", "coordinates": "100..200"}]
    segs = common.region_segments(regions)
    assert common.find_region(segs, "c1", 190, 250) == "R1"   # overlaps
    assert common.find_region(segs, "c1", 201, 250) == ""     # just outside
    assert common.find_region(segs, "c2", 150, 160) == ""     # other contig


def test_orit_coverage_filter(tmp_path):
    """A strong but short hit must fail the profile-coverage filter."""
    hmm = tmp_path / "oriT.hmm"
    hmm.write_text("HMMER3/f\nNAME  P1\nLENG  100\n//\n")
    tbl_dir = tmp_path / "nhmmscan"
    tbl_dir.mkdir()
    # profile, acc, contig, acc, hmm_from, hmm_to, ali_from, ali_to, env_from, env_to,
    # modlen, strand, evalue, score, bias, description
    (tbl_dir / "g1.tbl").write_text(
        "# comment\n"
        "P1 - c1 - 1 80 150 229 150 229 100 + 1e-10 50 0 -\n"   # 80% coverage: pass
        "P1 - c1 - 1 20 500 519 500 519 100 + 1e-10 50 0 -\n"   # 20% coverage: fail
        "P1 - c1 - 1 90 900 989 900 989 100 + 0.5 10 0 -\n")    # bad E-value: fail
    regions = tmp_path / "regions.tsv"
    pd.DataFrame([{"region_id": "R1", "contig": "c1", "coordinates": "100..1000"}]).to_csv(
        regions, sep="\t", index=False)
    import sys
    argv = sys.argv
    sys.argv = ["summarize_orit.py", "--regions", str(regions), "--nhmmscan", str(tbl_dir),
                "--hmm", str(hmm), "-o", str(tmp_path / "out")]
    try:
        summarize_orit.main()
    finally:
        sys.argv = argv
    hits = pd.read_csv(tmp_path / "out" / "orit_hits.tsv", sep="\t")
    assert hits["pass"].tolist() == [True, False, False]
    orit = pd.read_csv(tmp_path / "out" / "orit.tsv", sep="\t")
    assert orit.loc[0, "n_orit_hits"] == 1


# --- gc_content -------------------------------------------------------------------

def test_flank_gc_linear_and_circular():
    seq = "GGGGG" + "AAAAA" + "CCCCC"     # region = positions 6..10
    gc, acgt = gc_content.counts(seq)
    up, down, both = gc_content.flank_gc(gc, acgt, 6, 10, 5, circular=False)
    assert (up, down, both) == (1.0, 1.0, 1.0)
    # flank larger than the contig: linear truncates, circular wraps
    up, _, _ = gc_content.flank_gc(gc, acgt, 1, 5, 3, circular=False)
    assert up is None
    up, _, _ = gc_content.flank_gc(gc, acgt, 1, 5, 3, circular=True)
    assert up == 1.0                      # wraps to the last 3 bases (CCC)


def test_window_gc():
    gc, acgt = gc_content.counts("GGAA" * 10)
    win = gc_content.window_gc(gc, acgt, 4, 4, circular=False)
    assert np.allclose(win, 0.5)


# --- build_table --------------------------------------------------------------------

@pytest.mark.parametrize("t4ss,relaxase,orit,dconj,expected,genes", [
    (True, True, True, False, "ICE", "T4SS+MOB+oriT"),
    (True, True, True, True, "ICE", "T4SS+MOB+oriT"),       # complete system wins over dCONJ
    (False, True, True, True, "dICE", "dCONJ+MOB+oriT"),
    (False, True, True, False, "IME", "MOB+oriT"),
    (False, False, True, False, "iOriT", "oriT"),
    (True, True, False, False, "ICE_noOriT", "T4SS+MOB"),
    (False, True, False, True, "dICE_noOriT", "dCONJ+MOB"),
    (False, True, False, False, "IME_noOriT", "MOB"),
    (True, False, True, False, "other", "T4SS+oriT"),
    (False, False, False, True, "other", "dCONJ"),
    (False, False, False, False, "none", "-"),
])
def test_classify(t4ss, relaxase, orit, dconj, expected, genes):
    row = {"t4ss": t4ss, "relaxase": relaxase, "orit": orit, "dconj_system": dconj}
    assert build_table.classify(row) == expected
    assert build_table.mobility_genes(row) == genes


# --- direct_repeats -------------------------------------------------------------------

import argparse
import random

import direct_repeats


def random_dna(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_maximal_matches_extends_to_full_length():
    a = "TTTT" + "ACGTGCATGCAAGT" + "CCCC"
    b = "GGGG" + "ACGTGCATGCAAGT" + "AAAA"
    assert direct_repeats.maximal_matches(a, b, 10) == [(14, 4, 4)]


def test_low_complexity():
    assert direct_repeats.low_complexity("AT" * 10)
    assert not direct_repeats.low_complexity("ACGTGCATGCAAGTCCGA")


def test_find_dr_in_flanks_of_inserted_element():
    """Simulated integration: att copy before and after a 5 kb element."""
    att = "GCTCAGTTGGTAGAGCGCAACC"                       # 22 bp
    left, element, right = random_dna(10000, 1), random_dna(5000, 2), random_dna(10000, 3)
    genome = left + att + element + att + right
    start = len(left) + len(att) + 1                     # element (region) start, 1-based
    end = start + len(element) - 1
    args = argparse.Namespace(outside=3000, inside=3000, min_len=18, max_copies=2)
    res = direct_repeats.find_dr(genome, [genome], start, end, args, circular=False)
    assert res["dr"] and res["dr_length"] >= len(att)
    assert res["dr_left_offset"] < 0 and res["dr_right_offset"] < 0   # both copies outside
    assert res["element_start"] <= start - len(att) + 1


def test_find_dr_rejects_genome_wide_repeat():
    """A high-copy repeat (REP-like, 6 copies) at both ends is not a DR, even if
    chance bases next to the two flanking copies make the match longer."""
    rep = "GCTCAGTTGGTAGAGCGCAACC"
    left, element, right = random_dna(10000, 1), random_dna(5000, 2), random_dna(10000, 3)
    # force a 2 bp chance extension: same 2 bases before both flanking copies
    left, element = left[:-2] + "GA", element[:-2] + "GA"
    elsewhere = "".join(random_dna(500, 10 + i) + rep for i in range(4))
    genome = left + rep + element + rep + right + elsewhere
    start = len(left) + len(rep) + 1
    end = start + len(element) - 1
    args = argparse.Namespace(outside=3000, inside=3000, min_len=18, max_copies=2)
    assert not direct_repeats.find_dr(genome, [genome], start, end, args, circular=False)["dr"]


def test_find_dr_allows_one_near_copy_elsewhere():
    """A real att whose 2bp-trimmed core occurs once more elsewhere is still a DR."""
    att = "GCTCAGTTGGTAGAGCGCAACC"
    left, element, right = random_dna(10000, 1), random_dna(5000, 2), random_dna(10000, 3)
    genome = left + att + element + att + right + att[2:]   # partial third copy
    start = len(left) + len(att) + 1
    end = start + len(element) - 1
    args = argparse.Namespace(outside=3000, inside=3000, min_len=18, max_copies=2)
    assert direct_repeats.find_dr(genome, [genome], start, end, args, circular=False)["dr"]


def test_find_dr_wraps_circular_contig():
    """Right att copy split across the origin: found only if the contig is circular."""
    att = "GCTCAGTTGGTAGAGCGCAACC"
    left, element, right = random_dna(10000, 1), random_dna(5000, 2), random_dna(1000, 3)
    linear = left + att + element + att + right
    cut = len(left) + len(att) + len(element) + 10      # inside the second att copy
    genome = linear[cut:] + linear[:cut]                 # rotate the circular contig
    start = genome.find(element) + 1
    end = start + len(element) - 1
    args = argparse.Namespace(outside=3000, inside=3000, min_len=18, max_copies=2)
    assert direct_repeats.find_dr(genome, [genome], start, end, args, circular=True)["dr"]
    assert not direct_repeats.find_dr(genome, [genome], start, end, args, circular=False)["dr"]


def brute_copies(seq, genome):
    """Slow reference: count every trimmed variant on both strands position by position."""
    from Bio.Seq import reverse_complement as rc

    def count(v):
        strands = {v, rc(v)}
        return sum(genome[p:p + len(v)] in strands for p in range(len(genome) - len(v) + 1))

    n = len(seq)
    trimmed = [seq[i:n - j] for i in range(3) for j in range(3) if (i, j) != (0, 0)]
    return count(seq), max(count(v) for v in trimmed)


@pytest.mark.parametrize("seq", [
    "GCTCAGTTGGTAGAGCGCAACC",     # ordinary DR
    "GGGCCCGGGCCCGGGCCC",         # reverse-palindromic, trimmed versions are not
    "AAGCTTGCATGCAAGCTT",
])
def test_dr_copies_matches_brute_force(seq):
    from Bio.Seq import reverse_complement as rc
    genome = (random_dna(3000, 4) + seq + random_dna(2000, 5) + rc(seq) + random_dna(2000, 6)
              + seq[2:] + random_dna(1000, 7) + seq[:-1] + random_dna(500, 8))
    assert direct_repeats.dr_copies(seq, [genome]) == brute_copies(seq, genome)


# --- summarize_integrase ----------------------------------------------------------------

import summarize_integrase
import trna_proximity


def domtbl_line(gene, profile, acc, evalue, ievalue):
    # target acc tlen query acc qlen E score bias # of c-E i-E dscore dbias
    # hmm_from hmm_to ali_from ali_to env_from env_to acc description
    return (f"{gene} - 300 {profile} {acc} 170 {evalue} 50.0 0.1 1 1 {ievalue} {ievalue} "
            f"50.0 0.1 1 160 10 170 5 175 0.95 -\n")


def test_integrase_roles_regions_and_end_distance(tmp_path):
    tbl = tmp_path / "g1.domtbl"
    tbl.write_text("# header\n"
                   + domtbl_line("gA", "Phage_integrase", "PF00589.28", 1e-30, 1e-30)
                   + domtbl_line("gA", "Phage_integrase", "PF00589.28", 1e-30, 1e-5)  # 2nd domain
                   + domtbl_line("gB", "rve", "PF00665.34", 1e-20, 1e-20)
                   + domtbl_line("gC", "Resolvase", "PF00239.28", 1e-20, 1e-20)
                   + domtbl_line("gX", "Phage_integrase", "PF00589.28", 1e-30, 1e-30))  # no region
    hits = summarize_integrase.read_domtbl(tbl)
    assert len(hits) == 4                                   # best domain per gene x profile
    regions = [{"region_id": "R1", "coordinates": "1000..1999", "length": "1000"},
               {"region_id": "R2", "coordinates": "5000..5999", "length": "1000"}]
    genes = [{"region_id": "R1", "gene": "gA", "start": "1500", "stop": "1800"},  # 199 bp to end
             {"region_id": "R2", "gene": "gB", "start": "5000", "stop": "5300"},
             {"region_id": "R2", "gene": "gC", "start": "5010", "stop": "5300"}]  # 10 bp to start
    rows = {r["region_id"]: r for r in summarize_integrase.summarize(regions, genes, hits)}
    assert rows["R1"]["integrase"] and rows["R1"]["integrase_types"] == "Tyr"
    assert rows["R1"]["integrase_end_dist"] == 199 and not rows["R1"]["dde_transposase"]
    assert rows["R2"]["integrase_types"] == "Ser" and rows["R2"]["dde_transposase"]
    assert rows["R2"]["integrase_end_dist"] == 10
    assert {h["gene"]: h["region_id"] for h in hits}["gX"] == ""


def test_integrase_dde_alone_is_not_integrase():
    hits = [{"gene": "g", "accession": "PF00665"}]
    rows = summarize_integrase.summarize(
        [{"region_id": "R", "coordinates": "1..100", "length": "100"}],
        [{"region_id": "R", "gene": "g", "start": "1", "stop": "90"}], hits)
    assert not rows[0]["integrase"] and rows[0]["dde_transposase"]


def test_end_distance_in_region_wrapping_origin():
    segs = [(9001, 10000), (1, 500)]                       # 1500 bp, wraps the origin
    assert summarize_integrase.end_distance({"start": "400", "stop": "450"}, segs, 1500) == 50
    assert summarize_integrase.end_distance({"start": "9100", "stop": "9200"}, segs, 1500) == 99


# --- trna_proximity ---------------------------------------------------------------------

TRNA = {"type": "tRNA", "name": "tRNA-Gly(gcc)", "start": 1000, "end": 1075, "strand": "+"}


def test_trna_near_region_end():
    res = trna_proximity.nearest_trna([TRNA], 1300, 50000, 100000, False, 1000)
    assert res["trna_adjacent"] and res["trna_end"] == "left" and res["trna_dist"] == 225
    far = trna_proximity.nearest_trna([TRNA], 3000, 50000, 100000, False, 1000)
    assert not far["trna_adjacent"]


def test_trna_overlapping_dr_counts_even_if_far():
    dr = {"dr": "True", "dr_left_start": "1060", "dr_left_end": "1074",
          "dr_right_start": "60000", "dr_right_end": "60014"}
    res = trna_proximity.nearest_trna([TRNA], 3000, 50000, 100000, False, 1000, dr)
    assert res["trna_adjacent"] and res["trna_dr_overlap"]


def test_trna_distance_wraps_circular_contig():
    t = {**TRNA, "start": 99900, "end": 99975}
    assert trna_proximity.nearest_trna([t], 100, 5000, 100000, True, 1000)["trna_adjacent"]
    assert not trna_proximity.nearest_trna([t], 100, 5000, 100000, False, 1000)["trna_adjacent"]


# --- build_table end to end on tiny tables ---------------------------------------------

def test_build_table_counts_eight_evidence_items(tmp_path):
    res = tmp_path / "run"
    def tsv(rel, rows):
        path = res / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    rid = ["R1", "R2"]
    tsv("regions/regions.tsv", [{"region_id": r, "spot_id": "spot_1", "genome": "g", "contig": "c",
                                 "contig_length": 1000, "start": 1, "end": 100, "length": 100, "n_orfs": 10,
                                 "coordinates": "1..100", "contig_border": False,
                                 "whole_contig": False, "rgp_ids": r, "n_merged": 1,
                                 "rgp_start": 1, "rgp_end": 100, "extended_left": 0,
                                 "extended_right": 0, "extended_by": "",
                                 "trimmed_left": 0, "trimmed_right": 0}
                                for r in rid])
    tsv("conjugation/conjugation.tsv", [
        {"region_id": "R1", "conj_system": True, "conj_systems": "x", "dconj_system": False,
         "dconj_systems": "", "relaxase": True, "relaxase_types": "MOBH", "t4cp": True,
         "virb4": True, "n_conj_hits": 20},
        {"region_id": "R2", "conj_system": False, "conj_systems": "", "dconj_system": False,
         "dconj_systems": "", "relaxase": False, "relaxase_types": "", "t4cp": False,
         "virb4": False, "n_conj_hits": 0}])
    tsv("orit/orit.tsv", [{"region_id": r, "orit": r == "R1", "n_orit_hits": 1,
                           "orit_profiles": "", "orit_best_evalue": ""} for r in rid])
    tsv("gc/gc.tsv", [{"region_id": r, "region_gc": .5, "genome_gc": .6, "gc_diff": -.1,
                       "gc_zscore": -3 if r == "R1" else 0, "flank_up_gc": .6,
                       "flank_down_gc": .6, "flank_gc": .6, "gc_diff_flank": -.1} for r in rid])
    tsv("dr/dr.tsv", [{**dict.fromkeys(direct_repeats.FIELDS), "region_id": r, "dr": r == "R1"}
                      for r in rid])
    tsv("integrase/integrase.tsv", [{"region_id": r, "integrase": True, "integrase_types": "Tyr",
                                     "n_integrases": 1, "integrase_end_dist": 0,
                                     "dde_transposase": False} for r in rid])
    tsv("trna/trna.tsv", [{"region_id": r, "trna_adjacent": r == "R1", "trna_name": "",
                           "trna_end": "", "trna_dist": None, "trna_dr_overlap": False}
                          for r in rid])
    tsv("translocase/translocase.tsv",
        [{"region_id": r, "translocase": r == "R1", "translocase_rule": "traB" if r == "R1" else "",
          "translocase_degenerate": False, "n_translocase": int(r == "R1"),
          "translocase_genes": "", "translocase_max_len": 480 if r == "R1" else "",
          "translocase_max_score": 120.0 if r == "R1" else ""} for r in rid])
    tsv("ppanggolin/spots.tsv", [{"spot_id": "spot_1", "rgp_id": r} for r in rid])
    tsv("ppanggolin/regions_of_genomic_plasticity.tsv", [{"region": r, "genome": "g"} for r in rid])
    (res / "regions/fasta").mkdir()
    for r in rid:
        (res / "regions/fasta" / f"{r}.fasta").write_text(f">{r}\nACGT\n")

    import sys
    argv = sys.argv
    sys.argv = ["build_table.py", "--results", str(res)]
    try:
        build_table.main()
    finally:
        sys.argv = argv
    out = pd.read_csv(res / "final/all_regions.tsv", sep="\t").set_index("region_id")
    assert out.loc["R1", "evidence_count"] == 8 and out.loc["R1", "category"] == "ICE"
    assert out.loc["R1", "mobility_genes"] == "T4SS+MOB+oriT+TraB"
    assert out.loc["R2", "evidence_count"] == 1 and out.loc["R2", "category"] == "none"
    cand = pd.read_csv(res / "final/ice_candidates.tsv", sep="\t")
    assert cand["region_id"].tolist() == ["R1"]   # R2: integrase only, no mobility marker


def test_region_spot_genomes_takes_max_over_merged_spots():
    counts = {"spot_1": 2, "spot_2": 5}
    assert build_table.region_spot_genomes("spot_1;spot_2", counts) == 5
    assert build_table.region_spot_genomes("no_spot", counts) == 1


# --- extract_regions: merging neighbouring RGPs -------------------------------------------

def genes_on(contig, n, prefix):
    return [{"gene": f"{prefix}{i}", "contig": contig, "start": str(100 * i + 1)}
            for i in range(n)]


def rgp(name, first, last, coords="1..10"):
    return {"region": name, "first_gene": first, "last_gene": last, "coordinates": coords}


def merged(groups):
    return [[r["region"] for r in g] for g in groups]


def test_merge_rgps_gap_rule_and_chains():
    pos = extract_regions.gene_positions(genes_on("c1", 60, "g") + genes_on("c2", 20, "h"))
    rgps = [rgp("A", "g0", "g9"), rgp("B", "g12", "g20"),   # 2 genes between A and B
            rgp("C", "g23", "g30"),                          # 2 genes between B and C
            rgp("D", "g35", "g40"),                          # 4 genes between C and D
            rgp("E", "h0", "h5")]                            # other contig
    assert merged(extract_regions.merge_rgps(rgps, pos, 3)) == [["A", "B", "C"], ["D"], ["E"]]
    assert merged(extract_regions.merge_rgps(rgps, pos, 4)) == [["A", "B", "C", "D"], ["E"]]


def test_merge_rgps_gap_zero_keeps_input_order():
    pos = extract_regions.gene_positions(genes_on("c1", 60, "g"))
    rgps = [rgp("B", "g12", "g20"), rgp("A", "g0", "g10"), rgp("C", "g40", "g50")]
    assert merged(extract_regions.merge_rgps(rgps, pos, 0)) == [["B"], ["A"], ["C"]]
    # merged groups are reported in genomic order, placed where their first RGP was
    assert merged(extract_regions.merge_rgps(rgps, pos, 3)) == [["A", "B"], ["C"]]


def test_merge_rgps_never_merges_origin_wrapping_rgp():
    pos = extract_regions.gene_positions(genes_on("c1", 60, "g"))
    rgps = [rgp("W", "g55", "g2", coords="5501..6000,1..300"), rgp("A", "g4", "g10")]
    assert merged(extract_regions.merge_rgps(rgps, pos, 3)) == [["W"], ["A"]]


def test_merge_rgps_blocked_by_trna_in_gap():
    pos = extract_regions.gene_positions(genes_on("c1", 60, "g"))
    rgps = [{**rgp("A", "g0", "g9"), "start": "1", "stop": "1000"},
            {**rgp("B", "g12", "g20"), "start": "1201", "stop": "2100"}]
    assert merged(extract_regions.merge_rgps(rgps, pos, 3, {"c1": [(1050, 1125)]})) == [["A"], ["B"]]
    assert merged(extract_regions.merge_rgps(rgps, pos, 3, {"c1": [(5000, 5075)]})) == [["A", "B"]]
    assert merged(extract_regions.merge_rgps(rgps, pos, 3, {"c2": [(1050, 1125)]})) == [["A", "B"]]



# --- extract_regions: extending edges over mobility genes ----------------------------------

def contig_genes(n):
    """n genes of 900 bp, 100 bp apart: gene i spans 1000*i+1 .. 1000*i+900."""
    return [{"gene": f"g{i}", "start": str(1000 * i + 1), "stop": str(1000 * i + 900)}
            for i in range(n)]


def test_extend_edges_over_adjacent_relaxase_and_chain():
    cg = contig_genes(40)
    mob = {"g9": {"MOBQ"}, "g31": {"T4SS"}, "g33": {"T4SS"}, "g36": {"Tyr"}}
    lo, hi, left, right, labels = extract_regions.extend_edges(cg, 10, 30, mob, 3, set())
    assert (lo, left) == (9, 1)                 # relaxase right next to the left edge
    assert (hi, right) == (36, 6)               # g31 -> g33 -> g36, each <= 3 genes further
    assert labels == ["MOBQ", "T4SS", "Tyr"]


def test_extend_edges_limits():
    cg = contig_genes(40)
    mob = {"g6": {"MOBQ"}, "g32": {"Tyr"}, "g1": {"T4SS"}}
    # g6 is 4 genes from the edge: too far with gap 3
    assert extract_regions.extend_edges(cg, 10, 30, mob, 3, set())[:2] == (10, 32)
    # gap 0 = no extension
    assert extract_regions.extend_edges(cg, 10, 30, mob, 0, set())[:2] == (10, 30)
    # blocked by a gene of another RGP, and by a tRNA between g30 and g31
    assert extract_regions.extend_edges(cg, 10, 30, mob, 3, {"g31"})[:2] == (10, 30)
    assert extract_regions.extend_edges(cg, 10, 30, mob, 3, set(), [(30920, 30990)])[:2] == (10, 30)
    # contig start: never below index 0
    assert extract_regions.extend_edges(cg, 2, 4, {"g1": {"T4SS"}}, 3, set())[:2] == (1, 4)
    assert extract_regions.extend_edges(cg, 0, 4, {}, 3, set())[:2] == (0, 4)


# --- extract_regions: trimming back to a tRNA next to an integrase -------------------

def test_trim_to_trna_left_and_right():
    cg = contig_genes(40)
    # region g5..g30; tRNA between g9 and g10 with integrase g10 (left);
    # tRNA between g26 and g27 with integrase g25, 2 genes inside it (right)
    mob = {"g10": {"Tyr"}, "g25": {"Ser"}, "g15": {"MOBQ"}}
    trnas = [(9920, 9990), (26920, 26990)]
    assert extract_regions.trim_to_trna(cg, 5, 30, mob, 3, trnas) == (10, 26, 5, 4)


def test_trim_to_trna_conditions():
    cg = contig_genes(40)
    trna = [(9920, 9990)]                      # between g9 and g10
    # integrase 4 genes inside the tRNA: too far with gap 3
    assert extract_regions.trim_to_trna(cg, 5, 30, {"g13": {"Tyr"}}, 3, trna) == (5, 30, 0, 0)
    # mobility gene in the part that would be cut away: keep the region whole
    mob = {"g10": {"Tyr"}, "g7": {"MOBQ"}}
    assert extract_regions.trim_to_trna(cg, 5, 30, mob, 3, trna) == (5, 30, 0, 0)
    # a DDE transposase is not a mobility gene here, a relaxase is not an integrase
    assert extract_regions.trim_to_trna(cg, 5, 30, {"g10": {"MOBQ"}}, 3, trna) == (5, 30, 0, 0)
    # gap 0 = off; no tRNA; tRNA outside the region
    assert extract_regions.trim_to_trna(cg, 5, 30, {"g10": {"Tyr"}}, 0, trna) == (5, 30, 0, 0)
    assert extract_regions.trim_to_trna(cg, 5, 30, {"g10": {"Tyr"}}, 3, []) == (5, 30, 0, 0)
    assert extract_regions.trim_to_trna(cg, 11, 30, {"g12": {"Tyr"}}, 3, trna) == (11, 30, 0, 0)


# --- per-contig proteins and MacSyFinder hits -------------------------------------

def test_make_proteins_writes_one_file_per_contig(tmp_path, monkeypatch):
    import sys
    import make_proteins
    write_fasta(tmp_path / "genes.fna", [("g_1", "ATGAAATAA"), ("g_2", "ATGCCCTAA"),
                                         ("g_3", "ATGGGGTAA")])
    (tmp_path / "table").mkdir()
    pd.DataFrame([{"gene": "g_2", "contig": "chr", "start": 50},
                  {"gene": "g_1", "contig": "chr", "start": 10},
                  {"gene": "g_3", "contig": "pl", "start": 5}]).to_csv(
        tmp_path / "table" / "G.tsv", sep="\t", index=False)
    out = tmp_path / "prot"
    monkeypatch.setattr(sys, "argv", ["make_proteins.py", "--genes", str(tmp_path / "genes.fna"),
                                      "--tables", str(tmp_path / "table"), "-o", str(out)])
    make_proteins.main()
    assert (out / "G.faa").read_text() == ">g_1\nMK\n>g_2\nMP\n>g_3\nMG\n"
    assert (out / "by_contig" / "G" / "chr.faa").read_text() == ">g_1\nMK\n>g_2\nMP\n"
    assert (out / "by_contig" / "G" / "pl.faa").read_text() == ">g_3\nMG\n"


def test_load_hits_reads_per_contig_folders(tmp_path):
    import summarize_conjugation
    header = "replicon\thit_id\tgene_name\tmodel_fqn\tsys_id\thit_status\thit_i_eval\n"
    for contig, gene in (("chr", "g_1"), ("pl", "g_3")):
        d = tmp_path / "G" / contig
        d.mkdir(parents=True)
        (d / "best_solution.tsv").write_text(
            "# comment\n" + header +
            f"{contig}\t{gene}\tT4SS_MOBQ\tCONJScan/Chromosome/MOB\t{contig}_MOB_1\tmandatory\t1e-9\n")
    hits = summarize_conjugation.load_hits(tmp_path, {"g_3": "R1"}, {})
    assert [(h["genome"], h["hit_id"], h["region_id"]) for h in hits] == [
        ("G", "g_1", ""), ("G", "g_3", "R1")]


# --- find_marker_regions (marker mode) -------------------------------------------------

import find_marker_regions as fmr


def test_marker_types_and_cluster_rule():
    assert fmr.marker_type({"MOBQ"}) == {"relaxase"}
    assert fmr.marker_type({"T4SS", "Tyr"}) == {"conj", "integrase"}
    assert fmr.marker_type({"dCONJ"}) == {"conj"}
    markers = [(0, 1, 9, {"integrase"}), (31, 1, 9, {"relaxase"}),     # 30 genes between: joined
               (63, 1, 9, {"conj"})]                                  # 31 between: new cluster
    cl = fmr.cluster_markers(markers, 30)
    assert [len(c) for c in cl] == [2, 1]
    assert fmr.keep_cluster(cl[0], 2)                                 # relaxase + integrase
    assert not fmr.keep_cluster(cl[1], 2)                             # conj only
    assert fmr.keep_cluster([(5, 1, 9, {"relaxase"})], 2)             # relaxase alone is enough
    assert not fmr.keep_cluster([(5, 1, 9, {"oriT"})], 2)
    assert not fmr.keep_cluster([(0, 1, 9, {"integrase"}), (2, 1, 9, {"integrase"})], 1)
    assert fmr.keep_cluster([(0, 1, 9, {"integrase"}), (1.5, 1, 9, {"oriT"})], 2)


class Args:
    dr_min_len, dr_min_len_trna, dr_max_len, dr_max_copies = 20, 15, 500, 2
    dr_integrase_dist = 5000


def random_seq(n, seed, gc=0.5):
    rng = np.random.default_rng(seed)
    p = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
    return "".join(rng.choice(list("ACGT"), size=n, p=p))


def test_find_dr_pair_needs_trna_or_integrase_support():
    seq = random_seq(20000, 1)
    att = "GATTACAGGCTTAACCGTAG"                    # 20 bp, placed left and right of a core
    seq = seq[:3000] + att + seq[3020:15000] + att + seq[15020:]
    left, right = (1, 6000), (12000, 20000)
    # no tRNA and no integrase near either copy: rejected (chance-match risk)
    assert fmr.find_dr_pair(seq, [seq], left, right, [], [], Args) is None
    # integrase within 5 kb of the left copy: accepted, element = outer edges of the pair
    dr = fmr.find_dr_pair(seq, [seq], left, right, [], [(4000, 5000)], Args)
    assert (dr["dr_start"], dr["dr_end"]) == (3001, 15020) and dr["dr_near_integrase"]
    # a 16 bp repeat only counts when a copy lies on a tRNA
    short = seq[:3000] + att[:16] + "TTTT" + seq[3020:]
    assert fmr.find_dr_pair(short, [short], left, right, [], [(4000, 5000)], Args) is None
    dr = fmr.find_dr_pair(short, [short], left, right, [(2950, 3010)], [], Args)
    assert dr["dr_length"] >= 16 and dr["dr_on_trna"]


def test_trna_edge_next_to_core_integrase():
    genes = [{"gene": f"g{i}", "start": str(1000 * i + 1), "stop": str(1000 * i + 900)}
             for i in range(20)]
    trnas = [(4920, 4990), (15905, 15980)]     # just left of g5, just right of g15
    integ = {"g5"}
    assert fmr.trna_edge(genes, 5, 15, "left", integ, trnas, 3, 1000) == 4991
    assert fmr.trna_edge(genes, 5, 15, "right", integ, trnas, 3, 1000) is None   # no integrase
    assert fmr.trna_edge(genes, 5, 15, "right", {"g15"}, trnas, 3, 1000) == 15904
    # g14 is among the 3 outermost genes, but 1005 bp from the tRNA: beyond --trna-dist
    assert fmr.trna_edge(genes, 5, 15, "right", {"g14"}, trnas, 3, 1000) is None
    assert fmr.trna_edge(genes, 5, 15, "left", {"g9"}, trnas, 3, 1000) is None   # too far inside


def test_gc_extension_stops_at_island_end_and_does_not_bridge():
    # host GC 0.65; low-GC island (0.50) of 20 kb right of the core edge at 10000,
    # then 30 kb host, then another low-GC island that must not be reached
    seq = (random_seq(10000, 2, .65) + random_seq(20000, 3, .50) +
           random_seq(30000, 4, .65) + random_seq(20000, 5, .50) + random_seq(20000, 6, .65))
    gc, acgt = gc_content.counts(seq)
    edge = fmr.gc_extension(gc, acgt, 10000, len(seq), +1, 0.65, -1, 1000, 0.02, 0.1)
    assert abs(edge - 30000) <= 2000
    # same island, scanning left from a core edge at 30000 must stop near 10000
    edge = fmr.gc_extension(gc, acgt, 30001, 1, -1, 0.65, -1, 1000, 0.02, 0.1)
    assert abs(edge - 10001) <= 2000


def test_snap_out_does_not_cut_genes():
    genes = [{"start": "100", "stop": "900"}, {"start": "1000", "stop": "1900"}]
    assert fmr.snap_out(genes, 500, 1500) == (100, 1900)
    assert fmr.snap_out(genes, 950, 960) == (950, 960)


# --- combine_modes ---------------------------------------------------------------------------

import combine_modes


def test_new_marker_candidates_50_percent_overlap_rule():
    spot = pd.DataFrame([{"region_id": "S1", "contig": "c", "start": 1000, "end": 2000}])
    mark = pd.DataFrame([
        {"region_id": "M_same", "contig": "c", "start": 900, "end": 2100},    # 83% covered
        {"region_id": "M_tandem", "contig": "c", "start": 1800, "end": 3000},  # 17% covered
        {"region_id": "M_half", "contig": "c", "start": 1500, "end": 2501},    # 501/1002 = 50%
        {"region_id": "M_other", "contig": "d", "start": 1000, "end": 2000},   # other contig
    ])
    new = combine_modes.new_marker_candidates(spot, mark, 0.5)
    assert new["region_id"].tolist() == ["M_tandem", "M_other"]


def test_compare_uses_dr_edges_and_largest_overlap():
    spot = pd.DataFrame([
        {"region_id": "S1", "genome": "g", "category": "ICE", "contig": "c", "start": 1000,
         "end": 2000, "dr": True, "element_start": 990, "element_end": 2010},
        {"region_id": "S2", "genome": "g", "category": "IME", "contig": "c", "start": 5000,
         "end": 6000, "dr": False, "element_start": None, "element_end": None}])
    marks = pd.DataFrame([
        {"region_id": "M1", "contig": "c", "start": 990, "end": 2010,
         "boundary_left": "dr", "boundary_right": "dr"},
        {"region_id": "M0", "contig": "c", "start": 1900, "end": 2500,
         "boundary_left": "gc", "boundary_right": "gc"}])
    cmp_, edges = combine_modes.compare(spot, marks)
    r = cmp_.set_index("spot_region")
    assert r.loc["S1", "spot_edge"] == "dr" and r.loc["S1", "marker_region"] == "M1"
    assert r.loc["S1", "diff_left"] == 0 and r.loc["S1", "diff_right"] == 0
    assert pd.isna(r.loc["S2", "marker_region"]) and "S2" not in edges


# --- marker mode end to end on a synthetic genome (no external tools) -------------------------
# Host DNA (GC 0.65) with an inserted element (GC 0.50) at 20001..45000. Genes of 900 bp
# every 1000 bp; the element carries a Tyr integrase (g21) and a MOBQ relaxase (g30), so
# the core is g21..g30 = 21001..30900, well inside the true element.

class MarkerArgs:
    seed_gap, min_markers, max_extend = 30, 2, 250000
    dr_min_len, dr_min_len_trna, dr_max_len, dr_max_copies = 20, 15, 500, 2
    dr_inside, dr_integrase_dist = 1000, 5000
    trim_gap, trna_dist = 3, 1000
    gc_min_z, gc_bin, gc_delta, gc_xdrop = 1.0, 1000, 0.02, 0.1


def synthetic_genome(att_left=None, att_right=None, element_gc=0.50):
    seq = random_seq(20000, 11, .65) + random_seq(25000, 12, element_gc) + random_seq(35000, 13, .65)
    if att_left:   # copy at 20001.. (left edge of the element)
        seq = seq[:20000] + att_left + seq[20000 + len(att_left):]
    if att_right:  # copy at 45001.. (just right of the element), same strand
        seq = seq[:45000] + att_right + seq[45000 + len(att_right):]
    genes = [{"gene": f"g{i}", "contig": "c", "start": str(1000 * i + 1),
              "stop": str(1000 * i + 900), "strand": "+", "family": f"F{i}",
              "partition": "persistent"} for i in range(80)]
    return seq, genes


MOBILITY = {"g21": {"Tyr"}, "g30": {"MOBQ"}}
MARKER_TRNA = {"c": [{"start": "19950", "end": "20025"}]}   # overlaps the left att copy


def run_marker(seq, genes, trnas=MARKER_TRNA, mobility=MOBILITY):
    return fmr.candidates_for_genome("G", genes, {"c": seq}, {"c"}, mobility, {}, trnas,
                                     MarkerArgs)


def test_marker_mode_finds_element_edges_from_att_sites():
    att = "GATTACAGGCTTAACCGTAG"
    seq, genes = synthetic_genome(att, att)
    [c] = run_marker(seq, genes)
    assert (c["core_start"], c["core_end"]) == (21001, 30900)
    assert (c["boundary_left"], c["boundary_right"]) == ("dr", "dr")
    assert (c["start"], c["end"]) == (20001, 45020)            # outer edges of the att pair
    assert c["marker_types"] == "integrase,relaxase" and not c["boundary_at_limit"]


def test_marker_mode_without_att_uses_trna_and_gc():
    seq, genes = synthetic_genome()                           # no att copies
    [c] = run_marker(seq, genes)
    assert c["boundary_left"] == "trna" and c["start"] == 20026   # just inside the tRNA
    assert c["boundary_right"] == "gc"
    assert abs(c["end"] - 45000) <= 2000                     # true element end
    # the GC edge is snapped outward: no gene may be cut by it
    assert not any(int(g["start"]) <= c["end"] < int(g["stop"]) for g in genes)
    assert c["genes"][-1]["stop"] == str(c["end"]) or all(
        int(g["start"]) > c["end"] for g in genes if int(g["stop"]) > c["end"])


def test_marker_mode_falls_back_to_core_without_signals():
    seq, genes = synthetic_genome(element_gc=0.65)            # host-like GC, no att, no tRNA
    [c] = run_marker(seq, genes, trnas={})
    assert (c["boundary_left"], c["boundary_right"]) == ("core", "core")
    assert (c["start"], c["end"]) == (21001, 30900)


def test_marker_mode_ignores_integrase_or_conjugation_genes_alone():
    seq, genes = synthetic_genome()
    assert run_marker(seq, genes, mobility={"g21": {"Tyr"}, "g25": {"Ser"}}) == []
    assert run_marker(seq, genes, mobility={"g22": {"T4SS"}, "g23": {"T4SS"}}) == []
    assert len(run_marker(seq, genes, mobility={"g30": {"MOBQ"}})) == 1   # relaxase alone


# --- empty results must not abort the run ---------------------------------------------
# A genome set with no clustered mobility genes (minimal genomes such as Mycoplasma) gives
# no marker candidate. That is a valid answer: the steps must write header-only tables and
# the pipeline must finish, so combined/ still reports the spot-mode candidates.

import subprocess

import direct_repeats
import summarize_conjugation
import summarize_integrase
import summarize_translocase
from extract_regions import REGION_COLS


EMPTY_TABLES = [
    ("conjugation/conjugation.tsv", summarize_conjugation.CONJ_COLS),
    ("orit/orit.tsv", summarize_orit.ORIT_COLS),
    ("gc/gc.tsv", gc_content.GC_COLS),
    ("integrase/integrase.tsv", summarize_integrase.INTEGRASE_COLS),
    ("dr/dr.tsv", direct_repeats.FIELDS),
    ("trna/trna.tsv", ["region_id", "trna_adjacent", "trna_name", "trna_end", "trna_dist",
                       "trna_dr_overlap"]),
    ("translocase/translocase.tsv", summarize_translocase.COLS),
]


def test_empty_summary_tables_keep_their_header(tmp_path):
    """write_tsv must emit the column names even with no rows, or pandas cannot read it."""
    for name, cols in EMPTY_TABLES:
        path = tmp_path / Path(name).name
        common.write_tsv(path, [], cols)
        df = pd.read_csv(path, sep="\t")
        assert list(df.columns) == list(cols) and len(df) == 0, name
        assert "region_id" in df.columns, name


def test_build_table_runs_on_an_empty_region_set(tmp_path):
    """0 regions -> empty candidate tables, exit 0 (the Mycoplasma case)."""
    mode = tmp_path / "markers"
    for name, cols in EMPTY_TABLES:
        (mode / name).parent.mkdir(parents=True, exist_ok=True)
        common.write_tsv(mode / name, [], cols)
    (mode / "regions").mkdir(parents=True, exist_ok=True)
    common.write_tsv(mode / "regions" / "regions.tsv", [], REGION_COLS + [
        "core_start", "core_end", "marker_types", "n_markers", "boundary_left",
        "boundary_right", "boundary_at_limit", "n_genomes_with_element",
        "spot_region_overlap"])
    ppg = tmp_path / "ppanggolin"
    ppg.mkdir()
    common.write_tsv(ppg / "spots.tsv", [], ["spot_id", "rgp_id"])
    common.write_tsv(ppg / "regions_of_genomic_plasticity.tsv", [], ["region", "genome"])

    result = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "build_table.py"), "--results", str(mode),
         "--ppanggolin", str(ppg)], capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    for name in ("all_regions.tsv", "ice_candidates.tsv"):
        df = pd.read_csv(mode / "final" / name, sep="\t")
        assert len(df) == 0 and "category" in df.columns, name


def test_find_marker_regions_does_not_exit_on_an_empty_result():
    """The no-candidate path must fall through to writing tables, not sys.exit."""
    source = (ROOT / "scripts" / "find_marker_regions.py").read_text()
    assert "sys.exit" not in source
    assert "writing empty tables" in source


# --- summarize_translocase (TraB / TraE) ----------------------------------------------
# Chromosomal FtsK carries PF01580 too and is essential, so the filter must exclude it by
# its FtsK-specific domains and by length; TraE of Mollicute ICEs scores below Pfam's
# gathering threshold and is reported as degenerate.

import summarize_translocase as tl

GA = {"PF01580": 24.0, "PF09397": 30.6, "PF17854": 23.0}


def hit(genome, gene, acc, score, seq_len):
    return {"genome": genome, "gene": gene, "accession": acc, "score": score,
            "seq_len": seq_len, "profile": acc, "evalue": 1e-9, "dom_ievalue": 1e-9}


def test_chromosomal_ftsk_is_excluded_by_its_own_domains():
    hits = [hit("G", "ftsK", "PF01580", 300.0, 850),
            hit("G", "ftsK", "PF09397", 60.0, 850),      # gamma domain: chromosomal
            hit("G", "traB", "PF01580", 120.0, 480)]
    verdict, length, score = tl.candidate_translocases(hits, GA, 20.0)
    assert verdict[("G", "ftsK")] == "chromosomal_ftsk_domains"
    assert verdict[("G", "traB")] == ""                  # kept
    assert score[("G", "traB")] == 120.0 and length[("G", "traB")] == 480


def test_long_proteins_are_kept_when_they_lack_the_chromosomal_domains():
    """The 900 aa cap was removed: it was an arbitrary figure that excluded real proteins
    (the Mollicute ICE VirB4 ATPases are 927-928 aa), and the alpha/gamma domain test is the
    architectural evidence that actually identifies chromosomal FtsK."""
    hits = [hit("G", "long_but_not_ftsk", "PF01580", 200.0, 1100)]
    verdict, _, _ = tl.candidate_translocases(hits, GA, 20.0)
    assert verdict[("G", "long_but_not_ftsk")] == ""


def test_weak_domain_hits_of_the_chromosomal_profiles_do_not_exclude():
    """A sub-GA gamma hit is noise, not evidence that the protein is chromosomal FtsK."""
    hits = [hit("G", "traB", "PF01580", 120.0, 480),
            hit("G", "traB", "PF09397", 5.0, 480)]       # far below GA 30.6
    verdict, _, _ = tl.candidate_translocases(hits, GA, 20.0)
    assert verdict[("G", "traB")] == ""


def test_score_floor_sits_below_pfams_ga_but_above_the_noise_band():
    """20 bits lets a sub-GA AICE TraB through; 17-bit matches do not -- in that band
    PF01580 starts matching other P-loop ATPases and nothing else separates them."""
    hits = [hit("M", "traB", "PF01580", 22.1, 240),      # sub-GA (24) but kept
            hit("M", "weak", "PF01580", 17.4, 726)]      # pSE211-like, deliberately out
    verdict, _, _ = tl.candidate_translocases(hits, GA, 20.0)
    assert verdict[("M", "traB")] == ""
    assert verdict[("M", "weak")] == "score_below_20.0"


def test_a_conjscan_system_component_is_not_a_translocase():
    """VirB4/VirD4/VirB11 are FtsK/HerA-superfamily ATPases, so PF01580 cross-reacts with
    them at 18-22 bits. An AICE moves DNA with a TraB instead of a T4SS, so counting a
    protein CONJScan already placed in a system would report the same gene twice."""
    hits = [hit("G", "virb4", "PF01580", 22.4, 954),     # bc71 CDS_2027: T4SS_typeG mandatory
            hit("G", "traB", "PF01580", 120.0, 480)]
    verdict, _, _ = tl.candidate_translocases(hits, GA, 20.0,
                                              system_genes={("G", "virb4")})
    assert verdict[("G", "virb4")] == "conjugation_system_component"
    assert verdict[("G", "traB")] == ""                  # no CONJScan role: still a TraB


def test_only_t4ss_membership_excludes_a_translocase_not_a_mob_hit(tmp_path):
    """A relaxase model says nothing about a translocase being redundant, and gives the
    region no mobility marker of its own. IME Tn7089 is a 439 aa TcpA at 52.7 bits,
    an accessory hit in a MOB model and a genuine Tn916-family translocase."""
    d = tmp_path / "msf" / "G" / "c1"
    d.mkdir(parents=True)
    hdr = ("replicon\thit_id\tgene_name\thit_pos\tmodel_fqn\tsys_id\tsys_loci\tlocus_num\t"
           "sys_wholeness\tsys_score\tsys_occ\thit_gene_ref\thit_status\thit_seq_len\t"
           "hit_i_eval\thit_score\thit_profile_cov\thit_seq_cov\thit_begin_mat")
    def row(gene, fqn, sid, status):
        return (f"c1\t{gene}\tT4SS_tcpA\t1\t{fqn}\t{sid}\t1\t1\t0.8\t5.3\t1\t"
                f"T4SS_tcpA\t{status}\t439\t1e-47\t52.7\t0.9\t0.9\t1")
    (d / "best_solution.tsv").write_text("\n".join([
        hdr,
        row("tcpA", "CONJScan/Plasmids/MOB", "c1_MOB_2", "accessory"),
        row("virb4", "CONJScan/Chromosome/T4SS_typeG", "c1_T4SS_typeG_1", "mandatory"),
    ]) + "\n")
    genes = tl.conjugation_system_genes(tmp_path / "msf")
    assert ("G", "virb4") in genes          # part of the apparatus: not a TraB
    assert ("G", "tcpA") not in genes       # MOB model only: still a TraB


def test_translocases_are_kept_when_no_macsyfinder_output_is_given():
    """The exclusion is skipped rather than failing when CONJScan has not been run."""
    hits = [hit("G", "traB", "PF01580", 120.0, 480)]
    assert tl.candidate_translocases(hits, GA, 20.0)[0][("G", "traB")] == ""
    assert tl.conjugation_system_genes(None) == frozenset()


def test_ga_cutoff_is_read_from_the_hmm_file(tmp_path):
    hmm = tmp_path / "t.hmm"
    hmm.write_text("HMMER3/f\nNAME  FtsK_SpoIIIE\nACC   PF01580.25\nGA    24.00 24.00;\n//\n")
    assert tl.ga_cutoff(hmm, "PF01580") == 24.0
    with pytest.raises(SystemExit):
        tl.ga_cutoff(hmm, "PF09397")


def test_translocase_counts_as_a_mobility_marker_and_reads_as_other():
    row = {"t4ss": False, "dconj_system": False, "relaxase": False, "orit": False,
           "translocase": True, "translocase_degenerate": False, "translocase_rule": "traB"}
    assert build_table.classify(row) == "other"
    assert build_table.mobility_genes(row) == "TraB"
    row["translocase_degenerate"] = True
    row["translocase_rule"] = "traE"
    assert build_table.mobility_genes(row) == "dTraE"
    # a translocase does not override a relaxase-based category
    row.update(relaxase=True, t4ss=True, orit=True)
    assert build_table.classify(row) == "ICE"
    assert build_table.mobility_genes(row) == "T4SS+MOB+oriT+dTraE"


# --- combine_modes: tandem elements nested in one spot region --------------------------

import combine_modes


def _mark(rid, start, end, **kw):
    row = {"region_id": rid, "contig": "c1", "start": start, "end": end,
           "t4ss": False, "relaxase": False, "orit": False}
    row.update(kw)
    return row


def _spots(rows):
    return pd.DataFrame(rows)


def test_a_small_module_bearing_marker_inside_a_spot_region_is_kept_as_nested():
    """One 569 kb spot region over three tandem ICEs: the marker calls must survive."""
    spot = _spots([{"region_id": "RGP_0", "contig": "c1", "start": 1_026_708,
                    "end": 1_595_424}])
    marks = pd.DataFrame([_mark("MRK_3", 1_368_587, 1_562_633, t4ss=True, relaxase=True),
                          _mark("MRK_2", 1_157_604, 1_404_230, orit=True)])
    kept = combine_modes.new_marker_candidates(spot, marks)
    assert set(kept["region_id"]) == {"MRK_3", "MRK_2"}
    assert (kept["nested_in"] == "RGP_0").all()
    assert kept.set_index("region_id").loc["MRK_3", "nested_size_ratio"] < 0.5


def test_a_nested_marker_without_its_own_module_is_still_dropped():
    spot = _spots([{"region_id": "RGP_0", "contig": "c1", "start": 1, "end": 500_000}])
    marks = pd.DataFrame([_mark("MRK_1", 10_000, 60_000)])        # no T4SS/MOB/oriT
    assert len(combine_modes.new_marker_candidates(spot, marks)) == 0


def test_a_marker_region_the_size_of_the_spot_region_is_not_nested():
    """Same element, better edges -- that is a second opinion, not a tandem element."""
    spot = _spots([{"region_id": "RGP_0", "contig": "c1", "start": 1000, "end": 50_000}])
    marks = pd.DataFrame([_mark("MRK_1", 1200, 49_000, t4ss=True)])
    assert len(combine_modes.new_marker_candidates(spot, marks)) == 0


def test_a_marker_candidate_outside_every_spot_candidate_is_kept_without_nesting():
    spot = _spots([{"region_id": "RGP_0", "contig": "c1", "start": 1, "end": 1000}])
    marks = pd.DataFrame([_mark("MRK_1", 500_000, 560_000, t4ss=True)])
    kept = combine_modes.new_marker_candidates(spot, marks)
    assert len(kept) == 1 and pd.isna(kept.iloc[0]["nested_in"])


def test_a_translocase_alone_does_not_make_a_nested_element():
    spot = _spots([{"region_id": "RGP_0", "contig": "c1", "start": 1, "end": 500_000}])
    marks = pd.DataFrame([_mark("MRK_1", 10_000, 60_000, translocase=True)])
    assert len(combine_modes.new_marker_candidates(spot, marks)) == 0


# --- split_regions: tandem arrays in one spot region -----------------------------------

import split_regions as sr


def _core(rid, lo, hi, types="conj,relaxase,integrase", contig="c1"):
    return {"region_id": rid, "contig": contig, "core_start": str(lo), "core_end": str(hi),
            "marker_types": types}


def _trna(lo, hi, name="tRNA-Gly(gcc)", contig="c1"):
    return {"contig": contig, "start": str(lo), "end": str(hi), "name": name, "type": "tRNA"}


def _region(lo, hi, rid="RGP_0", contig="c1"):
    return {"region_id": rid, "genome": "g", "contig": contig, "start": str(lo),
            "end": str(hi), "length": str(hi - lo + 1), "coordinates": f"{lo}..{hi}",
            "n_orfs": "100", "rgp_ids": rid}


def test_only_cores_with_a_module_of_their_own_count():
    cores = [_core("MRK_1", 1000, 2000),
             _core("MRK_2", 5000, 6000, types="integrase"),          # no module
             _core("MRK_3", 8000, 9000, types="oriT")]
    got = sr.module_cores(cores, "c1", 1, 10_000)
    assert [c[2] for c in got] == ["MRK_1", "MRK_3"]


def test_overlapping_cores_are_one_element_not_two():
    cores = [_core("MRK_1", 1000, 5000), _core("MRK_2", 4000, 4500)]
    assert len(sr.module_cores(cores, "c1", 1, 10_000)) == 1


def test_cores_outside_the_region_are_ignored():
    cores = [_core("MRK_1", 1000, 2000), _core("MRK_2", 90_000, 95_000)]
    assert len(sr.module_cores(cores, "c1", 1, 10_000)) == 1


def test_a_trna_with_an_integrase_nearby_is_a_cut_point():
    """B. petrii: the GI1|GI2 junction is tRNA-Gly, 227 bp from an integrase."""
    region = _region(1_026_708, 1_595_424)
    cores = sr.module_cores([_core("MRK_1", 1_103_248, 1_157_603),
                             _core("MRK_3", 1_404_231, 1_559_633)], "c1",
                            1_026_708, 1_595_424)
    trnas = [_trna(1_339_485, 1_339_560)]
    integrases = [("c1", 1_339_258, 1_339_300)]
    cuts = sr.trna_cuts(region, trnas, integrases, 10_000, 5000)
    assert [(c["position"], c["used"], c["method"]) for c in cuts] \
        == [(1_339_485, True, "trna")]


def test_a_trna_without_an_integrase_is_not_a_cut_point():
    region = _region(1, 200_000)
    cores = sr.module_cores([_core("MRK_1", 1000, 2000), _core("MRK_2", 150_000, 160_000)],
                            "c1", 1, 200_000)
    cuts = sr.trna_cuts(region, [_trna(100_000, 100_075)], [("c1", 1, 50)], 10_000, 5000)
    assert [c["used"] for c in cuts] == [False]


def test_trnas_at_the_region_edges_are_not_cut_points():
    region = _region(1, 200_000)
    cores = sr.module_cores([_core("MRK_1", 1000, 2000), _core("MRK_2", 150_000, 160_000)],
                            "c1", 1, 200_000)
    trnas = [_trna(2000, 2075), _trna(199_000, 199_075)]
    assert sr.trna_cuts(region, trnas, [("c1", 2100, 2200)], 10_000, 5000) == []


def test_children_partition_the_parent_and_keep_its_provenance():
    region = _region(1000, 5000)
    genes = [{"region_id": "RGP_0", "gene": f"g{i}", "contig": "c1",
              "start": str(s), "stop": str(s + 100), "strand": "+", "family": "f",
              "partition": "shell"}
             for i, s in enumerate((1100, 2000, 3500, 4500))]
    cuts = [sr.cut(3000, "trna", "tRNA-Gly(gcc)", 200, True, "")]
    children, child_genes = sr.split_region(region, genes, cuts)
    assert [(int(c["start"]), int(c["end"])) for c in children] == [(1000, 2999), (3000, 5000)]
    assert [c["region_id"] for c in children] == ["RGP_0_S1", "RGP_0_S2"]
    assert all(c["split_from"] == "RGP_0" and c["split_by"] == "trna" for c in children)
    # the test above also pins that split_by records which rule made each boundary
    assert [int(c["split_parent_start"]) for c in children] == [1000, 1000]
    # genes follow their child, and none is lost
    assert [c["n_orfs"] for c in children] == [2, 2]
    assert len(child_genes) == 4
    assert {g["region_id"] for g in child_genes} == {"RGP_0_S1", "RGP_0_S2"}


def test_child_fasta_is_sliced_from_the_parent(tmp_path):
    (tmp_path / "RGP_0.fasta").write_text(">RGP_0 c1:1-40\n" + "ACGT" * 10 + "\n")
    parent = _region(1, 40)
    children, _ = sr.split_region(parent, [],
                                  [sr.cut(21, "trna", "tRNA-Gly(gcc)", 100, True, "")])
    assert sr.write_child_fasta(tmp_path, parent, children) == 2
    first = (tmp_path / "RGP_0_S1.fasta").read_text().splitlines()
    assert "".join(first[1:]) == ("ACGT" * 10)[:20]
    second = (tmp_path / "RGP_0_S2.fasta").read_text().splitlines()
    assert "".join(second[1:]) == ("ACGT" * 10)[20:]


# --- split_regions: the attachment-site cut rule ---------------------------------------
# Tandem elements share the att at their junction, so only one copy sits there and a DR
# *pair* search cannot find it. The att is seeded from a tRNA cut, then followed.

ATT = "TGGAGCGGGAGACGAGTC"


def _genome_with_att(spacing=100_000, junction_mismatches=2):
    """A synthetic array: att at the left edge, at a tRNA junction, and a near-copy."""
    import random
    random.seed(42)
    filler = lambda n: "".join(random.choice("ACGT") for _ in range(n))
    variant = "TGGAGCGGGAAACGAGAC" if junction_mismatches == 2 else ATT
    return (filler(spacing) + ATT + filler(spacing) + ATT + filler(spacing)
            + variant + filler(spacing))


def test_the_att_is_recovered_from_a_trna_anchor():
    """The anchor is a cut we already make; the att must not be assumed known."""
    seq = _genome_with_att()
    anchor = 100_000 + 18 + 100_000 + 1           # 1-based position of the second copy
    found = sr.att_from_anchor(seq, 1, len(seq), anchor, 15, 60)
    assert found is not None
    att, at_anchor, other = found
    assert att == ATT
    assert at_anchor == anchor
    assert other == 100_001                        # the first copy


def test_att_copies_are_found_with_mismatches_and_need_an_integrase():
    seq = _genome_with_att()
    region = _region(1, len(seq))
    junction = 100_000 + 18 + 100_000 + 18 + 100_000 + 1
    anchor = 100_000 + 18 + 100_000 + 1
    integrases = [("c1", junction - 500, junction - 200)]
    cuts = sr.att_cuts(seq, region, ATT, 2, 5000, integrases, 10_000, [anchor])
    used = [c for c in cuts if c["used"]]
    assert [c["position"] for c in used] == [junction]
    assert used[0]["method"] == "att" and used[0]["label"].endswith("/2mm")
    # without an integrase nearby the same copy is reported but not used
    none_used = sr.att_cuts(seq, region, ATT, 2, 5000, [], 10_000, [anchor])
    assert all(not c["used"] for c in none_used)


def test_a_stricter_mismatch_budget_misses_the_shared_junction():
    """At <= 1 mismatch the 2-mismatch junction copy is not seen at all; the exact copy
    elsewhere still is, which is why --att-max-mismatch defaults to 2."""
    seq = _genome_with_att()
    region = _region(1, len(seq))
    anchor = 100_000 + 18 + 100_000 + 1
    junction = 100_000 + 18 + 100_000 + 18 + 100_000 + 1
    found = sr.att_cuts(seq, region, ATT, 1, 5000, [("c1", 1, 10)], 10_000, [anchor])
    assert junction not in [c["position"] for c in found]
    assert [c["position"] for c in found] == [100_001]


def test_two_cuts_at_one_junction_are_merged():
    """A tRNA and an att copy at the same junction must not cut twice."""
    cuts = [sr.cut(1_339_485, "trna", "tRNA-Gly", 227, True, ""),
            sr.cut(1_339_490, "att", f"{ATT}/0mm", 227, True, ""),
            sr.cut(1_493_541, "att", f"{ATT}/2mm", 227, True, "")]
    out = sr.dedupe(cuts, 1000)
    used = [c for c in out if c["used"]]
    assert [c["position"] for c in used] == [1_339_485, 1_493_541]
    assert [c["reason"] for c in out if not c["used"]] == ["same junction as an earlier cut"]


def test_split_by_records_the_rule_that_made_each_boundary():
    region = _region(1000, 9000)
    cuts = [sr.cut(4000, "trna", "tRNA-Gly", 100, True, ""),
            sr.cut(7000, "att", f"{ATT}/2mm", 200, True, "")]
    children, _ = sr.split_region(region, [], cuts)
    assert [c["split_by"] for c in children] == ["trna", "trna+att", "att"]


# --- refine_edges: trim a region back to its attachment site ---------------------------
# Integration duplicates the att site, so a real element carries the same short sequence at
# both ends. When one edge is right and the other is far out, the att at the good edge
# locates the real one. ICE-GI6: 140,387 bp removed, published start recovered exactly.

import refine_edges as re_


def _att_genome(left_pad=50_000, elem=60_000, right_pad=90_000, att="TGGAGCGGGTGATGGGAA"):
    """Host - att - element - att - host, with the region reaching far past the left att."""
    import random
    random.seed(7)
    f = lambda n: "".join(random.choice("ACGT") for _ in range(n))
    return f(left_pad) + att + f(elem) + att + f(right_pad), left_pad, elem, att


def _genes(lo, hi, step=3000, module_at=None):
    out = []
    for i, s in enumerate(range(lo, hi, step)):
        out.append({"region_id": "R1", "gene": f"g{i}", "contig": "c1", "start": str(s),
                    "stop": str(s + 500), "strand": "+", "family": "f",
                    "partition": "cloud"})
    if module_at is not None:
        out.append({"region_id": "R1", "gene": "virb4", "contig": "c1",
                    "start": str(module_at), "stop": str(module_at + 900), "strand": "+",
                    "family": "f", "partition": "cloud"})
    return out


def _args(**kw):
    import argparse
    d = dict(integrase_dist=500, att_min_len=15, att_window=60, att_tol=60, max_copies=2,
             min_length=5000)
    d.update(kw)
    return argparse.Namespace(**d)


def test_the_att_at_the_good_edge_locates_the_real_far_edge():
    seq, left_pad, elem, att = _att_genome()
    # the element is att..att; the region starts 50 kb too early but ends at the right att
    att_l = left_pad + 1
    region_hi = left_pad + len(att) + elem + len(att)
    region = {"region_id": "R1", "genome": "g", "contig": "c1", "start": "1",
              "end": str(region_hi), "length": str(region_hi), "n_orfs": "10",
              "coordinates": f"1..{region_hi}"}
    genes = _genes(1, region_hi, module_at=left_pad + 20_000)
    integrases = [("c1", region_hi - 2000, region_hi - 300)]      # beside the right edge
    new, logs = re_.refine(region, genes, {"c1": seq}, integrases,
                           lambda gene: {"T4SS"} if gene == "virb4" else set(), _args())
    assert new["att_trimmed"] is True
    assert int(new["start"]) == att_l                 # the far edge recovered exactly
    assert int(new["end"]) == region_hi
    assert int(new["att_trim_left"]) == att_l - 1
    assert [l["trimmed"] for l in logs if l["trimmed"]] == [True]


def test_no_integrase_at_the_edge_means_no_trim():
    seq, left_pad, elem, att = _att_genome()
    region_hi = left_pad + len(att) + elem + len(att)
    region = {"region_id": "R1", "genome": "g", "contig": "c1", "start": "1",
              "end": str(region_hi), "length": str(region_hi), "n_orfs": "10",
              "coordinates": f"1..{region_hi}"}
    genes = _genes(1, region_hi, module_at=left_pad + 20_000)
    far = [("c1", region_hi - 40_000, region_hi - 39_000)]        # 39 kb away
    new, logs = re_.refine(region, genes, {"c1": seq}, far,
                           lambda gene: {"T4SS"}, _args())
    assert new["att_trimmed"] is False
    assert all(not l["trimmed"] for l in logs)
    assert any("no integrase within 500 bp" in l["reason"] for l in logs)


def test_a_trim_that_would_remove_the_module_is_refused():
    seq, left_pad, elem, att = _att_genome()
    region_hi = left_pad + len(att) + elem + len(att)
    region = {"region_id": "R1", "genome": "g", "contig": "c1", "start": "1",
              "end": str(region_hi), "length": str(region_hi), "n_orfs": "10",
              "coordinates": f"1..{region_hi}"}
    genes = _genes(1, region_hi, module_at=1000)      # the only module is in the overhang
    integrases = [("c1", region_hi - 2000, region_hi - 300)]
    new, logs = re_.refine(region, genes, {"c1": seq}, integrases,
                           lambda gene: {"T4SS"} if gene == "virb4" else set(), _args())
    assert new["att_trimmed"] is False
    assert any("no T4SS or relaxase left" in l["reason"] for l in logs)


def test_refinement_never_grows_a_region():
    seq, left_pad, elem, att = _att_genome()
    region_hi = left_pad + len(att) + elem + len(att)
    # a region that already equals the element: nothing to trim
    region = {"region_id": "R1", "genome": "g", "contig": "c1", "start": str(left_pad + 1),
              "end": str(region_hi), "length": str(region_hi - left_pad), "n_orfs": "5",
              "coordinates": f"{left_pad + 1}..{region_hi}"}
    genes = _genes(left_pad + 1, region_hi, module_at=left_pad + 20_000)
    integrases = [("c1", region_hi - 2000, region_hi - 300)]
    new, _ = re_.refine(region, genes, {"c1": seq}, integrases,
                        lambda gene: {"T4SS"} if gene == "virb4" else set(), _args())
    assert int(new["start"]) >= left_pad + 1 and int(new["end"]) <= region_hi


def test_the_module_test_accepts_any_relaxase_family():
    genes = _genes(1, 20_000, module_at=5000)
    assert re_.has_module(genes, 1, 20_000, lambda g: {"MOBQ"} if g == "virb4" else set())
    assert not re_.has_module(genes, 1, 20_000,
                              lambda g: {"Tyr"} if g == "virb4" else set())


# --- the --min-evidence waiver for a specific mobility marker --------------------------

def _marker_frame(**cols):
    """One region, no evidence except what cols sets."""
    base = {"orit": False, "translocase": False, "relaxase": False, "t4ss": False,
            "dconj_systems": ""}
    base.update(cols)
    return pd.DataFrame([base])


def test_a_lone_orit_waives_the_evidence_threshold():
    assert build_table.sole_marker_ok(_marker_frame(orit=True)).iloc[0]


def test_a_lone_translocase_waives_the_evidence_threshold():
    # includes a degenerate TraE: the validated M. hominis ICEs are found that way
    assert build_table.sole_marker_ok(_marker_frame(translocase=True)).iloc[0]


def test_a_relaxase_with_a_decayed_conjugation_system_waives_the_threshold():
    df = _marker_frame(relaxase=True, dconj_systems="dCONJ_typeT:c_dCONJ_typeT_16")
    assert build_table.sole_marker_ok(df).iloc[0]


def test_a_bare_relaxase_does_not_waive_the_threshold():
    assert not build_table.sole_marker_ok(_marker_frame(relaxase=True)).iloc[0]
    # an empty string and a missing value both mean "no system"
    assert not build_table.sole_marker_ok(_marker_frame(relaxase=True,
                                                        dconj_systems=None)).iloc[0]


def test_a_bare_t4ss_does_not_waive_the_threshold():
    assert not build_table.sole_marker_ok(_marker_frame(t4ss=True)).iloc[0]


def test_the_waiver_lets_a_single_orit_region_through_the_candidate_filter(tmp_path):
    """End to end: one region with an oriT and nothing else is a candidate at
    --min-evidence 2, while one with a bare relaxase is not."""
    res = tmp_path / "run"
    def tsv(rel, rows):
        path = res / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    rid = ["R_orit", "R_mob"]
    tsv("regions/regions.tsv", [{"region_id": r, "spot_id": "spot_1", "genome": "g", "contig": "c",
                                 "contig_length": 1000, "start": 1, "end": 100, "length": 100,
                                 "n_orfs": 10, "coordinates": "1..100", "contig_border": False,
                                 "whole_contig": False, "rgp_ids": r, "n_merged": 1,
                                 "rgp_start": 1, "rgp_end": 100, "extended_left": 0,
                                 "extended_right": 0, "extended_by": "", "trimmed_left": 0,
                                 "trimmed_right": 0} for r in rid])
    tsv("conjugation/conjugation.tsv", [
        {"region_id": r, "conj_system": False, "conj_systems": "", "dconj_system": False,
         "dconj_systems": "", "relaxase": r == "R_mob", "relaxase_types": "MOBC" if r == "R_mob" else "",
         "t4cp": False, "virb4": False, "n_conj_hits": 0} for r in rid])
    tsv("orit/orit.tsv", [{"region_id": r, "orit": r == "R_orit", "n_orit_hits": 0,
                           "orit_profiles": "", "orit_best_evalue": ""} for r in rid])
    tsv("gc/gc.tsv", [{"region_id": r, "region_gc": .5, "genome_gc": .5, "gc_diff": 0,
                       "gc_zscore": 0, "flank_up_gc": .5, "flank_down_gc": .5, "flank_gc": .5,
                       "gc_diff_flank": 0} for r in rid])
    tsv("dr/dr.tsv", [{**dict.fromkeys(direct_repeats.FIELDS), "region_id": r, "dr": False}
                      for r in rid])
    tsv("integrase/integrase.tsv", [{"region_id": r, "integrase": False, "integrase_types": "",
                                     "n_integrases": 0, "integrase_end_dist": "",
                                     "dde_transposase": False} for r in rid])
    tsv("trna/trna.tsv", [{"region_id": r, "trna": False, "trna_name": "", "trna_end": "",
                           "trna_dist": "", "trna_dr_overlap": False} for r in rid])
    tsv("translocase/translocase.tsv", [
        {"region_id": r, "translocase": False, "translocase_rule": "",
         "translocase_degenerate": False, "n_translocase": 0, "translocase_genes": "",
         "translocase_max_len": "", "translocase_max_score": ""} for r in rid])
    tsv("ppanggolin/spots.tsv", [{"spot_id": "spot_1", "rgp_id": r} for r in rid])
    tsv("ppanggolin/regions_of_genomic_plasticity.tsv",
        [{"region": r, "genome": "g"} for r in rid])
    for r in rid:
        (res / "regions" / "fasta").mkdir(parents=True, exist_ok=True)
        (res / "regions" / "fasta" / f"{r}.fasta").write_text(f">{r}\nACGT\n")
    argv = sys.argv
    sys.argv = ["build_table.py", "--results", str(res)]
    try:
        build_table.main()
    finally:
        sys.argv = argv
    cand = pd.read_csv(res / "final" / "ice_candidates.tsv", sep="\t")
    assert list(cand["region_id"]) == ["R_orit"]
    assert int(cand["evidence_count"].iloc[0]) == 1


# --- translocase as a marker-mode seed -------------------------------------------------

def test_a_translocase_cluster_is_kept_on_its_own():
    """AICEs and Mollicute ICEs have no second marker type to pair it with."""
    assert fmr.keep_cluster([(0, 1, 100, {"translocase"})], min_markers=2)


def test_an_integrase_or_conj_cluster_still_needs_a_second_marker_type():
    assert not fmr.keep_cluster([(0, 1, 100, {"integrase"})], min_markers=2)
    assert not fmr.keep_cluster([(0, 1, 100, {"conj"})], min_markers=2)
    assert fmr.keep_cluster(
        [(0, 1, 100, {"conj"}), (1, 200, 300, {"integrase"})], min_markers=2)


def test_translocase_markers_applies_the_same_filters_as_the_evidence_step(tmp_path):
    """A kept TraE, a chromosomal FtsK (alpha domain) and a sub-floor hit."""
    hmm = tmp_path / "translocase.hmm"
    hmm.write_text("".join(
        f"ACC   {acc}.1\nGA    24.0 24.0;\n" for acc in ("PF01580", "PF09397", "PF17854")))
    d = tmp_path / "hmmsearch"
    d.mkdir()
    def line(gene, acc, score, seq_len=600):
        """One --domtblout row; read_domtbl needs fields 0,2,3,4,5,6,7,12,15,16."""
        f = ["-"] * 23
        f[0], f[2], f[3], f[4], f[5] = gene, str(seq_len), acc, acc + ".1", "200"
        f[6], f[7], f[12] = "1e-9", str(score), "1e-9"
        f[15], f[16] = "1", "200"
        return " ".join(f)
    (d / "g1.domtbl").write_text("\n".join([
        line("traB", "PF01580", 21.0),                      # kept: above the 20 floor
        line("ftsK", "PF01580", 300.0, seq_len=800),
        line("ftsK", "PF17854", 60.0, seq_len=800),         # chromosomal architecture
        line("weak", "PF01580", 17.4),                       # below the floor
    ]) + "\n")
    got = fmr.translocase_markers(d, hmm, min_score=20.0)
    assert got == {"g1": {"traB"}}


def test_an_att_pair_on_a_trna_stands_in_for_the_integrase_in_the_trab_rule(tmp_path):
    """SLP1's region has a 94 bp repeat on tRNA-Tyr and no detectable recombinase."""
    hmm = tmp_path / "translocase.hmm"
    hmm.write_text("".join(
        f"ACC   {acc}.1\nGA    24.0 24.0;\n" for acc in ("PF01580", "PF09397", "PF17854")))
    def tsv(name, rows):
        path = tmp_path / name
        pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
        return path
    regions = tsv("regions.tsv", [{"region_id": "R1", "genome": "g", "contig": "c",
                                   "start": 1, "end": 20000, "length": 20000}])
    rgenes = tsv("region_genes.tsv", [{"region_id": "R1", "gene": "traB", "contig": "c",
                                       "start": 100, "stop": 2000, "strand": "+",
                                       "family": "f", "partition": "cloud"}])
    integ = tsv("integrase.tsv", [{"region_id": "R1", "integrase": False,
                                   "integrase_types": "", "n_integrases": 0}])
    hs = tmp_path / "hmmsearch"
    hs.mkdir()
    f = ["-"] * 23
    f[0], f[2], f[3], f[4], f[5] = "traB", "650", "PF01580", "PF01580.1", "200"
    f[6], f[7], f[12] = "1e-30", "120.0", "1e-30"
    f[15], f[16] = "1", "200"
    (hs / "g.domtbl").write_text(" ".join(f) + "\n")

    def run(trna_rows):
        out = tmp_path / f"out{len(list(tmp_path.glob('out*')))}"
        trna = tsv(f"trna{out.name}.tsv", trna_rows)
        argv = sys.argv
        sys.argv = ["summarize_translocase.py", "--regions", str(regions),
                    "--region-genes", str(rgenes), "--hmmsearch", str(hs),
                    "--integrase", str(integ), "--hmm", str(hmm),
                    "--trna", str(trna), "-o", str(out)]
        try:
            summarize_translocase.main()
        finally:
            sys.argv = argv
        return pd.read_csv(out / "translocase.tsv", sep="\t").iloc[0]

    with_att = run([{"region_id": "R1", "trna_adjacent": True, "trna_dr_overlap": True}])
    assert bool(with_att["translocase"]) and with_att["translocase_rule"] == "traB"
    without = run([{"region_id": "R1", "trna_adjacent": True, "trna_dr_overlap": False}])
    assert not bool(without["translocase"])        # no integrase and no att pair


# --- the integrase sequence-GA filter --------------------------------------------------

def test_sequence_cutoffs_reads_only_the_first_ga_number(tmp_path):
    hmm = tmp_path / "x.hmm"
    hmm.write_text("ACC   PF00589.28\nGA    27.1 27.1;\nACC   PF07508.21\nGA    21.1 21.0;\n")
    assert filter_integrase_hits.sequence_cutoffs(hmm) == {"PF00589": 27.1, "PF07508": 21.1}


def test_the_filter_keeps_a_hit_that_clears_the_sequence_ga_but_not_the_domain_ga():
    """SLP1's integrase: sequence 27.7 >= 27.1, best domain 24.8 < 27.1."""
    def row(seq_score, dom_score, acc="PF00589.28"):
        f = ["-"] * 23
        f[0], f[2], f[3], f[4] = "prot", "455", "Phage_integrase", acc
        f[6], f[7], f[13] = "1.9e-09", str(seq_score), str(dom_score)
        return " ".join(f) + "\n"
    ga = {"PF00589": 27.1}
    kept = filter_integrase_hits.filter_domtbl([row(27.7, 24.8)], ga)
    assert len(kept) == 1                      # the SLP1 case survives
    assert filter_integrase_hits.filter_domtbl([row(26.9, 24.8)], ga) == []   # below seq GA
    assert len(filter_integrase_hits.filter_domtbl([row(40.0, 39.0)], ga)) == 1


def test_the_filter_keeps_comments_and_drops_profiles_with_no_cutoff():
    header = "# target name        accession  tlen query name\n"
    f = ["-"] * 23
    f[0], f[2], f[3], f[4], f[7], f[13] = "p", "100", "Unknown", "PF99999.1", "99.0", "99.0"
    rows = [header, " ".join(f) + "\n"]
    out = filter_integrase_hits.filter_domtbl(rows, {"PF00589": 27.1})
    assert out == [header]                     # unknown profile: no cutoff, not kept


# --- single-genome mode: pyrodigal annotation in PPanGGOLiN's shape --------------------

def test_annotate_genomes_writes_the_tables_marker_mode_reads(tmp_path):
    """A real gene call on a small synthetic contig, in PPanGGOLiN's layout."""
    import random
    random.seed(42)
    # a contig long enough for pyrodigal's metagenomic models to call something
    seq = "".join(random.choice("ACGT") for _ in range(30000))
    fasta = tmp_path / "g1.fna"
    fasta.write_text(">c1\n" + "\n".join(seq[i:i + 70] for i in range(0, len(seq), 70)) + "\n")
    flist = tmp_path / "genomes.fasta.list"
    flist.write_text(f"g1\t{fasta}\n")
    out, prot = tmp_path / "ppg", tmp_path / "proteins"
    argv = sys.argv
    sys.argv = ["annotate_genomes.py", "--fasta-list", str(flist), "-o", str(out),
                "--proteins", str(prot)]
    try:
        annotate_genomes.main()
    finally:
        sys.argv = argv

    table = pd.read_csv(out / "table" / "g1.tsv", sep="\t")
    assert list(table.columns) == annotate_genomes.TABLE_COLS
    assert len(table) > 0
    assert set(table["contig"]) == {"c1"}
    assert set(table["strand"]) <= {"+", "-"}
    # family must be unique per gene: find_marker_regions counts genomes per family
    assert table["family"].nunique() == len(table)
    assert (table["gene"] == table["family"]).all()
    assert set(table["partition"]) == {"cloud"}
    assert table["RGP"].isna().all() or (table["RGP"].fillna("") == "").all()

    # build_table.py reads both of these unconditionally
    assert list(pd.read_csv(out / "spots.tsv", sep="\t").columns) == ["spot_id", "rgp_id"]
    assert len(pd.read_csv(out / "spots.tsv", sep="\t")) == 0
    rgp = pd.read_csv(out / "regions_of_genomic_plasticity.tsv", sep="\t")
    assert "region" in rgp.columns and "genome" in rgp.columns and len(rgp) == 0

    # MacSyFinder's layout, so detect_conjugation.sh can skip pangenome.h5
    assert (prot / "g1.faa").is_file()
    assert (prot / "by_contig" / "g1" / "c1.faa").is_file()
    n_prot = (prot / "g1.faa").read_text().count(">")
    assert n_prot == len(table)
    assert "*" not in (prot / "g1.faa").read_text()      # stop codons stripped
    assert (out / "versions.txt").is_file()


def test_gene_rows_numbers_genes_like_ppanggolin():
    class G:
        def __init__(self, b, e, st):
            self.begin, self.end, self.strand = b, e, st
    rows = annotate_genomes.gene_rows("GCA_1", {"c1": [G(10, 100, 1), G(200, 300, -1)]})
    assert [r["gene"] for r in rows] == ["GCA_1_CDS_0001", "GCA_1_CDS_0002"]
    assert [r["strand"] for r in rows] == ["+", "-"]
    assert rows[0]["start"] == 10 and rows[0]["stop"] == 100


# --- pick_translation_table: the rule, not the gene calling -------------------------

def test_choose_table_keeps_the_default_above_the_threshold():
    # a normal bacterial genome: fallback is never even measured
    which, reason = pick_translation_table.choose_table(0.854, None, 0.80)
    assert which == "default"
    assert "85.4%" in reason and ">= 80%" in reason


def test_choose_table_switches_when_the_fallback_is_denser():
    # the M. agalactiae case: 68.7% at table 11, 88.9% at table 4
    which, reason = pick_translation_table.choose_table(0.687, 0.889, 0.80)
    assert which == "fallback"
    assert "88.9%" in reason


def test_choose_table_rolls_back_when_the_fallback_is_no_better():
    # a merely unusual genome - draft, repeat-rich - keeps table 11
    assert pick_translation_table.choose_table(0.70, 0.61, 0.80)[0] == "default"
    # any improvement counts, but an exact tie is not an improvement
    assert pick_translation_table.choose_table(0.70, 0.70, 0.80)[0] == "default"
    assert pick_translation_table.choose_table(0.70, 0.7001, 0.80)[0] == "fallback"


def test_choose_table_keeps_the_default_when_the_fallback_was_not_measured():
    which, reason = pick_translation_table.choose_table(0.70, None, 0.80)
    assert which == "default" and "not measured" in reason


def test_majority_table_wins_and_ties_go_to_the_lower_table():
    assert pick_translation_table.majority_table([11, 11, 4]) == 11
    assert pick_translation_table.majority_table([4, 4, 11]) == 4
    assert pick_translation_table.majority_table([4, 11]) == 4        # tie -> lower
    assert pick_translation_table.majority_table([11]) == 11


def test_coding_density_is_higher_with_the_right_code(tmp_path):
    # A synthetic ORF whose only in-frame TGA is internal: read as a stop under table 11,
    # as tryptophan under table 4, so table 4 should cover at least as much sequence.
    import random
    random.seed(0)
    codons = [c for c in ("ATG", "AAA", "GGC", "TTT", "CTG", "GAT", "TGG", "CGC")]
    orf = "ATG" + "".join(random.choice(codons) for _ in range(400)) + "TGA" \
          + "".join(random.choice(codons) for _ in range(400)) + "TAA"
    seq = ("ATGC" * 500) + orf * 12 + ("ATGC" * 500)
    d11 = pick_translation_table.coding_density([seq], 11)
    d4 = pick_translation_table.coding_density([seq], 4)
    assert 0.0 <= d11 <= 1.0 and 0.0 <= d4 <= 1.0
    assert d4 >= d11
