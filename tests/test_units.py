"""Fast unit tests for the pipeline scripts (no external tools needed).

Run inside the ICE-detector env:  pytest
"""
import numpy as np
import pandas as pd
import pytest

import build_table
import common
import extract_regions
import gc_content
import make_fasta_list
import summarize_orit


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

def test_build_table_counts_seven_evidence_items(tmp_path):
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
    assert out.loc["R1", "evidence_count"] == 7 and out.loc["R1", "category"] == "ICE"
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
