"""End-to-end tests: the full pipeline (default --mode both) on data/test.

Slow (PPanGGOLiN + MacSyFinder + nhmmscan; ~2 min). Run inside the ICE-detector env:
    pytest -m slow
Needs the reference data in db/ (see db/README.md).

The pipeline runs once (module fixture); each test checks one property of that run.
Besides the expected-output snapshots, most tests check against something the
pipeline does not produce itself: the input FASTA files, the selection rules, and
agreement between the two independently computed modes. Tests that check a rule
over a set of rows also assert that the set is not empty, so they cannot pass
vacuously.
"""
import hashlib
import subprocess
import sys

import pandas as pd
import pytest

from conftest import ROOT

DATA = ROOT / "data" / "test"
EXPECTED_SPOTS = ROOT / "tests" / "expected" / "test_candidates.tsv"
EXPECTED_MARKERS = ROOT / "tests" / "expected" / "test_marker_candidates.tsv"
SPOT_COLS = ["region_id", "category", "mobility_genes", "evidence_count"]
# marker mode is about delineation, so its snapshot includes the edges and how they were set
MARKER_COLS = SPOT_COLS + ["start", "end", "boundary_left", "boundary_right"]

pytestmark = pytest.mark.slow


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    if not (ROOT / "db" / "macsy_models" / "CONJScan").exists() or \
            not (ROOT / "db" / "orit" / "oriT.hmm").exists():
        pytest.skip("reference data missing in db/ (see db/README.md)")
    out = tmp_path_factory.mktemp("run")
    before = {p.name: sha256(p) for p in sorted(DATA.glob("*.fasta"))}
    subprocess.run([sys.executable, ROOT / "scripts" / "run_all.py", DATA, "-o", out,
                    "--cpu", "4"], check=True)
    return out, before


def tsv(path):
    return pd.read_csv(path, sep="\t")


def norm(d, cols):
    return d[cols].fillna("").astype(str).sort_values("region_id").reset_index(drop=True)


# --- snapshots ----------------------------------------------------------------------------

def test_spot_candidates_match_expected(run):
    out, _ = run
    got = tsv(out / "spots" / "final" / "ice_candidates.tsv")
    exp = pd.read_csv(EXPECTED_SPOTS, sep="\t", comment="#")
    pd.testing.assert_frame_equal(norm(got, SPOT_COLS), norm(exp, SPOT_COLS))


def test_marker_candidates_match_expected(run):
    out, _ = run
    got = tsv(out / "markers" / "final" / "ice_candidates.tsv")
    exp = pd.read_csv(EXPECTED_MARKERS, sep="\t", comment="#")
    pd.testing.assert_frame_equal(norm(got, MARKER_COLS), norm(exp, MARKER_COLS))


# --- inputs and contigs ----------------------------------------------------------------------

def test_input_files_are_not_modified(run):
    out, before = run
    after = {p.name: sha256(p) for p in sorted(DATA.glob("*.fasta"))}
    assert after == before


def test_every_contig_listed_and_whole_plasmid_not_reported(run):
    out, _ = run
    contigs = tsv(out / "input_contigs.tsv")
    fasta = {g.stem: read_fasta(g) for g in DATA.glob("*.fasta")}
    assert sorted(contigs["contig"]) == sorted(c for seqs in fasta.values() for c in seqs)
    for _, r in contigs.iterrows():       # lengths taken from the input, not from the pipeline
        assert r["length"] == len(fasta[r["genome"]][r["contig"]])
    # barcode05 has a 65 kb conjugative plasmid: excluded, and in no region of either mode
    plasmid = "bc05_contig_2"
    excluded = tsv(out / "spots" / "regions" / "excluded_plasmid_regions.tsv")
    assert plasmid in set(excluded["contig"])
    for mode in ("spots", "markers"):
        regions = tsv(out / mode / "final" / "all_regions.tsv")
        assert plasmid not in set(regions["contig"])
        assert (regions["length"] / regions["contig_length"] < 0.9).all()
        assert ((regions["start"] >= 1) & (regions["end"] <= regions["contig_length"])).all()


# --- marker-mode rules, checked against spot mode ------------------------------------------

def test_marker_mode_finds_every_spot_candidate_with_a_relaxase(run):
    out, _ = run
    cmp_ = tsv(out / "combined" / "mode_comparison.tsv")
    spots = tsv(out / "spots" / "final" / "ice_candidates.tsv").set_index("region_id")
    with_relaxase = spots.index[spots["relaxase"]]
    assert len(with_relaxase) > 0
    found = cmp_.set_index("spot_region")["marker_region"]
    missing = [r for r in with_relaxase if pd.isna(found.get(r))]
    assert missing == []


def test_marker_mode_skips_conjugation_systems_without_relaxase(run):
    out, _ = run
    spots = tsv(out / "spots" / "final" / "ice_candidates.tsv")
    t4ss_only = spots[(spots["mobility_genes"] == "T4SS")]
    assert len(t4ss_only) > 0
    markers = tsv(out / "markers" / "final" / "all_regions.tsv")
    for _, s in t4ss_only.iterrows():
        hit = markers[(markers["contig"] == s["contig"]) & (markers["start"] <= s["end"]) &
                      (markers["end"] >= s["start"])]
        assert hit.empty, f"{s['region_id']} has a marker region: {hit['region_id'].tolist()}"


def test_dr_edges_agree_between_modes(run):
    """Spot mode searches DRs at region ends, marker mode in 250 kb windows around the
    core: two independent searches that must find the same att pair."""
    out, _ = run
    cmp_ = tsv(out / "combined" / "mode_comparison.tsv")
    both_dr = cmp_[(cmp_["spot_edge"] == "dr") & (cmp_["marker_boundary_left"] == "dr") &
                   (cmp_["marker_boundary_right"] == "dr")]
    assert len(both_dr) >= 5
    assert (both_dr["diff_left"] == 0).all() and (both_dr["diff_right"] == 0).all()


# --- combined result --------------------------------------------------------------------------

def test_combined_follows_the_50_percent_overlap_rule(run):
    out, _ = run
    spots = tsv(out / "spots" / "final" / "ice_candidates.tsv")
    markers = tsv(out / "markers" / "final" / "ice_candidates.tsv")
    combined = tsv(out / "combined" / "ice_candidates.tsv")
    assert set(combined.loc[combined["source"] == "spots", "region_id"]) == set(spots["region_id"])

    def covered(m):  # fraction of marker candidate m covered by spot candidates
        same = spots[spots["contig"] == m["contig"]]
        bp = sum(max(0, min(m["end"], s["end"]) - max(m["start"], s["start"]) + 1)
                 for _, s in same.iterrows())
        return bp / (m["end"] - m["start"] + 1)

    expected_new = {m["region_id"] for _, m in markers.iterrows() if covered(m) < 0.5}
    assert set(combined.loc[combined["source"] == "markers", "region_id"]) == expected_new
    assert len(combined) == len(spots) + len(expected_new)


def test_candidate_fasta_is_the_input_sequence(run):
    """Every combined FASTA must equal the input genome cut at the reported coordinates."""
    out, _ = run
    combined = tsv(out / "combined" / "ice_candidates.tsv")
    assert len(combined) > 0
    genomes = {g.stem: read_fasta(g) for g in DATA.glob("*.fasta")}
    for _, r in combined.iterrows():
        contig = genomes[r["genome"]][r["contig"]]
        expected = "".join(contig[int(a) - 1:int(b)]
                           for a, b in (seg.split("..") for seg in r["coordinates"].split(",")))
        got = read_fasta(out / "combined" / "ice_fasta" / f"{r['region_id']}.fasta")
        assert list(got.values()) == [expected], r["region_id"]
        assert len(expected) == r["length"]


def test_every_output_folder_records_versions(run):
    out, _ = run
    folders = [d for d in out.iterdir() if d.is_dir() and d.name not in ("logs", "spots", "markers")]
    for mode in ("spots", "markers"):
        folders += [d for d in (out / mode).iterdir() if d.is_dir() and d.name != "logs"]
    assert len(folders) >= 20
    missing = [str(d.relative_to(out)) for d in folders if not (d / "versions.txt").exists()]
    assert missing == []
