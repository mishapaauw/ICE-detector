"""Helpers shared by the benchmark scripts (paths, groups, ground truth, overlap maths).

The benchmark compares ICE-detector calls with experimentally validated ICEs/IMEs from
ICEberg 3.0 (data/benchmark/). Comparator genomes are NOT verified negatives, so nothing
here computes precision; see docs/benchmark.md.
"""
import csv
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from common import read_tsv, write_tsv  # noqa: E402  (shared pipeline helpers)

BENCH = ROOT / "data" / "benchmark"
GENOME_DIR = BENCH / "genomes" / "ncbi_dataset" / "data"
MANIFEST = BENCH / "comparator_manifest.tsv"
ICE_TABLE = BENCH / "ICE_experimental_all_assemblies.tsv"
IME_TABLE = BENCH / "IME_experimental_all_assemblies.tsv"
ACCESSION_MAP = ROOT / "config" / "benchmark" / "accession_map.tsv"
OUT = ROOT / "results" / "benchmark"
GROUPS_TSV = OUT / "groups.tsv"
TRUTH_TSV = OUT / "ground_truth.tsv"

# Excluded from scoring, per data/benchmark/DATA_NOTES.md.
EXCLUDED = {
    "1088": "host accession ALIU00000000 is a WGS project placeholder, not a sequence",
    "1452": "assembly GCA_014394985.1 suppressed at NCBI; not in the manifest",
    "1741": "accession AMWJ02000001.1 not found at NCBI; not in the manifest",
}
# Hit rule (see plan / docs/benchmark.md).
HIT_RECIPROCAL = 0.5
PARTIAL_FRAC = 0.1
PARTIAL_BP = 1000


def git_version():
    """Which ICE-detector this is: commit, branch and whether the tree was modified.

    Recorded in every benchmark output so a result can be traced back to the code that
    produced it. `dirty` = uncommitted changes were present; then the commit alone does not
    reproduce the run.
    """
    def git(*args, default=""):
        try:
            out = subprocess.run(["git", "-C", str(ROOT), *args], capture_output=True,
                                 text=True, timeout=10)
        except (OSError, subprocess.SubprocessError):
            return default
        return out.stdout.strip() if out.returncode == 0 else default

    commit = git("rev-parse", "HEAD", default="unknown")
    status = git("status", "--porcelain")
    return {
        "icedetector_commit": commit,
        "icedetector_commit_short": commit[:12],
        "icedetector_branch": git("rev-parse", "--abbrev-ref", "HEAD", default="unknown"),
        "icedetector_describe": git("describe", "--tags", "--always", "--dirty",
                                    default=commit[:12]),
        "icedetector_dirty": bool(status),
        "icedetector_modified_files": ";".join(
            line.split(maxsplit=1)[-1] for line in status.splitlines()
            if line[:2].strip() != "??"),
    }


GIT_FIELDS = ["icedetector_commit", "icedetector_commit_short", "icedetector_branch",
              "icedetector_describe", "icedetector_dirty", "icedetector_modified_files"]


def slug(text):
    """'Bacillus subtilis' -> 'Bacillus_subtilis'; safe for a folder name."""
    return re.sub(r"_+", "_", re.sub(r"[^A-Za-z0-9]+", "_", text)).strip("_")


def group_id(species_taxid, species):
    return f"{species_taxid}_{slug(species)}"


def genome_fasta(accession):
    """Path of the downloaded FASTA of an assembly, or None if it was not downloaded."""
    hits = sorted((GENOME_DIR / accession).glob("*.fna"))
    return hits[0] if hits else None


def contig_lengths(path):
    """{contig name: length} of a FASTA, in file order."""
    lengths, name = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                lengths[name] = 0
            elif name:
                lengths[name] += len(line.strip())
    return lengths


def load_accession_map():
    """{(host_accession, assembly): contig} from the curated map, if it exists."""
    if not ACCESSION_MAP.exists():
        return {}
    return {(r["host_accession"], r["assembly"]): r["contig"]
            for r in read_tsv(ACCESSION_MAP, comment="#")}


def load_groups(path=GROUPS_TSV):
    """Rows of groups.tsv with the ;-joined accession lists split into lists."""
    rows = read_tsv(path)
    for r in rows:
        r["focal"] = [a for a in r["focal_accessions"].split(";") if a]
        r["comparators"] = [a for a in r["comparator_accessions"].split(";") if a]
        r["genomes"] = r["focal"] + r["comparators"]
    return rows


def get_group(gid, path=GROUPS_TSV):
    for r in load_groups(path):
        if r["group_id"] == gid:
            return r
    sys.exit(f"group not found: {gid} (known groups are in {path})")


def load_truth(gid=None, path=TRUTH_TSV, include_excluded=False):
    """Ground-truth rows, by default only the scorable ones, optionally for one group."""
    rows = read_tsv(path)
    for r in rows:
        r["coord_start"], r["coord_end"] = int(r["coord_start"]), int(r["coord_end"])
        r["score_boundaries"] = r["score_boundaries"] == "True"
        r["excluded"] = r["excluded"] == "True"
    if not include_excluded:
        rows = [r for r in rows if not r["excluded"]]
    if gid:
        rows = [r for r in rows if r["group_id"] == gid]
    return rows


def overlap_bp(a_start, a_end, b_start, b_end):
    """bp shared by two 1-based inclusive intervals (0 if they do not overlap)."""
    return max(0, min(a_end, b_end) - max(a_start, b_start) + 1)


def compare(truth_start, truth_end, cand_start, cand_end, segments=None):
    """Overlap statistics of a candidate against a ground-truth element.

    frac_truth: how much of the element the candidate covers.
    frac_cand:  how much of the candidate the element covers.
    jaccard:    overlap / union.
    hit:        both fractions >= HIT_RECIPROCAL.
    partial:    at least PARTIAL_FRAC of the element, or PARTIAL_BP bp.

    segments: the candidate's parts, for a region that wraps the origin of a circular
    contig; cand_start/cand_end are still used for the boundary deltas.
    """
    segs = list(segments) if segments else [(cand_start, cand_end)]
    ov = sum(overlap_bp(truth_start, truth_end, s, e) for s, e in segs)
    tlen = truth_end - truth_start + 1
    clen = sum(e - s + 1 for s, e in segs)
    union = tlen + clen - ov
    frac_truth = ov / tlen if tlen else 0.0
    frac_cand = ov / clen if clen else 0.0
    return {
        "overlap_bp": ov,
        "frac_truth": round(frac_truth, 4),
        "frac_cand": round(frac_cand, 4),
        "jaccard": round(ov / union, 4) if union else 0.0,
        "hit": frac_truth >= HIT_RECIPROCAL and frac_cand >= HIT_RECIPROCAL,
        "partial": ov >= PARTIAL_BP or frac_truth >= PARTIAL_FRAC,
        "delta_start": cand_start - truth_start,
        "delta_end": cand_end - truth_end,
    }


def union_span(intervals):
    """(min start, max end, bp covered) of 1-based inclusive intervals; () if empty."""
    if not intervals:
        return None
    merged = []
    for s, e in sorted(intervals):
        if merged and s <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    covered = sum(e - s + 1 for s, e in merged)
    return min(s for s, _ in merged), max(e for _, e in merged), covered


def median(values):
    vals = sorted(v for v in values if v is not None)
    if not vals:
        return ""
    mid = len(vals) // 2
    return vals[mid] if len(vals) % 2 else (vals[mid - 1] + vals[mid]) / 2


__all__ = ["ROOT", "BENCH", "GENOME_DIR", "MANIFEST", "ICE_TABLE", "IME_TABLE", "OUT",
           "GROUPS_TSV", "TRUTH_TSV", "EXCLUDED", "HIT_RECIPROCAL", "read_tsv", "write_tsv",
           "slug", "group_id", "genome_fasta", "contig_lengths", "load_accession_map",
           "load_groups", "get_group", "load_truth", "overlap_bp", "compare", "union_span",
           "median", "csv", "git_version", "GIT_FIELDS"]
