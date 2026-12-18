#!/usr/bin/env python
"""Build the benchmark ground truth from the ICEberg 3.0 tables in data/benchmark/.

    python scripts/benchmark/make_ground_truth.py

Keeps the experimentally validated ICEs/IMEs whose coordinates point into a focal assembly
(genome_context == assembled_replicon), resolves which contig of that assembly the
coordinates are on, and writes results/benchmark/ground_truth.tsv (one row per
element-genome pair). data/benchmark/ is only read.
"""
import argparse
import sys
from collections import Counter

from bench_common import (BENCH, EXCLUDED, GENOME_DIR, ICE_TABLE, IME_TABLE, MANIFEST, OUT,
                          TRUTH_TSV, contig_lengths, genome_fasta, group_id,
                          load_accession_map, read_tsv, write_tsv)

FIELDS = ["iceberg_id", "name", "type", "family", "focal_accession", "group_id", "species",
          "species_taxid", "contig", "contig_length", "contig_source", "coord_start",
          "coord_end", "truth_length", "size_bp", "gc_ice", "insertion_site",
          "sequence_note", "score_boundaries", "excluded", "exclude_reason"]

NO_BOUNDARY_NOTES = ("partial", "without defined boundaries")


def resolve_contig(row, lengths, acc_map):
    """(contig, how) for an element's coordinates in its assembly; how = why that contig."""
    host, asm, end = row["host_accession"], row["assembly_gca"], int(row["coord_end"])
    if host in lengths:
        return host, "header_match"
    curated = acc_map.get((host, asm))
    if curated:
        if curated not in lengths:
            sys.exit(f"[ground_truth] {asm}: curated contig {curated} not in the FASTA")
        if lengths[curated] < end:
            sys.exit(f"[ground_truth] {asm}: curated contig {curated} is shorter than "
                     f"coord_end {end}")
        return curated, "curated_map"
    if len(lengths) == 1:
        only = next(iter(lengths))
        return only, "single_contig"
    fits = [c for c, l in lengths.items() if l >= end]
    if len(fits) == 1:
        return fits[0], "length_unique"
    return "", f"unresolved ({len(fits)} of {len(lengths)} contigs long enough)"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("-o", "--out", default=str(TRUTH_TSV))
    ap.add_argument("--expect-scorable", type=int, default=73,
                    help="fail if a different number of scorable pairs comes out (0 = no check)")
    args = ap.parse_args()

    manifest = read_tsv(MANIFEST)
    focal = {r["accession"]: r for r in manifest if r["role"] == "focal"}
    elements = read_tsv(ICE_TABLE) + read_tsv(IME_TABLE)

    pairs = [r for r in elements
             if r["genome_context"] == "assembled_replicon" and r["assembly_gca"] in focal]
    print(f"[ground_truth] {len(elements)} experimental elements -> {len(pairs)} "
          f"element-genome pairs on {len({r['assembly_gca'] for r in pairs})} focal genomes")

    acc_map = load_accession_map()
    lengths_cache, rows, unresolved = {}, [], []
    for r in sorted(pairs, key=lambda r: (r["assembly_gca"], int(r["coord_start"]))):
        asm = r["assembly_gca"]
        if asm not in lengths_cache:
            fasta = genome_fasta(asm)
            if fasta is None:
                sys.exit(f"[ground_truth] focal assembly not downloaded: {asm} "
                         f"(expected under {GENOME_DIR})")
            lengths_cache[asm] = contig_lengths(fasta)
        lengths = lengths_cache[asm]
        contig, how = resolve_contig(r, lengths, acc_map)
        excluded = r["iceberg_id"] in EXCLUDED
        reason = EXCLUDED.get(r["iceberg_id"], "")
        if not contig and not excluded:
            excluded, reason = True, f"contig could not be resolved: {how}"
            unresolved.append(r["iceberg_id"])
        note = r["sequence_note"] or ""
        start, end = int(r["coord_start"]), int(r["coord_end"])
        if contig and end > lengths[contig] and not excluded:
            sys.exit(f"[ground_truth] {r['iceberg_id']}: coord_end {end} is past the end of "
                     f"{contig} ({lengths[contig]} bp)")
        fm = focal[asm]
        rows.append({
            "iceberg_id": r["iceberg_id"], "name": r["name"], "type": r["type"],
            "family": r["family"], "focal_accession": asm,
            "group_id": group_id(fm["species_taxid"], fm["species"]),
            "species": fm["species"], "species_taxid": fm["species_taxid"],
            "contig": contig, "contig_length": lengths.get(contig, ""),
            "contig_source": how, "coord_start": start, "coord_end": end,
            "truth_length": end - start + 1, "size_bp": r["size_bp"], "gc_ice": r["gc_ice"],
            "insertion_site": r["insertion_site"], "sequence_note": note,
            "score_boundaries": not any(k in note.lower() for k in NO_BOUNDARY_NOTES),
            "excluded": excluded, "exclude_reason": reason,
        })

    for row in rows:
        if row["excluded"] or not row["size_bp"]:
            continue
        if abs(row["truth_length"] - int(row["size_bp"])) > 1:
            print(f"[ground_truth] note: {row['iceberg_id']} ({row['name']}) coordinates span "
                  f"{row['truth_length']} bp but size_bp says {row['size_bp']}")

    OUT.mkdir(parents=True, exist_ok=True)
    write_tsv(args.out, rows, FIELDS)
    scorable = [r for r in rows if not r["excluded"]]
    print(f"[ground_truth] wrote {args.out}: {len(rows)} pairs, {len(scorable)} scorable, "
          f"{len(rows) - len(scorable)} excluded")
    print(f"[ground_truth] contig resolution: "
          f"{dict(Counter(r['contig_source'] for r in rows))}")
    print(f"[ground_truth] boundaries not scored (partial / undefined): "
          f"{sum(1 for r in scorable if not r['score_boundaries'])}")
    for r in rows:
        if r["excluded"]:
            print(f"[ground_truth] excluded {r['iceberg_id']} ({r['name']}): "
                  f"{r['exclude_reason']}")
    if unresolved:
        sys.exit(f"[ground_truth] unresolved contigs: {unresolved}")
    if args.expect_scorable and len(scorable) != args.expect_scorable:
        sys.exit(f"[ground_truth] expected {args.expect_scorable} scorable pairs, got "
                 f"{len(scorable)} -- check {BENCH}/DATA_NOTES.md and rerun with "
                 "--expect-scorable 0 if the data set changed on purpose")


if __name__ == "__main__":
    main()
