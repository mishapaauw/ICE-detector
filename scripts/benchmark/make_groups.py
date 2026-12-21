#!/usr/bin/env python
"""Group the benchmark genomes into one ICE-detector run per species.

    python scripts/benchmark/make_groups.py

A group = all focal genomes of one species_taxid plus the comparator genomes assigned to
them (comparators are shared between the focal genomes of a species: `focal_accession` in
comparator_manifest.tsv is a ;-list). Writes results/benchmark/groups.tsv, the work list
for run_species.py / score_species.py.

run_mode:
  both     >= 4 genomes: PPanGGOLiN spots plus marker mode (the shipped default)
  markers  2-3 genomes: too few for meaningful spots
  single   1 genome: no pangenome is possible, so run_all.py --no-pangenome annotates
           with pyrodigal and runs marker mode only (annotate_genomes.py)
"""
import argparse
from collections import Counter, defaultdict

from bench_common import (GROUPS_TSV, MANIFEST, OUT, TRUTH_TSV, genome_fasta, group_id,
                          load_truth, read_tsv, write_tsv)

FIELDS = ["group_id", "species", "species_taxid", "run_mode", "n_genomes", "n_focal",
          "n_comparators", "n_elements", "iceberg_ids", "focal_accessions",
          "comparator_accessions", "missing_genomes", "focal_assembly_levels"]
MIN_GENOMES_FOR_SPOTS = 4


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("-o", "--out", default=str(GROUPS_TSV))
    ap.add_argument("--truth", default=str(TRUTH_TSV))
    args = ap.parse_args()

    manifest = read_tsv(MANIFEST)
    focal_rows = [r for r in manifest if r["role"] == "focal"]
    groups = defaultdict(lambda: {"focal": [], "comparators": [], "levels": []})
    key_of_focal = {}
    for r in focal_rows:
        gid = group_id(r["species_taxid"], r["species"])
        g = groups[gid]
        g["species"], g["species_taxid"] = r["species"], r["species_taxid"]
        g["focal"].append(r["accession"])
        g["levels"].append(r["assembly_level"])
        key_of_focal[r["accession"]] = gid
    for r in manifest:
        if r["role"] != "comparator":
            continue
        gids = {key_of_focal[a] for a in r["focal_accession"].split(";") if a in key_of_focal}
        for gid in gids:                      # a comparator is shared by a species' focals
            groups[gid]["comparators"].append(r["accession"])

    truth_by_group = defaultdict(list)
    for t in load_truth(path=args.truth):
        truth_by_group[t["group_id"]].append(t["iceberg_id"])

    rows, missing_all = [], set()
    for gid, g in sorted(groups.items()):
        focal = sorted(set(g["focal"]))
        comps = sorted(set(g["comparators"]))
        missing = [a for a in focal + comps if genome_fasta(a) is None]
        missing_all.update(missing)
        if set(missing) & set(focal):
            raise SystemExit(f"[groups] focal genome(s) not downloaded in {gid}: {missing}")
        comps = [a for a in comps if a not in set(missing)]
        n = len(focal) + len(comps)
        mode = "both" if n >= MIN_GENOMES_FOR_SPOTS else ("markers" if n > 1 else "single")
        rows.append({
            "group_id": gid, "species": g["species"], "species_taxid": g["species_taxid"],
            "run_mode": mode, "n_genomes": n, "n_focal": len(focal),
            "n_comparators": len(comps), "n_elements": len(truth_by_group.get(gid, [])),
            "iceberg_ids": ";".join(truth_by_group.get(gid, [])),
            "focal_accessions": ";".join(focal), "comparator_accessions": ";".join(comps),
            "missing_genomes": ";".join(missing),
            "focal_assembly_levels": ";".join(g["levels"]),
        })

    OUT.mkdir(parents=True, exist_ok=True)
    write_tsv(args.out, rows, FIELDS)
    n_focal = sum(r["n_focal"] for r in rows)
    n_elem = sum(r["n_elements"] for r in rows)
    print(f"[groups] wrote {args.out}: {len(rows)} groups, {n_focal} focal genomes, "
          f"{sum(r['n_comparators'] for r in rows)} comparator slots, {n_elem} elements")
    print(f"[groups] run_mode: {dict(Counter(r['run_mode'] for r in rows))}")
    print(f"[groups] group sizes: {dict(sorted(Counter(r['n_genomes'] for r in rows).items()))}")
    if missing_all:
        print(f"[groups] comparator genomes not downloaded, skipped: {sorted(missing_all)}")
    for r in rows:
        if r["run_mode"] != "both":
            print(f"[groups] {r['run_mode']}: {r['group_id']} ({r['n_genomes']} genome(s), "
                  f"{r['n_elements']} element(s))")


if __name__ == "__main__":
    main()
