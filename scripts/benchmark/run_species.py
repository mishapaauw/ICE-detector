#!/usr/bin/env python
"""Run ICE-detector on one benchmark species group.

    python scripts/benchmark/run_species.py 1423_Bacillus_subtilis --cpu 8
    python scripts/benchmark/run_species.py 1423_Bacillus_subtilis --dry-run

Builds results/benchmark/<group_id>/input/ as symlinks named <accession>.fna to the
read-only FASTAs in data/benchmark/ (the inputs are never copied, renamed or modified;
the genome name in all output tables is the accession), then runs scripts/run_all.py with
the group's run_mode and otherwise shipped defaults, so the benchmark measures the tool as
it is released. Group definitions come from results/benchmark/groups.tsv (make_groups.py).
"""
import argparse
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

from bench_common import (GIT_FIELDS, OUT, ROOT, genome_fasta, get_group,
                          git_version, write_tsv)

RUN_ALL = ROOT / "scripts" / "run_all.py"


def link_inputs(group, indir, dry_run=False):
    """Symlink every genome of the group into indir as <accession>.fna. Returns the paths."""
    links = []
    for acc in group["genomes"]:
        src = genome_fasta(acc)
        if src is None:
            sys.exit(f"[run_species] genome not downloaded: {acc}")
        dst = indir / f"{acc}.fna"
        links.append(dst)
        if dry_run:
            continue
        indir.mkdir(parents=True, exist_ok=True)
        if dst.is_symlink() or dst.exists():
            dst.unlink()
        dst.symlink_to(src)
    return links


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("group_id")
    ap.add_argument("--cpu", type=int, default=8)
    ap.add_argument("--outroot", default=str(OUT))
    ap.add_argument("--mode", choices=["spots", "markers", "both"],
                    help="override the group's run_mode (default: from groups.tsv; a group "
                         "with one genome runs markers with --no-pangenome)")
    ap.add_argument("--dry-run", action="store_true", help="print the command, change nothing")
    ap.add_argument("--force", action="store_true", help="re-run even if this group is done")
    args = ap.parse_args()

    group = get_group(args.group_id)
    mode = args.mode or group["run_mode"]
    # A single genome has no pangenome: run_all.py annotates with pyrodigal and runs marker
    # mode only. It detects this by itself, but pass the flag so the command is explicit.
    single = mode == "single"
    if single:
        mode = "markers"

    base = Path(args.outroot) / args.group_id
    indir, rundir = base / "input", base / "run"
    final = rundir / "combined" / "ice_candidates.tsv"
    if final.exists() and not args.force:
        sys.exit(f"[run_species] already done: {final} (use --force to re-run)")

    cmd = [sys.executable, str(RUN_ALL), str(indir), "-o", str(rundir),
           "--cpu", str(args.cpu), "--mode", mode]
    if single:
        cmd.append("--no-pangenome")
    print(f"[run_species] {args.group_id}: {group['species']} "
          f"({group['n_focal']} focal + {group['n_comparators']} comparators = "
          f"{group['n_genomes']} genomes), mode {mode}, "
          f"{group['n_elements']} ground-truth element(s)")
    print(f"[run_species] {' '.join(cmd)}")
    if args.dry_run:
        link_inputs(group, indir, dry_run=True)
        print(f"[run_species] dry run: would link {group['n_genomes']} genomes into {indir}")
        return

    if args.force and rundir.exists():
        # `ppanggolin all -f` can fail on a directory that holds output of an interrupted
        # run ("gene family has not been associated to a partition"), so start clean.
        shutil.rmtree(rundir)
    link_inputs(group, indir)
    started = datetime.now(timezone.utc)
    t0 = time.monotonic()
    result = subprocess.run(cmd)
    wall = time.monotonic() - t0
    info = {
        "group_id": args.group_id, "species": group["species"],
        "species_taxid": group["species_taxid"], "mode": mode, "cpu": args.cpu,
        "n_genomes": group["n_genomes"], "n_focal": group["n_focal"],
        "n_comparators": group["n_comparators"], "n_elements": group["n_elements"],
        "genomes": ";".join(group["genomes"]),
        "started": f"{started:%Y-%m-%dT%H:%M:%SZ}",
        "wall_seconds": round(wall, 1), "exit_code": result.returncode,
        "command": " ".join(cmd),
    }
    info.update(git_version())      # which ICE-detector produced this run
    write_tsv(base / "run_info.tsv", [info], list(info))
    if info["icedetector_dirty"]:
        print("[run_species] WARNING: uncommitted changes in the working tree; the commit "
              f"recorded in run_info.tsv ({info['icedetector_commit_short']}) does not "
              "reproduce this run exactly")
    print(f"[run_species] {args.group_id} finished in {wall / 60:.1f} min "
          f"(exit {result.returncode}); info: {base / 'run_info.tsv'}")
    sys.exit(result.returncode)


if __name__ == "__main__":
    main()
