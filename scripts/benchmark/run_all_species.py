#!/usr/bin/env python
"""Run and score every benchmark species group, one after another.

    python scripts/benchmark/run_all_species.py --cpu 8
    python scripts/benchmark/run_all_species.py --only 1423_Bacillus_subtilis,488_N_mucosa

Sequential and resumable: results/benchmark/progress.tsv records every group that finished,
and a re-run skips those (--force re-runs them). Each group gets its own log in
logs/benchmark/<group_id>.log; the ICE-detector commit is recorded per group by
run_species.py. Every group is runnable: one with a single genome goes through
run_all.py --no-pangenome (pyrodigal + marker mode), and groups that still cannot run are
skipped with a note.
"""
import argparse
import csv
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

from bench_common import OUT, ROOT, load_groups, read_tsv

HERE = Path(__file__).resolve().parent
PROGRESS = OUT / "progress.tsv"
LOGDIR = ROOT / "logs" / "benchmark"
FIELDS = ["group_id", "species", "n_genomes", "n_elements", "run_mode", "status",
          "wall_seconds", "n_hit", "n_partial_only", "n_missed", "n_hit_all_regions",
          "n_hit_markers_regions", "finished"]


def done_groups(force=False):
    if force or not PROGRESS.exists():
        return {}
    return {r["group_id"]: r for r in read_tsv(PROGRESS)
            if r["status"] in ("ok", "ok_no_elements")}


def append_progress(row):
    new = not PROGRESS.exists()
    with open(PROGRESS, "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t", restval="")
        if new:
            w.writeheader()
        w.writerow({k: row.get(k, "") for k in FIELDS})


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cpu", type=int, default=8)
    ap.add_argument("--only", help="comma-separated group ids to run (default: all)")
    ap.add_argument("--force", action="store_true", help="re-run groups already finished")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    groups = load_groups()
    if args.only:
        wanted = {g.strip() for g in args.only.split(",")}
        groups = [g for g in groups if g["group_id"] in wanted]
        missing = wanted - {g["group_id"] for g in groups}
        if missing:
            sys.exit(f"[run_all_species] unknown group(s): {sorted(missing)}")
    runnable = [g for g in groups if g["run_mode"] != "blocked"]
    blocked = [g for g in groups if g["run_mode"] == "blocked"]   # none as of the single mode
    already = done_groups(args.force)
    todo = [g for g in runnable if g["group_id"] not in already]

    print(f"[run_all_species] {len(runnable)} runnable group(s), {len(already)} already done, "
          f"{len(todo)} to run, {len(blocked)} blocked")
    for g in blocked:
        print(f"[run_all_species] blocked (single genome): {g['group_id']}")
    if args.dry_run:
        for i, g in enumerate(todo, 1):
            print(f"  {i:>2}/{len(todo)} {g['group_id']} ({g['n_genomes']} genomes, "
                  f"{g['n_elements']} element(s), mode {g['run_mode']})")
        return

    LOGDIR.mkdir(parents=True, exist_ok=True)
    t_start = time.monotonic()
    for i, g in enumerate(todo, 1):
        gid = g["group_id"]
        log = LOGDIR / f"{gid}.log"
        print(f"[run_all_species] ({i}/{len(todo)}) {gid}: {g['species']}, "
              f"{g['n_genomes']} genomes, {g['n_elements']} element(s) -> {log}", flush=True)
        t0 = time.monotonic()
        with open(log, "w") as fh:
            cmd = [sys.executable, str(HERE / "run_species.py"), gid, "--cpu", str(args.cpu)]
            if args.force:
                cmd.append("--force")
            run = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT)
            score = subprocess.CompletedProcess([], 1)
            if run.returncode == 0 and int(g["n_elements"]) > 0:
                score = subprocess.run(
                    [sys.executable, str(HERE / "score_species.py"), gid],
                    stdout=fh, stderr=subprocess.STDOUT)
        wall = round(time.monotonic() - t0, 1)
        row = {"group_id": gid, "species": g["species"], "n_genomes": g["n_genomes"],
               "n_elements": g["n_elements"], "run_mode": g["run_mode"],
               "wall_seconds": wall,
               "finished": f"{datetime.now(timezone.utc):%Y-%m-%dT%H:%M:%SZ}"}
        if run.returncode != 0:
            row["status"] = "run_failed"
        elif int(g["n_elements"]) == 0:
            # The group's only ICEberg entry is excluded (see ground_truth.tsv): the run is
            # fine and its calls stay as unlabelled context, but there is nothing to score.
            row["status"] = "ok_no_elements"
        elif score.returncode != 0:
            row["status"] = "score_failed"
        else:
            row["status"] = "ok"
            s = read_tsv(OUT / gid / "scoring" / "summary.tsv")[0]
            row.update({k: s[k] for k in ("n_hit", "n_partial_only", "n_missed",
                                          "n_hit_all_regions", "n_hit_markers_regions")})
        append_progress(row)
        hit = (f"{row.get('n_hit', '-')}/{g['n_elements']} hit" if row["status"] == "ok"
               else ("no scorable element" if row["status"] == "ok_no_elements"
                     else row["status"].upper()))
        print(f"[run_all_species] ({i}/{len(todo)}) {gid}: {hit}, {wall / 60:.1f} min "
              f"(total {(time.monotonic() - t_start) / 60:.0f} min)", flush=True)
    print(f"[run_all_species] done: {len(todo)} group(s) in "
          f"{(time.monotonic() - t_start) / 60:.0f} min; progress in {PROGRESS}")


if __name__ == "__main__":
    main()
