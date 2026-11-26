#!/usr/bin/env python
"""Run the ICE-detector pipeline on a folder of genome assemblies.

Run inside the ICE-detector conda env:
    python scripts/run_all.py data/test -o results/test --cpu 8 --min-orfs 10

All contigs of every genome are analysed; the input FASTA files are only read.
Contig names must be unique across genomes. Regions that cover (almost) a whole
contig (--max-contig-frac) are whole plasmids, not integrated elements, and are
dropped (listed in <mode>/regions/excluded_plasmid_regions.tsv). input_contigs.tsv
lists every contig with its length.

Modes (--mode, default both):
  spots    candidates are PPanGGOLiN regions of genomic plasticity  -> spots/
  markers  candidates are clusters of mobility genes, delineated by DRs, tRNA +
           integrase or GC (find_marker_regions.py); finds elements present in
           all genomes, which form no spot                           -> markers/
  both     spots first, then markers adds the elements spot mode cannot see
The final result is always combined/ice_candidates.tsv (combine_modes.py).

Steps (each writes its own subfolder with versions.txt):
    1. genomes.fasta.list  (make_fasta_list.py) + input_contigs.tsv
    2. ppanggolin/          (run_ppanggolin.sh)
    3. whole-genome searches, shared by both modes:
       trna/ (predict_trnas.py), conjugation/ (detect_conjugation.sh: MacSyFinder),
       integrase/ (detect_integrase.sh: hmmsearch), orit/ (detect_orit.sh: nhmmscan)
    4. <mode>/regions/      spots: extract_regions.py (RGPs merged, edges extended over
                            mobility genes and cut back to a tRNA next to an integrase,
                            whole-plasmid regions dropped); markers: find_marker_regions.py
    5. per-region evidence, in <mode>/: conjugation/ (summarize_conjugation.py),
       integrase/ (summarize_integrase.py), orit/ (summarize_orit.py), gc/
       (gc_content.py), dr/ (direct_repeats.py), trna/ (trna_proximity.py)
    6. <mode>/final/        (build_table.py): ice_candidates.tsv, all_regions.tsv, ice_fasta/
    7. combined/            (combine_modes.py): the final candidate table
Reference data must be in db/ first (see db/README.md).
"""
import argparse
import subprocess
import sys
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent


def run(cmd, log):
    print(f"[run_all] {' '.join(map(str, cmd))}  (log: {log})", flush=True)
    with open(log, "w") as fh:
        result = subprocess.run([str(c) for c in cmd], stdout=fh, stderr=subprocess.STDOUT)
    if result.returncode != 0:
        sys.exit(f"[run_all] failed (exit {result.returncode}); see {log}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input_dir", help="folder with one FASTA per genome")
    ap.add_argument("-o", "--outdir", required=True)
    ap.add_argument("--cpu", type=int, default=4)
    ap.add_argument("--mode", choices=["spots", "markers", "both"], default="both",
                    help="spots: candidates from PPanGGOLiN spots; markers: from clusters of "
                         "mobility genes (also finds elements present in all genomes); "
                         "both (default): spots, plus what markers adds")
    ap.add_argument("--seed-gap", type=int, default=30,
                    help="markers: cluster mobility genes at most this many genes apart "
                         "(default: 30)")
    ap.add_argument("--min-markers", type=int, default=2,
                    help="markers: min distinct marker types (conj, relaxase, integrase, oriT) "
                         "per candidate (default: 2)")
    ap.add_argument("--max-extend", type=int, default=250000,
                    help="markers: max bp searched outward from each core edge "
                         "(default: 250000)")
    ap.add_argument("--min-orfs", type=int, default=10,
                    help="keep regions with at least this many genes (default: 10)")
    ap.add_argument("--merge-gap", type=int, default=3,
                    help="merge neighbouring RGPs at most this many genes apart "
                         "(default: 3; 0 = no merging)")
    ap.add_argument("--extend-gap", type=int, default=3,
                    help="extend region edges over a relaxase, conjugation or integrase gene "
                         "at most this many genes outside the edge (default: 3; 0 = off)")
    ap.add_argument("--trim-gap", type=int, default=3,
                    help="cut a region back to an inner tRNA/tmRNA that has a Tyr/Ser integrase "
                         "among this many genes on its inner side (default: 3; 0 = off)")
    ap.add_argument("--max-contig-frac", type=float, default=0.9,
                    help="drop regions covering at least this fraction of their contig "
                         "(whole plasmids; default: 0.9)")
    ap.add_argument("--linear", action="store_true", help="treat contigs as linear")
    ap.add_argument("--skip-ppanggolin", action="store_true",
                    help="reuse an existing <outdir>/ppanggolin")
    ap.add_argument("--skip-macsyfinder", action="store_true",
                    help="reuse existing <outdir>/conjugation/macsyfinder results")
    ap.add_argument("--models-dir", default=str(SCRIPTS.parent / "db" / "macsy_models"),
                    help="folder containing the CONJScan model package")
    ap.add_argument("--skip-nhmmscan", action="store_true",
                    help="reuse existing <outdir>/orit/nhmmscan results")
    ap.add_argument("--skip-hmmsearch", action="store_true",
                    help="reuse existing <outdir>/integrase/hmmsearch results")
    ap.add_argument("--integrase-hmm",
                    default=str(SCRIPTS.parent / "db" / "pfam" / "integrase.hmm"))
    ap.add_argument("--trna-dist", type=int, default=1000,
                    help="max bp between a tRNA/tmRNA and a region end (default: 1000)")
    ap.add_argument("--orit-hmm", default=str(SCRIPTS.parent / "db" / "orit" / "oriT.hmm"))
    ap.add_argument("--orit-min-cov", type=float, default=0.7,
                    help="min fraction of the oriT profile a hit must cover (default: 0.7)")
    ap.add_argument("--orit-max-evalue", type=float, default=0.01,
                    help="max E-value for oriT hits (default: 0.01)")
    ap.add_argument("--min-evidence", type=int, default=2,
                    help="min evidence count (of 7) for ice_candidates.tsv (default: 2)")
    ap.add_argument("--dr-outside", type=int, default=5000,
                    help="bp searched for direct repeats outside each region end (default: 5000)")
    ap.add_argument("--dr-inside", type=int, default=5000,
                    help="bp searched for direct repeats inside each region end (default: 5000)")
    ap.add_argument("--dr-min-len", type=int, default=15,
                    help="minimum direct repeat length (default: 15)")
    ap.add_argument("--dr-max-copies", type=int, default=2,
                    help="max genome-wide copies of a direct repeat (default: 2)")
    ap.add_argument("--gc-flank", type=int, default=35000,
                    help="bp up- and downstream used for flank GC (default: 35000)")
    ap.add_argument("--gc-z", type=float, default=2.0,
                    help="|GC z-score| counted as atypical GC (default: 2)")
    args = ap.parse_args()
    preflight(args)

    out = Path(args.outdir)
    logs = out / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    fasta_list = out / "genomes.fasta.list"
    whole_genome_steps(args, out, logs, fasta_list)
    py = sys.executable

    if args.mode in ("spots", "both"):
        base = out / "spots"
        slogs = base / "logs"
        slogs.mkdir(parents=True, exist_ok=True)
        run([py, SCRIPTS / "extract_regions.py", "--ppanggolin", out / "ppanggolin",
             "--fasta-list", fasta_list, "-o", base / "regions", "--min-orfs", args.min_orfs,
             "--merge-gap", args.merge_gap, "--trnas", out / "trna" / "trnas.tsv",
             "--macsyfinder", out / "conjugation" / "macsyfinder",
             "--integrase", out / "integrase" / "hmmsearch",
             "--extend-gap", args.extend_gap, "--max-contig-frac", args.max_contig_frac,
             "--trim-gap", args.trim_gap],
            slogs / "extract_regions.log")
        region_steps(args, out, base, slogs, fasta_list)

    if args.mode in ("markers", "both"):
        base = out / "markers"
        mlogs = base / "logs"
        mlogs.mkdir(parents=True, exist_ok=True)
        cmd = [py, SCRIPTS / "find_marker_regions.py", "--ppanggolin", out / "ppanggolin",
               "--fasta-list", fasta_list, "--macsyfinder", out / "conjugation" / "macsyfinder",
               "--integrase", out / "integrase" / "hmmsearch",
               "--nhmmscan", out / "orit" / "nhmmscan", "--orit-hmm", args.orit_hmm,
               "--orit-max-evalue", args.orit_max_evalue, "--orit-min-cov", args.orit_min_cov,
               "--trnas", out / "trna" / "trnas.tsv", "-o", base / "regions",
               "--seed-gap", args.seed_gap, "--min-markers", args.min_markers,
               "--max-extend", args.max_extend, "--trim-gap", args.trim_gap,
               "--trna-dist", args.trna_dist, "--min-orfs", args.min_orfs,
               "--max-contig-frac", args.max_contig_frac]
        if args.mode == "both":
            cmd += ["--spot-regions", out / "spots" / "regions" / "regions.tsv"]
        run(cmd, mlogs / "find_marker_regions.log")
        region_steps(args, out, base, mlogs, fasta_list)

    run([py, SCRIPTS / "combine_modes.py", "--results", out, "--modes", args.mode],
        logs / "combine_modes.log")
    print((logs / "combine_modes.log").read_text().strip())
    print(f"[run_all] done. Final result: {out / 'combined' / 'ice_candidates.tsv'}")


def preflight(args):
    """Fail early (before PPanGGOLiN) when inputs or reference data are missing."""
    problems = []
    if not Path(args.input_dir).is_dir():
        problems.append(f"input folder not found: {args.input_dir}")
    if not args.skip_macsyfinder and not (Path(args.models_dir) / "CONJScan").is_dir():
        problems.append(f"CONJScan models not found in {args.models_dir} "
                        "(msf_data install CONJScan==2.1.0 -t db/macsy_models)")
    if not Path(args.orit_hmm).is_file():
        problems.append(f"oriT HMMs not found: {args.orit_hmm} "
                        "(python scripts/download_orit_hmms.py -o db/orit)")
    if not args.skip_hmmsearch and not Path(args.integrase_hmm).is_file():
        problems.append(f"integrase HMMs not found: {args.integrase_hmm} "
                        "(python scripts/download_pfam_hmms.py -o db/pfam)")
    if problems:
        sys.exit("[run_all] cannot start:\n  " + "\n  ".join(problems))


def whole_genome_steps(args, out, logs, fasta_list):
    """Steps 1-3: fasta list, PPanGGOLiN, and the genome-wide searches both modes use."""
    py = sys.executable
    cmd = [py, SCRIPTS / "make_fasta_list.py", args.input_dir, "-o", fasta_list,
           "--report", out / "input_contigs.tsv"]
    if args.linear:
        cmd.append("--linear")
    run(cmd, logs / "make_fasta_list.log")

    if not args.skip_ppanggolin:
        run(["bash", SCRIPTS / "run_ppanggolin.sh", fasta_list, out / "ppanggolin", args.cpu],
            logs / "ppanggolin.log")

    run([py, SCRIPTS / "predict_trnas.py", "--fasta-list", fasta_list, "-o", out / "trna"],
        logs / "predict_trnas.log")

    conj = out / "conjugation"
    if not args.skip_macsyfinder:
        run(["bash", SCRIPTS / "detect_conjugation.sh", out / "ppanggolin", conj, args.cpu,
             args.models_dir, "linear" if args.linear else "circular"],
            logs / "detect_conjugation.log")
    if not args.skip_hmmsearch:
        run(["bash", SCRIPTS / "detect_integrase.sh", conj / "proteins", out / "integrase",
             args.cpu, args.integrase_hmm], logs / "detect_integrase.log")
    if not args.skip_nhmmscan:
        run(["bash", SCRIPTS / "detect_orit.sh", fasta_list, out / "orit", args.cpu,
             args.orit_hmm], logs / "detect_orit.log")


def region_steps(args, out, base, logs, fasta_list):
    """Steps 5-6 on base/regions/: per-region evidence and the final table, in base/.

    Whole-genome results are read from out/; base is out/spots or out/markers.
    """
    py = sys.executable
    regions, genes = base / "regions" / "regions.tsv", base / "regions" / "region_genes.tsv"
    run([py, SCRIPTS / "summarize_conjugation.py", "--regions", regions, "--region-genes", genes,
         "--tables", out / "ppanggolin" / "table",
         "--macsyfinder", out / "conjugation" / "macsyfinder", "-o", base / "conjugation"],
        logs / "summarize_conjugation.log")
    run([py, SCRIPTS / "summarize_integrase.py", "--regions", regions, "--region-genes", genes,
         "--hmmsearch", out / "integrase" / "hmmsearch", "-o", base / "integrase"],
        logs / "summarize_integrase.log")
    run([py, SCRIPTS / "summarize_orit.py", "--regions", regions,
         "--nhmmscan", out / "orit" / "nhmmscan", "--hmm", args.orit_hmm, "-o", base / "orit",
         "--min-cov", args.orit_min_cov, "--max-evalue", args.orit_max_evalue],
        logs / "summarize_orit.log")
    run([py, SCRIPTS / "gc_content.py", "--regions", regions, "--fasta-list", fasta_list,
         "-o", base / "gc", "--flank", args.gc_flank], logs / "gc_content.log")
    run([py, SCRIPTS / "direct_repeats.py", "--regions", regions, "--fasta-list", fasta_list,
         "-o", base / "dr", "--outside", args.dr_outside, "--inside", args.dr_inside,
         "--min-len", args.dr_min_len, "--max-copies", args.dr_max_copies],
        logs / "direct_repeats.log")
    run([py, SCRIPTS / "trna_proximity.py", "--regions", regions,
         "--trnas", out / "trna" / "trnas.tsv", "--dr", base / "dr" / "dr.tsv",
         "-o", base / "trna", "--dist", args.trna_dist], logs / "trna_proximity.log")
    run([py, SCRIPTS / "build_table.py", "--results", base,
         "--ppanggolin", out / "ppanggolin", "--gc-z", args.gc_z,
         "--min-evidence", args.min_evidence], logs / "build_table.log")
    print((logs / "build_table.log").read_text().strip())


if __name__ == "__main__":
    main()
