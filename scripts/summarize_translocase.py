#!/usr/bin/env python
"""Map FtsK/SpoIIIE-family DNA translocases (TraB/TraE) onto regions.

Some integrative elements do not conjugate with a T4SS + MOB relaxase at all: they move
double-stranded DNA with a single FtsK/SpoIIIE-family ATPase.

  TraB  actinomycete ICEs (AICEs, e.g. SLP1, pSE211): translocase + a Tyr/Ser integrase
  TraE  Mycoplasma / Mollicute ICEs (e.g. ICEHo35, ICEA): translocase, and often no
        recognisable integrase at all (their recombinase is a DDE-family protein, which
        this pipeline does not count because IS elements carry DDE transposases
        everywhere). The integrase requirement is therefore waived for Mollicute-like
        hosts only, recognised by genome size and GC (--mollicute-max-mb,
        --mollicute-max-gc); elsewhere an integrase in the same region is required.

These TraE proteins score just BELOW Pfam's gathering threshold (20-22 bits against
PF01580, GA = 24), so this step uses its own search (detect_translocase.sh, -E 1e-3) and
its own score floor (--min-score, 20 bits). A hit that is
sub-GA, or whose protein is shorter than --min-intact-len, is reported as **degenerate**
(`translocase_degenerate`, mobility token `dTraB` / `dTraE`): the domain is there but the
protein is too short or too diverged to be an intact motor, which is common in decayed
elements. In the benchmark all four M. hominis translocases are degenerate by this test
(65-241 aa, 20.5-22.2 bits), one inside each validated ICE.

Chromosomal FtsK carries the same Pfam domain (PF01580) and is essential, so it is present
in every genome. A protein counts as a candidate translocase only when it

  1. hits PF01580 (FtsK_SpoIIIE),
  2. hits neither PF09397 (FtsK_gamma) nor PF17854 (FtsK_alpha), the domains that flank the
     chromosomal protein's translocase domain,
  3. is at most --max-len aa long (chromosomal FtsK is much longer), and
  4. lies inside a region.

Inputs:
  --regions       regions/regions.tsv
  --region-genes  regions/region_genes.tsv
  --hmmsearch     folder with one <genome>.domtbl per genome (detect_integrase.sh)
  --integrase     <mode>/integrase/integrase.tsv (for the TraB integrase requirement)
  --macsyfinder   conjugation/macsyfinder (to drop proteins already in a conjugation system)
  --gc            <mode>/gc/gc.tsv (genome GC, for the Mollicute test)
  --input-contigs <outdir>/input_contigs.tsv (genome size, for the Mollicute test)
Outputs (in --outdir):
  translocase_hits.tsv  one row per candidate translocase protein
  translocase.tsv       one row per region: translocase, translocase_rule (traB/traE),
                        n_translocase, translocase_genes
"""
import argparse
from collections import defaultdict
from pathlib import Path

from common import append_upstream_versions, read_tsv, write_tsv, write_versions
from summarize_integrase import read_domtbl

# Pfam accession -> role. Downloaded by download_pfam_hmms.py into the same HMM database
# as the integrase profiles, so no extra hmmsearch is needed.
TRANSLOCASE_ROLES = {"PF01580": "FtsK_SpoIIIE", "PF09397": "FtsK_gamma",
                     "PF17854": "FtsK_alpha"}
TRANSLOCASE = "PF01580"
CHROMOSOMAL = {"PF09397", "PF17854"}
COLS = ["region_id", "translocase", "translocase_rule", "translocase_degenerate",
        "n_translocase", "translocase_genes", "translocase_max_len", "translocase_max_score"]
HIT_COLS = ["genome", "gene", "profile", "accession", "seq_len", "evalue", "score",
            "region_id", "is_translocase", "excluded_by"]


def ga_cutoff(hmm_path, accession):
    """Pfam gathering threshold (sequence score) of one profile in an HMM file."""
    acc, ga = None, {}
    for line in Path(hmm_path).read_text().splitlines():
        if line.startswith("ACC "):
            acc = line.split()[1].split(".")[0]
        elif line.startswith("GA ") and acc:
            ga[acc] = float(line.split()[1].rstrip(";"))
    if accession not in ga:
        raise SystemExit(f"no GA cutoff for {accession} in {hmm_path}")
    return ga[accession]


def conjugation_system_genes(msf_dir):
    """{(genome, gene)} that CONJScan placed in a conjugation system (T4SS, dCONJ or MOB).

    VirB4, VirD4 and VirB11 are themselves FtsK/HerA-superfamily ATPases, so PF01580
    cross-reacts with them at 18-22 bits. An AICE moves DNA with a TraB *instead of* a T4SS,
    so a protein CONJScan has already given a conjugation role is not a TraB, and counting
    it as one reports the same gene twice. In data/test 7 of 22 candidates are such proteins
    (3 VirB4 at 954 aa, 4 VirB11 at 346 aa); genuine AICE translocases are unaffected,
    scoring 84-170 bits in S. coelicolor with no CONJScan role at all. A score floor cannot
    make this distinction: SLP1's own region holds a translocase at 21.5 bits.
    """
    if not msf_dir or not Path(msf_dir).is_dir():
        return frozenset()
    from summarize_conjugation import load_hits
    return frozenset((h["genome"], h["hit_id"]) for h in load_hits(msf_dir, {}, {}))


def candidate_translocases(hits, max_len, ga, min_score, system_genes=frozenset()):
    """Proteins with the translocase domain but not the chromosomal FtsK architecture.

    Returns {(genome, gene): verdict}, where "" means kept, plus per-protein length and
    best PF01580 score. A protein is excluded when it carries the chromosomal FtsK alpha
    or gamma domain (above their own GA), is longer than max_len, or scores below the
    floor for its genome. Hits of the alpha/gamma profiles are themselves only trusted at
    >= their GA.

    min_score (20) sits below Pfam's GA of 24, which is what lets the Mollicute TraE
    proteins through (20.5-22.2 bits). It is deliberately NOT lowered to ~17 bits
    (E ~ 1e-3), even though that would admit the 726 aa TraB of AICE pSE211 at 17.4: in
    that band PF01580 starts matching other P-loop ATPases of the FtsK/HerA superfamily,
    and neither the alpha/gamma domain test nor the length cap removes any of them. Across
    the benchmark a 17-bit floor admits 51 extra in-region proteins in 11 species, most of
    them in hosts that have no TraB or TraE at all. Telling those apart needs host
    taxonomy, which this pipeline does not have (it is given assemblies only).
    """
    by_protein, length, score = defaultdict(set), {}, {}
    for h in hits:
        key = (h["genome"], h["gene"])
        length[key] = h.get("seq_len", 0)
        if h["accession"] == TRANSLOCASE:
            score[key] = max(score.get(key, 0.0), h["score"])
            by_protein[key].add(TRANSLOCASE)
        elif h["score"] >= ga.get(h["accession"], 0.0):
            by_protein[key].add(h["accession"])
    out = {}
    for key, accs in by_protein.items():
        if TRANSLOCASE not in accs:
            continue
        if accs & CHROMOSOMAL:
            out[key] = "chromosomal_ftsk_domains"
        elif key in system_genes:
            out[key] = "conjugation_system_component"
        elif length[key] > max_len:
            out[key] = f"longer_than_{max_len}aa"
        elif score[key] < min_score:
            out[key] = f"score_below_{min_score}"
        else:
            out[key] = ""          # kept
    return out, length, score


def mollicute_genomes(contigs, gc_by_genome, max_mb, max_gc):
    """Genomes that look like Mollicutes: small and AT-rich (integrase not required)."""
    size = defaultdict(int)
    for c in contigs:
        size[c["genome"]] += int(c["length"])
    return {g for g, bp in size.items()
            if bp <= max_mb * 1e6 and 0 < float(gc_by_genome.get(g, 1)) <= max_gc}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--regions", required=True)
    ap.add_argument("--region-genes", required=True)
    ap.add_argument("--hmmsearch", required=True)
    ap.add_argument("--integrase", required=True)
    ap.add_argument("--macsyfinder", help="conjugation/macsyfinder; proteins CONJScan placed "
                                         "in a conjugation system are not TraB translocases")
    ap.add_argument("--trna", help="trna.tsv (trna_proximity.py); its trna_dr_overlap column "
                                   "lets an att pair on a tRNA stand in for an integrase")
    ap.add_argument("--hmm", required=True, help="db/pfam/translocase.hmm (for the GA cutoff)")
    ap.add_argument("--gc", required=True)
    ap.add_argument("--input-contigs", required=True)
    ap.add_argument("-o", "--outdir", required=True)
    ap.add_argument("--max-len", type=int, default=900,
                    help="maximum protein length of a mobility translocase in aa "
                         "(default: 700; chromosomal FtsK is longer)")
    ap.add_argument("--mollicute-max-mb", type=float, default=2.0,
                    help="genomes at most this large (Mb) may use the TraE rule "
                         "(default: 2.0)")
    ap.add_argument("--mollicute-max-gc", type=float, default=0.35,
                    help="and with at most this GC fraction (default: 0.35)")
    ap.add_argument("--min-score", type=float, default=20.0,
                    help="minimum PF01580 score in an ordinary host (default: 20; Pfam's "
                         "gathering threshold is 24)")
    ap.add_argument("--min-intact-len", type=int, default=300,
                    help="a translocase shorter than this is reported as degenerate "
                         "(default: 300 aa; an intact TraB/TraE is 500-800 aa)")
    args = ap.parse_args()

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    regions = read_tsv(args.regions)
    gene_region = {g["gene"]: g["region_id"] for g in read_tsv(args.region_genes)}
    integrase = {r["region_id"]: r["integrase"] == "True" for r in read_tsv(args.integrase)}
    att_on_trna = {}
    if args.trna and Path(args.trna).is_file():
        att_on_trna = {r["region_id"]: r.get("trna_dr_overlap") == "True"
                       for r in read_tsv(args.trna)}

    system_genes = conjugation_system_genes(args.macsyfinder)

    ga = {acc: ga_cutoff(args.hmm, acc) for acc in TRANSLOCASE_ROLES}
    hits = []
    for tbl in sorted(Path(args.hmmsearch).glob("*.domtbl")):
        for h in read_domtbl(tbl):
            if h["accession"] in TRANSLOCASE_ROLES:
                hits.append({"genome": tbl.stem, **h})
    gc_rows = read_tsv(args.gc)
    region_genome = {r["region_id"]: r["genome"] for r in regions}
    gc_by_genome = {}
    for r in gc_rows:
        g = region_genome.get(r["region_id"])
        if g and r["genome_gc"]:
            gc_by_genome[g] = r["genome_gc"]
    mollicute = mollicute_genomes(read_tsv(args.input_contigs), gc_by_genome,
                                  args.mollicute_max_mb, args.mollicute_max_gc)
    verdict, length, score = candidate_translocases(hits, args.max_len, ga, args.min_score,
                                                    system_genes)

    per_region = defaultdict(list)
    hit_rows = []
    for h in hits:
        key = (h["genome"], h["gene"])
        kept = key in verdict and not verdict[key]
        rid = gene_region.get(h["gene"], "")
        hit_rows.append({"genome": h["genome"], "gene": h["gene"], "profile": h["profile"],
                         "accession": h["accession"], "seq_len": length.get(key, ""),
                         "evalue": h["evalue"], "score": h["score"], "region_id": rid,
                         "is_translocase": kept,
                         "excluded_by": verdict.get(key, "no_translocase_domain")})
        if kept and rid and h["accession"] == TRANSLOCASE:
            per_region[rid].append(h)

    ga_translocase = ga[TRANSLOCASE]
    rows = []
    for r in regions:
        rid = r["region_id"]
        genome = region_genome.get(rid, "")
        genes = sorted({h["gene"] for h in per_region.get(rid, [])})
        rule, degenerate = "", False
        if genes:
            best_score = max(score[(genome, g)] for g in genes)
            best_len = max(length[(genome, g)] for g in genes)
            # Evidence that the region is an integrated element: a recombinase, or an att
            # pair sitting on a tRNA. The att pair is accepted because it is the product of
            # site-specific integration itself, not a proxy for it, and because a real
            # recombinase can fall just outside the integrase search. SLP1 is the case in
            # point: its 455 aa Tyr recombinase hits PF00589 at E = 1.9e-09 and clears the
            # sequence gathering threshold (27.7 vs 27.1), but its best domain scores 24.8,
            # and hmmsearch --cut_ga requires both, so integrase.tsv reports nothing for the
            # region. The 94 bp repeat on tRNA-Tyr(gta) is the evidence that survives.
            integrated = integrase.get(rid) or att_on_trna.get(rid)
            if integrated and best_score >= ga_translocase:
                rule = "traB"               # translocase at GA + evidence of integration
            elif genome in mollicute:
                rule = "traE"               # Mollicute host: neither is required
            elif integrated:
                rule = "traB"               # sub-GA elsewhere: kept, but degenerate
            # degenerate: the domain is there, the protein is too short or too diverged
            degenerate = bool(rule) and (best_score < ga_translocase
                                         or best_len < args.min_intact_len)
        rows.append({
            "region_id": rid, "translocase": bool(rule), "translocase_rule": rule,
            "translocase_degenerate": degenerate,
            "n_translocase": len(genes) if rule else 0,
            "translocase_genes": ";".join(genes) if rule else "",
            "translocase_max_len": max((length[(genome, g)] for g in genes),
                                       default="") if rule else "",
            "translocase_max_score": round(max((score[(genome, g)] for g in genes),
                                               default=0.0), 1) if rule else "",
        })

    write_tsv(out / "translocase_hits.tsv", hit_rows, HIT_COLS)
    write_tsv(out / "translocase.tsv", rows, COLS)
    write_versions(out / "versions.txt", max_len=args.max_len,
                   pfam_ga_PF01580=ga[TRANSLOCASE], min_score=args.min_score,

                   min_intact_len=args.min_intact_len,
                   mollicute_max_mb=args.mollicute_max_mb,
                   mollicute_max_gc=args.mollicute_max_gc,
                   mollicute_genomes=";".join(sorted(mollicute)) or "none",
                   seed="not applicable (deterministic)")
    append_upstream_versions(out / "versions.txt", Path(args.hmmsearch).parent)
    kept = sum(1 for r in rows if r["translocase"])
    print(f"{len(hits)} FtsK-family domain hits; "
          f"{sum(1 for v in verdict.values() if not v)} proteins pass the TraB/TraE filter; "
          f"{kept} of {len(rows)} regions carry one "
          f"({sum(1 for r in rows if r['translocase_rule'] == 'traB')} traB, "
          f"{sum(1 for r in rows if r['translocase_rule'] == 'traE')} traE; "
          f"{sum(1 for r in rows if r['translocase_degenerate'])} degenerate) -> {out}")


if __name__ == "__main__":
    main()
