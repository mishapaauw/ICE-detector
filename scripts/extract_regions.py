#!/usr/bin/env python
"""Extract PPanGGOLiN regions of genomic plasticity (RGPs) as FASTA + table.

Neighbouring RGPs on the same contig that are at most --merge-gap genes apart are
merged into one region first: one element is often split into several RGPs by a
gene that is persistent in the pangenome (e.g. a cargo gene shared with the core).
The --min-orfs filter is applied to the merged region, so the pieces are not lost.
RGPs are never merged across a tRNA/tmRNA gene (with --trnas): a tRNA between two
RGPs usually marks the integration site of a separate element. RGPs that wrap the
origin of a circular contig are never merged.

Edge extension (--extend-gap, with --macsyfinder and/or --integrase): when one of
the --extend-gap genes just outside a region edge carries a relaxase, a
conjugation-system gene (MacSyFinder/CONJScan) or a tyrosine/serine integrase,
the edge is moved outward to include it (and the genes in between); this repeats
from the new edge. Such genes are often labelled persistent when the element is
common in the genome set, and PPanGGOLiN then leaves them outside the RGP.
Extension stops at a tRNA/tmRNA, at genes of another RGP and at contig ends,
and is not done for regions that wrap the origin. The --min-orfs filter is
applied after merging and extension. All later steps (FASTA, oriT, GC, DR,
tRNA, final table) use the extended coordinates.

Trimming to a tRNA (--trim-gap, with --trnas and --integrase): when a tRNA/tmRNA
lies inside a region, a tyrosine/serine integrase is among the --trim-gap genes
just inside it, and the part between the tRNA and the region end holds no
mobility gene (relaxase, conjugation gene, integrase), the region is cut back
so that it starts (or ends) at the gene after the tRNA. The tRNA plus integrase
mark the integration site (attL/attR); PPanGGOLiN sometimes lets an RGP run past
it when flanking host genes are variable in the genome set. Done after edge
extension, not for regions that wrap the origin.

Whole plasmids: all contigs are analysed, but a region that PPanGGOLiN marks as
the whole contig, or that covers >= --max-contig-frac of its contig, is a
plasmid (or other free replicon), not an integrated element. Such regions are
dropped before the --min-orfs filter and listed in excluded_plasmid_regions.tsv.

Inputs (from a PPanGGOLiN output folder):
  regions_of_genomic_plasticity.tsv, spots.tsv, table/<genome>.tsv
Outputs (in --outdir):
  regions.tsv        one row per region with >= --min-orfs genes; region_id = ID of
                     its largest RGP, rgp_ids = all RGPs merged into it (genomic order)
  region_genes.tsv   genes inside those regions, including genes in merge gaps
  excluded_plasmid_regions.tsv  regions dropped as whole plasmids (any size)
  fasta/<region_id>.fasta  genomic sequence of each region, cut from the input genomes
  versions.txt
"""
import argparse
import sys
from pathlib import Path

import Bio
from Bio import SeqIO

from common import parse_coordinates, read_fasta_list, read_tsv, write_tsv, write_versions

REGION_COLS = ["region_id", "spot_id", "genome", "contig", "contig_length", "start", "end",
               "length", "n_orfs", "coordinates", "contig_border", "whole_contig",
               "rgp_ids", "n_merged", "rgp_start", "rgp_end", "extended_left",
               "extended_right", "extended_by", "trimmed_left", "trimmed_right"]
EXCLUDED_COLS = ["region_id", "genome", "contig", "contig_length", "start", "end", "length",
                 "n_orfs", "contig_fraction", "whole_contig", "rgp_ids"]
GENE_COLS = ["region_id", "gene", "contig", "start", "stop", "strand", "family", "partition"]


def cut_sequence(seq, segments):
    """Concatenate 1-based inclusive segments of seq, in the given order."""
    return "".join(str(seq[s - 1:e]) for s, e in segments)


def gene_positions(genes):
    """gene -> (contig, index in genomic order on that contig)."""
    pos, by_contig = {}, {}
    for g in genes:
        by_contig.setdefault(g["contig"], []).append(g)
    for contig, gs in by_contig.items():
        for i, g in enumerate(sorted(gs, key=lambda g: int(g["start"]))):
            pos[g["gene"]] = (contig, i)
    return pos


def trna_between(trnas, contig, left_end, right_start):
    """True if a tRNA on contig overlaps the gap left_end < x < right_start."""
    return any(s < right_start and e > left_end for s, e in trnas.get(contig, ()))


def merge_rgps(rgps, pos, gap, trnas=None):
    """Group RGPs of one genome that are <= gap genes apart on the same contig,
    with no tRNA/tmRNA in between.

    rgps: RGP rows (first_gene, last_gene, start, stop, coordinates, ...);
    pos: gene_positions(); trnas: {contig: [(start, end), ...]} or None.
    Returns lists of RGPs, each in genomic order, ordered by the input position
    of their first member (so gap=0 keeps the input order).
    """
    order = {r["region"]: i for i, r in enumerate(rgps)}
    linear = [r for r in rgps if "," not in r["coordinates"]]  # wrapping RGPs stay alone
    groups = [[r] for r in rgps if "," in r["coordinates"]]
    if gap > 0:
        linear.sort(key=lambda r: pos[r["first_gene"]])
        for r in linear:
            prev = groups[-1][-1] if groups and "," not in groups[-1][-1]["coordinates"] else None
            if prev is not None:
                (c1, i1), (c2, i2) = pos[prev["last_gene"]], pos[r["first_gene"]]
                if (c1 == c2 and 0 <= i2 - i1 - 1 <= gap and
                        not (trnas and trna_between(trnas, c1, int(prev["stop"]),
                                                    int(r["start"])))):
                    groups[-1].append(r)
                    continue
            groups.append([r])
    else:
        groups += [[r] for r in linear]
    return sorted(groups, key=lambda g: order[g[0]["region"]])


def mobility_genes(msf_dir=None, integrase_dir=None):
    """genome -> {gene -> labels}: relaxase family (MOBQ...), T4SS, dCONJ, Tyr, Ser."""
    from summarize_conjugation import load_hits, relaxase_family
    from summarize_integrase import INTEGRASE_ROLES, ROLES, read_domtbl
    mob = {}
    if msf_dir:
        for h in load_hits(Path(msf_dir), {}, {}):
            label = relaxase_family(h["gene_name"]) or (
                "dCONJ" if h["model"].startswith("dCONJ") else "T4SS")
            mob.setdefault(h["genome"], {}).setdefault(h["hit_id"], set()).add(label)
    for tbl in sorted(Path(integrase_dir).glob("*.domtbl")) if integrase_dir else []:
        for h in read_domtbl(tbl):
            if ROLES.get(h["accession"]) in INTEGRASE_ROLES:
                mob.setdefault(tbl.stem, {}).setdefault(h["gene"], set()).add(
                    ROLES[h["accession"]])
    return mob


INTEGRASE_LABELS = {"Tyr", "Ser"}


def trim_to_trna(cgenes, lo, hi, mobility, gap, trnas=()):
    """Cut region edges (gene indices lo..hi in cgenes) back to an inner tRNA.

    A tRNA (start, end) inside the region qualifies when a Tyr/Ser integrase is
    among the `gap` genes on its inner side and the genes on its outer side
    (towards the region end) carry no mobility gene. The outermost qualifying
    tRNA is used at each end. Returns (lo, hi, n_trimmed_left, n_trimmed_right).
    """
    if gap <= 0 or not trnas:
        return lo, hi, 0, 0

    def is_integrase(j):
        return bool(mobility.get(cgenes[j]["gene"], set()) & INTEGRASE_LABELS)

    def clean(a, b):  # no mobility gene in cgenes[a..b]
        return not any(cgenes[j]["gene"] in mobility for j in range(a, b + 1))

    new_lo = lo
    for ts, te in sorted(trnas):
        if not int(cgenes[lo]["start"]) < ts <= te < int(cgenes[hi]["stop"]):
            continue
        k = next((j for j in range(lo, hi + 1) if int(cgenes[j]["start"]) >= ts), None)
        if k is None or k == lo:
            continue
        if clean(lo, k - 1) and any(is_integrase(j) for j in range(k, min(k + gap, hi + 1))):
            new_lo = k
            break
    new_hi = hi
    for ts, te in sorted(trnas, key=lambda t: -t[1]):
        if not int(cgenes[new_lo]["start"]) < ts <= te < int(cgenes[hi]["stop"]):
            continue
        k = next((j for j in range(hi, new_lo - 1, -1) if int(cgenes[j]["stop"]) <= te), None)
        if k is None or k == hi:
            continue
        if clean(k + 1, hi) and any(is_integrase(j)
                                    for j in range(max(k - gap + 1, new_lo), k + 1)):
            new_hi = k
            break
    return new_lo, new_hi, new_lo - lo, hi - new_hi


def is_whole_plasmid(length, contig_length, whole_contig, max_frac):
    """True if a region is (nearly) its whole contig: a plasmid, not an integrated element."""
    return whole_contig or length / contig_length >= max_frac


def extend_edges(cgenes, lo, hi, mobility, gap, blocked, trnas=()):
    """Move region edges (gene indices lo..hi in cgenes) outward over mobility genes.

    cgenes: genes of one contig in genomic order (dicts: gene, start, stop);
    mobility: gene -> labels; gap: how many genes beyond the edge are inspected;
    blocked: gene IDs that may not be taken (other RGPs/regions);
    trnas: [(start, end)] on this contig; extension never crosses a tRNA.
    Returns (lo, hi, n_added_left, n_added_right, sorted labels of the triggering genes).
    """
    labels = set()

    def crosses_trna(a, b):  # a tRNA between gene a and gene b (a before b)
        return trna_between({"c": trnas}, "c", int(cgenes[a]["stop"]), int(cgenes[b]["start"]))

    def walk(edge, step):
        while True:
            hit = None
            for k in range(1, gap + 1):
                j = edge + step * k
                if not 0 <= j < len(cgenes) or cgenes[j]["gene"] in blocked:
                    break
                if crosses_trna(min(j, j - step), max(j, j - step)):
                    break
                if cgenes[j]["gene"] in mobility:
                    hit = j
                    break
            if hit is None:
                return edge
            labels.update(mobility[cgenes[hit]["gene"]])
            edge = hit

    new_lo = walk(lo, -1) if gap > 0 else lo
    new_hi = walk(hi, +1) if gap > 0 else hi
    return new_lo, new_hi, lo - new_lo, new_hi - hi, sorted(labels)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ppanggolin", required=True, help="PPanGGOLiN output folder")
    ap.add_argument("--fasta-list", required=True, help="fasta list given to PPanGGOLiN")
    ap.add_argument("-o", "--outdir", required=True)
    ap.add_argument("--min-orfs", type=int, default=10,
                    help="keep regions with at least this many genes (default: 10)")
    ap.add_argument("--trnas", help="trnas.tsv (predict_trnas.py): do not merge across a tRNA")
    ap.add_argument("--macsyfinder", help="MacSyFinder output folder (<genome>/<contig>/ "
                    "subfolders): relaxase / conjugation genes for edge extension")
    ap.add_argument("--integrase", help="folder with <genome>.domtbl (detect_integrase.sh): "
                    "integrases for edge extension")
    ap.add_argument("--extend-gap", type=int, default=3,
                    help="extend region edges over a mobility gene at most this many genes "
                         "outside the edge (default: 3; 0 = no extension)")
    ap.add_argument("--merge-gap", type=int, default=3,
                    help="merge neighbouring RGPs at most this many genes apart "
                         "(default: 3; 0 = no merging)")
    ap.add_argument("--trim-gap", type=int, default=3,
                    help="cut a region back to an inner tRNA/tmRNA that has a Tyr/Ser integrase "
                         "among this many genes on its inner side (default: 3; 0 = off)")
    ap.add_argument("--max-contig-frac", type=float, default=0.9,
                    help="drop regions covering at least this fraction of their contig: "
                         "whole plasmids, not integrated elements (default: 0.9)")
    args = ap.parse_args()

    ppg = Path(args.ppanggolin)
    out = Path(args.outdir)
    (out / "fasta").mkdir(parents=True, exist_ok=True)

    spot_of = {r["rgp_id"]: r["spot_id"] for r in read_tsv(ppg / "spots.tsv")}
    all_rgps = read_tsv(ppg / "regions_of_genomic_plasticity.tsv")
    genome_paths, _ = read_fasta_list(args.fasta_list)
    trnas = {}
    for t in (read_tsv(args.trnas) if args.trnas else []):
        trnas.setdefault(t["genome"], {}).setdefault(t["contig"], []).append(
            (int(t["start"]), int(t["end"])))
    by_genome = {}
    for r in all_rgps:
        by_genome.setdefault(r["genome"], []).append(r)

    all_mobility = mobility_genes(args.macsyfinder, args.integrase)
    rows, gene_rows, excluded, n_merged_regions, n_extended, n_trimmed = [], [], [], 0, 0, 0
    for genome, rgps in sorted(by_genome.items()):
        genes = read_tsv(ppg / "table" / f"{genome}.tsv")
        pos = gene_positions(genes)
        by_contig = {}
        for g in sorted(genes, key=lambda g: int(g["start"])):
            by_contig.setdefault(g["contig"], []).append(g)
        mobility = all_mobility.get(genome, {})
        blocked = {g["gene"] for g in genes if g["RGP"]}
        genome_trnas = trnas.get(genome, {})
        contigs = {rec.id: rec.seq for rec in SeqIO.parse(genome_paths[genome], "fasta")}
        for group in merge_rgps(rgps, pos, args.merge_gap, genome_trnas):
            first, last = group[0], group[-1]
            # merged regions keep the ID of their largest RGP (stable between settings)
            rid = max(group, key=lambda r: int(r["genes"]))["region"]
            contig = first["contig"]
            cgenes = by_contig[contig]
            ext, trim = (0, 0, []), (0, 0)
            if "," in first["coordinates"]:  # wraps the origin: kept as PPanGGOLiN made it
                region_genes = [g for g in genes if g["RGP"] == rid]
                n_orfs, coords = int(first["genes"]), first["coordinates"]
                start, end, length = first["start"], first["stop"], int(first["length"])
                span = length
            else:
                lo, hi = pos[first["first_gene"]][1], pos[last["last_gene"]][1]
                ctrnas = genome_trnas.get(contig, ())
                lo2, hi2, *ext = extend_edges(cgenes, lo, hi, mobility, args.extend_gap,
                                              blocked, ctrnas)
                # span before trimming, for the whole-plasmid test
                span = (max(int(last["stop"]), int(cgenes[hi2]["stop"])) -
                        min(int(first["start"]), int(cgenes[lo2]["start"])) + 1)
                lo3, hi3, *trim = trim_to_trna(cgenes, lo2, hi2, mobility, args.trim_gap, ctrnas)
                region_genes = cgenes[lo3:hi3 + 1]
                blocked.update(g["gene"] for g in cgenes[lo2:hi2 + 1])
                if len(group) == 1 and (lo3, hi3) == (lo, hi):
                    # unchanged RGP: keep PPanGGOLiN's coordinates and gene count
                    n_orfs, coords = int(first["genes"]), first["coordinates"]
                    start, end, length = first["start"], first["stop"], int(first["length"])
                else:
                    n_orfs = len(region_genes)
                    start = (int(cgenes[lo3]["start"]) if trim[0] else
                             min(int(first["start"]), int(cgenes[lo3]["start"])))
                    end = (int(cgenes[hi3]["stop"]) if trim[1] else
                           max(int(last["stop"]), max(int(g["stop"]) for g in region_genes)))
                    coords, length = f"{start}..{end}", end - start + 1
            n_trimmed += bool(trim[0] or trim[1])
            contig_len = len(contigs[contig])
            whole = any(r["wholeContig"] == "True" for r in group)
            if is_whole_plasmid(span, contig_len, whole, args.max_contig_frac):
                excluded.append({
                    "region_id": rid, "genome": genome, "contig": contig,
                    "contig_length": contig_len, "start": start, "end": end,
                    "length": span, "n_orfs": n_orfs,
                    "contig_fraction": round(span / contig_len, 4), "whole_contig": whole,
                    "rgp_ids": ";".join(r["region"] for r in group)})
                continue
            if n_orfs < args.min_orfs:
                continue
            n_merged_regions += len(group) > 1
            n_extended += bool(ext[0] or ext[1])
            seq = cut_sequence(contigs[contig], parse_coordinates(coords))
            if len(seq) != length:
                sys.exit(f"{rid}: extracted {len(seq)} bp but expected {length}")
            spots = list(dict.fromkeys(spot_of[r["region"]] for r in group
                                       if r["region"] in spot_of)) or ["no_spot"]
            spot = ";".join(spots)
            with open(out / "fasta" / f"{rid}.fasta", "w") as fh:
                fh.write(f">{rid} genome={genome} contig={contig} "
                         f"coords={coords} spot={spot}\n")
                for i in range(0, len(seq), 60):
                    fh.write(seq[i:i + 60] + "\n")
            rows.append({
                "region_id": rid, "spot_id": spot, "genome": genome,
                "contig": contig, "contig_length": contig_len, "start": start, "end": end,
                "length": length, "n_orfs": n_orfs, "coordinates": coords,
                "contig_border": any(r["contigBorder"] == "True" for r in group),
                "whole_contig": whole,
                "rgp_ids": ";".join(r["region"] for r in group), "n_merged": len(group),
                "rgp_start": first["start"], "rgp_end": last["stop"],
                "extended_left": ext[0], "extended_right": ext[1],
                "extended_by": ",".join(ext[2]),
                "trimmed_left": trim[0], "trimmed_right": trim[1],
            })
            gene_rows += [{"region_id": rid, **{k: g[k] for k in GENE_COLS[1:]}}
                          for g in region_genes]
    if not rows:
        sys.exit(f"No regions with >= {args.min_orfs} genes.")

    write_tsv(out / "regions.tsv", rows, REGION_COLS)
    write_tsv(out / "region_genes.tsv", gene_rows, GENE_COLS)
    write_tsv(out / "excluded_plasmid_regions.tsv", excluded, EXCLUDED_COLS)
    write_versions(out / "versions.txt", biopython=Bio.__version__,
                   min_orfs=args.min_orfs, max_contig_frac=args.max_contig_frac,
                   merge_gap=args.merge_gap,
                   merge_blocked_by_trna=bool(args.trnas), extend_gap=args.extend_gap,
                   trim_gap=args.trim_gap,
                   extension_evidence=", ".join(
                       x for x, v in (("macsyfinder", args.macsyfinder),
                                      ("integrase", args.integrase)) if v) or "none",
                   ppanggolin_dir=ppg.resolve())

    print(f"{len(all_rgps)} RGPs total; {len(rows)} regions with >= {args.min_orfs} ORFs, "
          f"{n_merged_regions} of them merged from neighbouring RGPs "
          f"(--merge-gap {args.merge_gap}), {n_extended} extended over mobility genes "
          f"(--extend-gap {args.extend_gap}), {n_trimmed} trimmed to a tRNA "
          f"(--trim-gap {args.trim_gap}); {len(excluded)} dropped as whole plasmids "
          f"(--max-contig-frac {args.max_contig_frac}) -> {out}/regions.tsv, {out}/fasta/")


if __name__ == "__main__":
    main()
