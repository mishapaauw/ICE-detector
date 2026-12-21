# Benchmark against experimentally validated ICEs (ICEberg 3.0)

How well does ICE-detector recover ICEs/IMEs that experiments have confirmed, and how close
are its boundaries to the published ones? `data/benchmark/` holds the ground truth scraped
from [ICEberg 3.0](https://tool2-mml.sjtu.edu.cn/ICEberg3/) plus the genomes it points into
(not in git — see `data/benchmark/DATA_NOTES.md` and `data/benchmark/genomes/README.md`).

**This measures sensitivity and boundary accuracy only.** The 204 comparator genomes are
other genomes of the same species; nobody has checked them for ICEs, so a call in a
comparator is not a false positive and no precision is computed anywhere.

## The ground truth

| | |
|---|---|
| Elements | 73 scorable element–genome pairs (71 ICEs, 2 IMEs), all `status == experimental` |
| Genomes | 60 focal genomes (the ones with coordinates), 204 comparators, 262 FASTAs on disk |
| Runs | 49 species groups: all focal genomes of one `species_taxid` + their shared comparators |

Only ICEberg entries with `genome_context == assembled_replicon` have coordinates that point
into an assembly; `make_ground_truth.py` keeps those, resolves which contig of the GenBank
(GCA) assembly they lie on, and flags what cannot be scored:

- `score_boundaries = False` for the 6 elements whose `sequence_note` says "partial"; they
  count for detection but their boundary deltas are left blank.
- `excluded = True` for ICE 1088 (`PbN1_GI15`): its `host_accession` is a WGS project
  placeholder, so the coordinates cannot be placed in the assembly.
- ICEberg sometimes gives a RefSeq sequence accession (`NC_…`) where the GCA FASTA uses the
  GenBank one. Single-contig assemblies resolve automatically; the two multi-contig cases are
  in `config/benchmark/accession_map.tsv`, with the reasoning, so the inference is auditable.

## Running it

```bash
conda activate ICE-detector
python scripts/benchmark/make_ground_truth.py          # results/benchmark/ground_truth.tsv
python scripts/benchmark/make_groups.py                # results/benchmark/groups.tsv
python scripts/benchmark/run_species.py 1423_Bacillus_subtilis --cpu 8
python scripts/benchmark/score_species.py 1423_Bacillus_subtilis
```

`run_species.py` symlinks the group's genomes into `results/benchmark/<group_id>/input/` as
`<accession>.fna` (the FASTAs under `data/` are only ever read) and runs `scripts/run_all.py`
with **shipped defaults**, so the benchmark measures the tool as released. `--dry-run` prints
the command; `--force` re-runs a finished group. A run takes ~1–5 min for 6 bacterial
genomes; run it in the background with a log.

`run_mode` per group (from `groups.tsv`):

| Mode | When | Why |
|---|---|---|
| `both` | ≥ 4 genomes (40 groups) | the shipped default: spots + markers |
| `markers` | 2–3 genomes (7 groups) | too few genomes for meaningful PPanGGOLiN spots |
| `blocked` | 1 genome (2 groups) | not supported yet, see [Single-genome groups](#single-genome-groups) |

## Reading the scores

`results/benchmark/<group_id>/scoring/`:

- **`element_hits.tsv`** — one row per element per scored table. `table = candidates` is
  `combined/ice_candidates.tsv`, what the tool actually reports; `table = all_regions` is
  every delineated region before the evidence filter, i.e. a recall ceiling; and
  `spots_regions` / `markers_regions` are the same regions per mode, which shows when one
  mode delineates an element better than the other (`combined/` keeps the spot region where
  both modes find an element, so a better marker-mode boundary can be hidden).
- **`miss_diagnosis.tsv`** — for every element the candidate table does not hit:
  `filtered_out`, `split`, `merged`, `contains_partial_record`, `partial_overlap` or
  `not_detected`, with the nearest region and its evidence.
  `contains_partial_record` means the candidate contains ≥ 90% of an ICEberg record flagged
  "partial ICE sequence": the record is a fragment of the real element, so a larger candidate
  is not evidence that the call is too wide.
- **`summary.tsv`** — one row per group, for the aggregate step.

Verdicts, per element and scored table:

| Verdict | Rule |
|---|---|
| `hit` | one candidate covers ≥ 50% of the element **and** the element covers ≥ 50% of it |
| `partial` | ≥ 10% of the element, or ≥ 1 kb, overlapped — but no reciprocal hit |
| `trace` | a smaller overlap |
| `missed` | no region overlaps the element |

`union_start` / `union_end` / `union_frac_truth` summarise *all* overlapping candidates, so an
element split over two regions is visible instead of silently missed. `delta_start` and
`delta_end` are signed (candidate − ICEberg; negative = the candidate starts earlier);
`delta_*_element` use the DR-refined `element_start` / `element_end` where ICE-detector found
an att pair.

## Single-genome groups

*Azorhizobium caulinodans* (GCA_000010525.1) and *Helicobacter hepaticus* (GCA_000007905.1)
have no comparator in the manifest, and `ppanggolin all` fails on a single genome: with one
genome there are 0 RGPs and 0 spots, and the run dies drawing an empty spot dendrogram
(`ValueError: empty distance matrix`). The pangenome itself is built, and
`ppanggolin write_genomes --table` writes the gene table marker mode needs, so supporting
these two groups means letting the pipeline skip PPanGGOLiN's drawing step (or running its
subcommands instead of `all`) — a change to the pipeline, not to the benchmark. Until then
both groups are `blocked` and `run_species.py` refuses them (`--mode markers` overrides).

## Full run: 47 species groups

All 47 runnable groups, 8 CPUs, shipped defaults, **59 min** in total (0.2–4.2 min per
group). 46 groups scored, **71 of the 73 elements**; the 2 unscored are the single-genome
groups, and *P. carotovorum* has no scorable element. The numbers below are after the
empty-marker-result fix, which added the two *Mycoplasma* groups (7 elements, all misses).

### Headline

| Measure | Result |
|---|---|
| **Reciprocal hits (≥ 50% both ways)** | **41/71 (58%)** |
| Hit somewhere in `all_regions` (ceiling) | 50/71 (70%) |
| ... in a spot region | 42/60 (70%) |
| ... in a marker region | 39/71 (55%) |
| Partially overlapped (≥ 10% or ≥ 1 kb) | 56/71 (79%) |
| Not overlapped at all | 15/71 (21%) |
| Median jaccard (all elements) | 0.70 |
| **Median \|Δstart\| of hits** | **310 bp** |
| **Median \|Δend\| of hits** | **379 bp** |

So: **79% of validated elements are found somewhere**, 58% are delineated well enough
to call a hit, and where the tool does hit, its boundaries land within a few hundred bp of
the published ones. Eight bp-exact edges and three bp-perfect elements (ICEXTD, TnGBS2,
ICECspPOL2 — jaccard 1.000 on both edges) came out of the run.

Categories assigned: `ICE_noOriT` 28, `ICE` 18, `dICE_noOriT` 3, `iOriT` 3, `dICE` 1,
`other` 2, `IME_noOriT` 1. Two elements reached 7/7 evidence (Tn6413, ICEKp1).

### Per species

| Species | Elements | Hits | min | Elements (verdict, jaccard) |
|---|---|---|---|---|
| *Azoarcus sp.* | 1 | 1 | 1.2 | ICEXTD **hit** 1.00 |
| *Bacillus subtilis* | 1 | 1 | 1.0 | ICEBs1 **hit** 1.00 |
| *Bacteroides fragilis* | 1 | 1 | 1.6 | CTn9343 **hit** 0.81 |
| *Bordetella petrii* | 4 | 0 | 2.6 | ICE-GI1 part 0.45; ICE-GI2 part 0.25; ICE-GI3 part 0.18; ICE-GI6 part 0.31 |
| *Chryseobacterium sp.* | 1 | 1 | 2.3 | ICECspPOL2 **hit** 1.00 |
| *Clostridium difficile* | 2 | 1 | 1.6 | Tn5397 **hit** 0.98; Tn6194 [CTnCD11] part 0.28 |
| *Delftia sp.* | 1 | 1 | 1.8 | phn Island **hit** 0.99 |
| *Elizabethkingia anophelis* | 1 | 1 | 1.2 | ICEEa1 **hit** 1.00 |
| *Enterobacter sp.* | 1 | 1 | 1.3 | Tn6397 **hit** 1.00 |
| *Glaesserella parasuis* | 2 | 2 | 0.9 | ICEGpa1804 **hit** 0.96; ICEHpa1 **hit** 0.70 |
| *Glaesserella sp.* | 1 | 1 | 0.4 | 15-184 ICE **hit** 0.99 |
| *H. somni* | 1 | 1 | 0.8 | ICEHs02 **hit** 0.65 |
| *Helicobacter pylori* | 1 | 1 | 0.6 | ICEHpyP12-1 **hit** 0.94 |
| *Klebsiella pneumoniae* | 1 | 1 | 1.6 | ICEKp1 **hit** 0.87 |
| *Lactococcus lactis* | 1 | 1 | 0.9 | Tn6098 **hit** 0.98 |
| *Legionella pneumophila* | 2 | 2 | 0.9 | LpcGI-2 **hit** 0.60; Trb-1 **hit** 1.00 |
| *Mannheimia haemolytica* | 1 | 0 | 0.8 | ICEMh1 part 0.23 |
| *Mesorhizobium ciceri* | 4 | 0 | 1.4 | ICEMcSym(1271)-α part 0.09; ICEMcSym(1271)-β miss 0.00; ICEMcSym(1271)-γ miss 0.00; ICEMcSym1192 part 0.08 |
| *Mesorhizobium loti* | 1 | 0 | 1.5 | ICEMlSym(R7A) part 0.15 |
| *Mesorhizobium loti* | 3 | 0 | 1.4 | ICEMlSym(NZP2037)-α part 0.18; ICEMlSym(NZP2037)-β miss 0.00; ICEMlSym(NZP2037)-γ miss 0.00 |
| *N. mucosa* | 1 | 1 | 1.5 | Tn6745 **hit** 0.99 |
| *P. syringae* | 1 | 0 | 2.1 | ICE-DQ part 0.34 |
| *Pasteurella multocida* | 1 | 1 | 0.7 | ICEPmu1 **hit** 0.99 |
| *Proteus cibarius* | 1 | 0 | 1.1 | ICEPciChn180 part 0.49 |
| *Proteus mirabilis* | 3 | 2 | 1.4 | ICEPm1 part 0.39; ICEPmiChnChSC1905 **hit** 0.61; ICEPmiUSA1 **hit** 0.98 |
| *Pseudomonas aeruginosa* | 4 | 3 | 2.6 | ICEPae1161 miss 0.00; PAPI-1 **hit** 0.99; Tn6413 **hit** 0.99; Tn6587 **hit** 0.93 |
| *R.anatipestifer RCAD0133* | 1 | 1 | 0.7 | ICERanRCAD0133-1 **hit** 0.87 |
| *Rheinheimera sp.* | 1 | 1 | 0.8 | ICERspD18B **hit** 0.82 |
| *Saccharopolyspora erythraea* | 1 | 0 | 4.2 | pSE211 {AICE} miss 0.00 |
| *Salmonella enterica* | 1 | 1 | 1.4 | SPI-7 **hit** 0.98 |
| *Shewanella halifaxensis* | 1 | 1 | 0.7 | ICEShaJpn1 **hit** 0.79 |
| *Shewanella putrefaciens* | 1 | 0 | 2.1 | ICESpuPO1 part 0.07 |
| *Staphylococcus aureus* | 1 | 1 | 1.0 | Tn5801 **hit** 1.00 |
| *Streptococcus agalactiae* | 4 | 4 | 0.9 | ICESa2603 **hit** 0.82; ICESag37 **hit** 1.00; TnGBS1 **hit** 0.67; TnGBS2 (genomic island X) **hit** 1.00 |
| *Streptococcus equi* | 1 | 1 | 0.7 | ICESe2 **hit** 0.94 |
| *Streptococcus mutans* | 1 | 1 | 0.6 | TnSmu1 **hit** 0.70 |
| *Streptococcus pneumoniae* | 1 | 0 | 0.8 | Tn7089 miss 0.00 |
| *Streptococcus salivarius* | 1 | 0 | 0.7 | IME_SsalL25_oriT part 0.15 |
| *Streptococcus suis* | 2 | 2 | 0.8 | ICESsu05ZYH33-1 **hit** 1.00; ICESsu90-1330 **hit** 0.59 |
| *Streptomyces coelicolor* | 1 | 0 | 2.2 | SLP1 {AICE} miss 0.00 |
| *Thiomonas sp.* | 1 | 1 | 1.0 | ICE19 **hit** 0.89 |
| *Vibrio cholerae* | 1 | 1 | 1.1 | ICEVchBan9 **hit** 0.98 |
| *Vibrio vulnificus* | 1 | 1 | 1.5 | MGIVvuTai1 **hit** 0.70 |
| *Y. hibernica* | 1 | 1 | 0.6 | ICEYh1 **hit** 1.00 |

### What predicts success

From `breakdowns.tsv`:

| Dimension | Value | Hits | Median jaccard |
|---|---|---|---|
| Element size | 20–50 kb | 10/12 (83%) | 0.99 |
| | 50–100 kb | 17/20 (85%) | 0.84 |
| | > 100 kb | 12/23 (52%) | 0.79 |
| | **< 20 kb** | **2/9 (22%)** | 0.00 |
| Mode that produced the call | spots | 30/39 (77%) | 0.93 |
| | markers | 11/17 (65%) | 0.79 |
| Marker edge type | **dr/dr** | **6/7 (86%)** | **1.00** |
| | gc on one or both edges | 1/6 (17%) | 0.58 |
| Element type | ICE | 40/61 (66%) | 0.82 |
| | IME | 1/3 (33%) | 0.15 |
| Assembly level | Complete Genome | 37/59 (63%) | 0.70 |
| | Contig / Chromosome (draft) | 4/4 (100%) | 0.89–0.94 |

Three things stand out:

1. **Mid-sized elements (20–100 kb) are the sweet spot**: 27 of 32 hit, median jaccard 0.84–0.99.
2. **Small elements (< 20 kb) are mostly swallowed** by the larger region they sit in: 2/9,
   median jaccard 0. IMEs are small, which explains the 1/3 IME rate.
3. **Direct-repeat edges are the good ones.** Where marker mode set both edges from an att
   pair, the median jaccard is 1.00 (6/7 hit); GC-extended edges give 0.58 (1/6). The DR
   search is the single most valuable boundary signal in the tool.

Draft assemblies did *not* do worse — all four draft/chromosome-level focal genomes hit.

### Why the 23 non-hits fail

| Diagnosis | n | Meaning |
|---|---|---|
| `filtered_out` | 9 | delineated well (up to jaccard 0.96) but dropped for lack of a mobility marker |
| `not_detected` | 8 | no region overlaps it |
| `merged` | 6 | the element is inside a region that is far too large |
| `split` | 3 | two or three regions cover it completely, none reciprocally ≥ 50% |
| `partial_overlap` | 3 | only a fragment of the element was called |
| `contains_partial_record` | 1 | ICEberg's record is a fragment; not scorable on boundaries |

**The mobility filter is now the single largest cause of lost hits (9), ahead of boundary
problems (merged + split + partial = 12 together) and of outright non-detection (8).** The
tool usually knows *where* the element is; what it then does with it is the problem.

### The five systematic weaknesses

1. **Tandem elements** (see the *B. petrii* case above): 4 elements lost. Three ICEs in one
   569 kb RGP, each fully contained, not one boundary right.
2. **Giant multipartite symbiosis islands** — *Mesorhizobium* went 0/8. ICEMlSym/ICEMcSym are
   ~500 kb and ICEberg splits them into α/β/γ pieces. Three of the eight *are* reciprocal hits
   in `all_regions` (β at jaccard 0.96) and were then dropped as `category = none`: the island
   body carries no mobility gene, while the small fragments that do carry one are the wrong
   pieces.
3. **AICEs are outside the evidence model** — pSE211 (filtered out, jaccard 0.97 in
   `all_regions`) and SLP1 (not detected at all). Actinomycete ICEs transfer double-stranded
   DNA with a single FtsK/SpoIIIE translocase (TraB) and carry no MOB relaxase, no T4SS and no
   recognised oriT, so no mobility marker can fire. **A TraB/FtsK HMM would fix both.**
4. **The mobility filter is the biggest single cause of lost hits** — 9 `filtered_out`, each
   one delineated at jaccard 0.53–0.97. Recall is limited by the oriT/MOB/T4SS profiles, not
   by delineation. `all_regions` recovers 9 elements that `ice_candidates.tsv` drops.
   Four of them are the *M. hominis* ICEs (ICEHo35-I/II, ICEHo4235-I/II), delineated at
   jaccard 0.68–0.96 and all called `category = none`: like AICEs, *Mycoplasma* ICEs carry no
   MOB relaxase, no classical T4SS and no recognised oriT, and move DNA with an FtsK/HerA-family
   ATPase (TraE/CDS5). The same TraB/FtsK profile would cover both groups.
5. **Comparator choice inflates RGPs.** *S. putrefaciens* produced a single **1.59 Mb** RGP (a
   third of the chromosome) containing the 111 kb ICESpuPO1 — jaccard 0.07. That group's
   comparators include genus-rank fallbacks; `rank_used` in the manifest marks 28 such
   comparators, and whether genus-rank groups systematically do worse is worth testing.

### A bug this found (fixed)

`find_marker_regions.py` used to `sys.exit("No marker candidates.")` when a genome set yields
no marker candidate at all — a non-zero exit, so `run_all.py` aborted and threw away the
spot-mode results it had already computed. Both *Mycoplasma* groups (665 kb minimal genomes,
no clustered mobility genes) died this way. It now writes header-only tables and continues;
`summarize_conjugation`, `summarize_orit`, `summarize_integrase` and `gc_content` grew
explicit column lists so their empty tables stay readable, and `tests/test_units.py` covers
the whole empty path including `build_table`.

The two groups now run, and both are informative: *M. hominis* delineates all four of its
ICEs (jaccard 0.68–0.96) and then filters them all out, while *M. agalactiae* produces no
region at all. Scoring them lowered the headline hit rate from 64% to 58%, which is the
honest figure — those 7 elements were previously invisible rather than absent.

## Case studies

### *Bacillus subtilis*: a conserved ICE only marker mode can see

| Element | Verdict | Jaccard | Δstart | Δend | Call |
|---|---|---|---|---|---|
| ICEBs1 (`AL009126.3:529423..549932`) | hit | 0.997 | −61 bp | 0 bp | `ICE_noOriT`, 6/7 evidence |

Found by **marker mode**, not by spots (`spot_id = no_spot`): ICEBs1 is present in all six
*B. subtilis* genomes, so PPanGGOLiN calls its genes persistent and it forms no spot — the
case marker mode exists for. Both edges came from a 60 bp direct repeat at `tRNA-Leu(gag)`,
which is the published `trnS-leu2` attachment site, and the right edge matches ICEberg to the
base; the left edge is 61 bp further out because the candidate includes the attL copy.
MacSyFinder found a complete `T4SS_typeFA` (8/8) and an `MOBT` relaxase; no oriT profile hit,
hence `ICE_noOriT`.

### *Bordetella petrii*: adjacent elements

`GCA_000067205.1` carries four experimentally validated ICEs, three of them in tandem
(ICE-GI1 1,083,989–1,339,502; ICE-GI2 1,350,129–1,493,558; ICE-GI3 1,493,541–1,595,651).

| Element | `candidates` | best spot region | best marker region |
|---|---|---|---|
| ICE-GI1 | merged | jaccard 0.45 | **hit**, jaccard 0.57 |
| ICE-GI2 | merged | jaccard 0.25 | **hit**, jaccard 0.59 |
| ICE-GI3 | merged | jaccard 0.18 | jaccard 0.30 |
| ICE-GI6 | merged | jaccard 0.31 | jaccard 0.39, Δend **−1 bp** |

PPanGGOLiN puts GI1+GI2+GI3 in **one 569 kb RGP** (`spot_42`) that also runs 57 kb past the
left edge, so every element is fully contained (`frac_truth` ≈ 1.0) but none reaches a
reciprocal hit: all four are diagnosed `merged`, and the sequence-level recall is perfect
while the boundary-level recall is zero. This is the `--merge-gap` limitation in the README
seen from the outside: tandem elements with no tRNA between them become one region.

Marker mode delineates two of them well enough to hit, and its GI6 right edge lands 1 bp from
the published coordinate at `tRNA-Gly(ccc)` — the `tRNA-44` insertion site ICEberg reports.
Those regions are **not** in `combined/ice_candidates.tsv`: the 50% overlap rule drops a
marker region that overlaps a spot candidate, so here the coarser call wins. Worth
considering as a change to `combine_modes.py`, and the reason `element_hits.tsv` scores both
modes separately.

### *Clostridium difficile*: a clean hit and a partial record

Two focal genomes in one run (GCA_000009205.2, GCA_000210455.1) + 5 comparators, 1.7 min.

| Element | Verdict | Jaccard | Δstart | Δend |
|---|---|---|---|---|
| Tn5397 (`AM180355.1:585384..606040`) | hit | 0.984 | +311 bp | −12 bp |
| Tn6194 \[CTnCD11\] (`FN665654.1:3131167..3139326`) | `contains_partial_record` | 0.28 | not scored | not scored |

Tn5397 is a Tn916-family conjugative transposon: spot mode and marker mode put its edges at
exactly the same two coordinates, within 311 bp of ICEberg on the left and 12 bp on the right,
with no DR found (`ICE_noOriT`, 4/7 evidence).

Tn6194's ICEberg entry is 8,160 bp marked "partial ICE sequence" — a fragment of a ~25 kb
element — and the 27.4 kb candidate contains all of it, with a `tRNA-Arg(cct)` edge. Scored
naively this looks like a merge; it is why `score_boundaries = False` elements get the
`contains_partial_record` diagnosis instead.

### *Neisseria mucosa*: a draft assembly

`GCA_000173875.1` is a 67-contig draft assembly — the fragmented-input case.

| Element | Verdict | Jaccard | Δstart | Δend |
|---|---|---|---|---|
| Tn6745 (`ACDX02000001.1:182977..219037`, 36 kb) | hit | 0.992 | +217 bp | −91 bp |

Called `ICE_noOriT` (4/7 evidence: T4SS + MOB relaxase, a 16 bp DR, atypical GC) from spot
mode; marker mode agrees on the right edge to the base and sets its left edge 907 bp inside
(`core`, i.e. no DR/tRNA/GC edge found on that side). Being a draft assembly did not hurt
here: the element sits well inside its contig, so neither edge is a contig border.
