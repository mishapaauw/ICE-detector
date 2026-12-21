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
| `single` | 1 genome (2 groups) | no pangenome is possible: pyrodigal + marker mode, see [Single-genome groups](#single-genome-groups) |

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
have no comparator in the manifest, and `ppanggolin all` cannot run on one genome: with a
single genome there are 0 RGPs and 0 spots, and the run dies drawing an empty spot
dendrogram (`ValueError: empty distance matrix`) **before** `table/` is written, so nothing
downstream has gene coordinates. (With two genomes it gets further and then dies in
partitioning: `The gene family has not been associated to a partition`.)

Marker mode does not need a pangenome — it starts from the mobility genes themselves — only
PPanGGOLiN's *output*. `run_all.py --no-pangenome` therefore calls `annotate_genomes.py`,
which runs pyrodigal (the same gene caller PPanGGOLiN uses, already an environment
dependency) and writes the three things the pipeline actually reads: `table/<genome>.tsv`
with the columns PPanGGOLiN writes, the protein FASTAs in MacSyFinder's `by_contig` layout
so `detect_conjugation.sh` can skip extracting genes from `pangenome.h5`, and empty
`spots.tsv` / `regions_of_genomic_plasticity.tsv`, which `build_table.py` reads
unconditionally. Every gene is its own family and every partition is `cloud`: with one
genome there is no frequency across genomes to estimate, so no partition claim would mean
anything, and marker mode branches on neither. `run_all.py` selects this path by itself when
the input holds one genome, and `run_species.py` passes the flag explicitly for a `single`
group.

Both groups now run:

| Group | Element | Result |
|---|---|---|
| *A. caulinodans* | ICEAc, 89,794 bp | **hit**, jaccard 0.98 (4,346,088–4,433,925 vs 4,346,061–4,435,854), `ICE_noOriT`, 6/8 evidence |
| *H. hepaticus* | HHGI1, 71,027 bp | missed: no marker cluster qualifies |

HHGI1 is missed for an ordinary reason rather than a broken path. MacSyFinder finds **no
conjugation system at all** in that genome, there is no relaxase and no translocase, and the
element's only marker is a single tyrosine recombinase inside it (CDS_0261 at
263,405–264,250). The one oriT hit lies 1.4 Mb away at 1,627,540 and fails the E-value
filter (0.15) in any case, so the cluster is integrase-only — which the selection rule
rejects deliberately, because integrase-only clusters are mostly prophages.

## Full run: 47 species groups

All 47 runnable groups, 8 CPUs, shipped defaults, **59 min** in total (0.2–4.2 min per
group). 46 groups scored, **71 of the 73 elements**; the 2 unscored are the single-genome
groups, and *P. carotovorum* has no scorable element. The numbers below are after the
empty-marker-result fix, which added the two *Mycoplasma* groups (7 elements, all misses).

### Headline

| Measure | Result |
|---|---|
| **Reciprocal hits (≥ 50% both ways)** | **50/71 (70%)** |
| Hit somewhere in `all_regions` (ceiling) | 57/71 (80%) |
| ... in a spot region | 46/60 (77%) |
| ... in a marker region | 39/71 (55%) |
| Partially overlapped (≥ 10% or ≥ 1 kb) | 59/71 (83%) |
| Not overlapped at all | 12/71 (17%) |
| Median jaccard (all elements) | 0.82 |
| **Median \|Δstart\| of hits** | **346 bp** |
| **Median \|Δend\| of hits** | **379 bp** |

So: **83% of validated elements are found somewhere**, 70% are delineated well enough to
call a hit, and where the tool does hit, its boundaries land within a few hundred bp of the
published ones.

Categories assigned: `ICE_noOriT` 28, `ICE` 18, `dICE_noOriT` 3, `iOriT` 3, `other` 5,
`dICE` 1, `IME_noOriT` 1.

These are the numbers after the translocase, tandem-splitting and att-trimming work
(commit `5def708`). Against the previous full run, of the 64 elements scored in both:
**7 gained a hit, none lost one, and no boundary got worse.**

| Element | jaccard before → after | what changed |
|---|---|---|
| ICESpuPO1 | 0.07 → 0.96 | att trim / split |
| ICE-GI3 | 0.18 → 1.00 | att cut point |
| ICE-GI6 | 0.31 → 1.00 | tRNA cut + att trim (140,387 bp removed) |
| ICE-GI2 | 0.25 → 0.93 | tRNA + att cuts |
| ICE-GI1 | 0.45 → 0.82 | tRNA cut |
| Tn7089 | 0.00 → 0.53 | nested marker candidate kept |
| ICEMh1 | 0.23 → 0.55 | nested marker candidate kept |

Two more hits come from *M. hominis*, whose runs aborted before the empty-table fix:
ICEHo35-I (0.68) and ICEHo4235-I (0.96), both found through a degenerate TraE translocase.

### Per species

| Species | Elements | Hits | Elements (verdict, jaccard) |
|---|---|---|---|
| *Azoarcus sp* | 1 | 1 | ICEXTD **hit** 1.00 |
| *Bacillus subtilis* | 1 | 1 | ICEBs1 **hit** 1.00 |
| *Bacteroides fragilis* | 1 | 1 | CTn9343 **hit** 0.81 |
| *Bordetella petrii* | 4 | 4 | ICE-GI1 **hit** 0.82; ICE-GI2 **hit** 0.93; ICE-GI3 **hit** 1.00; ICE-GI6 **hit** 1.00 |
| *Chryseobacterium sp* | 1 | 1 | ICECspPOL2 **hit** 1.00 |
| *Clostridium difficile* | 2 | 1 | Tn5397 **hit** 0.98; Tn6194 [CTnCD11] part 0.28 |
| *Delftia sp* | 1 | 1 | phn Island **hit** 0.95 |
| *Elizabethkingia anophelis* | 1 | 1 | ICEEa1 **hit** 1.00 |
| *Enterobacter sp* | 1 | 1 | Tn6397 **hit** 1.00 |
| *Glaesserella parasuis* | 2 | 2 | ICEGpa1804 **hit** 0.96; ICEHpa1 **hit** 0.70 |
| *Glaesserella sp* | 1 | 1 | 15-184 ICE **hit** 0.99 |
| *H somni* | 1 | 1 | ICEHs02 **hit** 0.65 |
| *Helicobacter pylori* | 1 | 1 | ICEHpyP12-1 **hit** 0.94 |
| *Klebsiella pneumoniae* | 1 | 1 | ICEKp1 **hit** 0.87 |
| *Lactococcus lactis* | 1 | 1 | Tn6098 **hit** 0.98 |
| *Legionella pneumophila* | 2 | 2 | LpcGI-2 **hit** 0.60; Trb-1 **hit** 1.00 |
| *M hominis* | 4 | 2 | ICEHo35-I **hit** 0.68; ICEHo35-II miss 0.00; ICEHo4235-I **hit** 0.96; ICEHo4235-II miss 0.00 |
| *Mannheimia haemolytica* | 1 | 1 | ICEMh1 **hit** 0.55 |
| *Mesorhizobium ciceri* | 4 | 0 | ICEMcSym(1271)-α part 0.09; ICEMcSym(1271)-β miss 0.00; ICEMcSym(1271)-γ miss 0.00; ICEMcSym1192 part 0.08 |
| *Mesorhizobium loti* | 1 | 0 | ICEMlSym(R7A) part 0.15 |
| *Mesorhizobium loti* | 3 | 0 | ICEMlSym(NZP2037)-α part 0.18; ICEMlSym(NZP2037)-β miss 0.00; ICEMlSym(NZP2037)-γ miss 0.00 |
| *Mycoplasma agalactiae* | 3 | 0 | ICEA(5632)-I miss 0.00; ICEA(5632)-II miss 0.00; ICEA(5632)-III miss 0.00 |
| *N mucosa* | 1 | 1 | Tn6745 **hit** 0.99 |
| *P syringae* | 1 | 0 | ICE-DQ part 0.34 |
| *Pasteurella multocida* | 1 | 1 | ICEPmu1 **hit** 0.99 |
| *Proteus cibarius* | 1 | 0 | ICEPciChn180 part 0.49 |
| *Proteus mirabilis* | 3 | 2 | ICEPm1 part 0.39; ICEPmiChnChSC1905 **hit** 0.61; ICEPmiUSA1 **hit** 0.98 |
| *Pseudomonas aeruginosa* | 4 | 3 | ICEPae1161 miss 0.00; PAPI-1 **hit** 0.99; Tn6413 **hit** 0.99; Tn6587 **hit** 0.93 |
| *R anatipestifer RCAD0133* | 1 | 1 | ICERanRCAD0133-1 **hit** 0.87 |
| *Rheinheimera sp* | 1 | 1 | ICERspD18B **hit** 0.82 |
| *Saccharopolyspora erythraea* | 1 | 0 | pSE211 {AICE} miss 0.00 |
| *Salmonella enterica* | 1 | 1 | SPI-7 **hit** 0.98 |
| *Shewanella halifaxensis* | 1 | 1 | ICEShaJpn1 **hit** 0.79 |
| *Shewanella putrefaciens* | 1 | 1 | ICESpuPO1 **hit** 0.96 |
| *Staphylococcus aureus* | 1 | 1 | Tn5801 **hit** 1.00 |
| *Streptococcus agalactiae* | 4 | 4 | ICESa2603 **hit** 0.82; ICESag37 **hit** 1.00; TnGBS1 **hit** 0.67; TnGBS2 (genomic island X) **hit** 1.00 |
| *Streptococcus equi* | 1 | 1 | ICESe2 **hit** 0.94 |
| *Streptococcus mutans* | 1 | 1 | TnSmu1 **hit** 0.70 |
| *Streptococcus pneumoniae* | 1 | 1 | Tn7089 **hit** 0.53 |
| *Streptococcus salivarius* | 1 | 0 | IME_SsalL25_oriT part 0.15 |
| *Streptococcus suis* | 2 | 2 | ICESsu05ZYH33-1 **hit** 1.00; ICESsu90-1330 **hit** 0.59 |
| *Streptomyces coelicolor* | 1 | 0 | SLP1 {AICE} miss 0.00 |
| *Thiomonas sp* | 1 | 1 | ICE19 **hit** 0.89 |
| *Vibrio cholerae* | 1 | 1 | ICEVchBan9 **hit** 0.98 |
| *Vibrio vulnificus* | 1 | 1 | MGIVvuTai1 **hit** 0.70 |
| *Y hibernica* | 1 | 1 | ICEYh1 **hit** 1.00 |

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

### Why the 21 non-hits fail

| Diagnosis | n | Meaning |
|---|---|---|
| `not_detected` | 8 | no region overlaps it |
| `filtered_out` | 7 | delineated well (up to jaccard 0.96) but dropped for lack of a mobility marker or of evidence |
| `partial_overlap` | 3 | only a fragment of the element was called |
| `merged` | 1 | the element is inside a region that is far too large |
| `split` | 1 | two or three regions cover it completely, none reciprocally ≥ 50% |
| `contains_partial_record` | 1 | ICEberg's record is a fragment; not scorable on boundaries |

Boundary problems have largely gone: `merged` fell from 6 to 1 and `split` from 3 to 1
once a spot region covering a tandem array is cut at its integration sites and trimmed to
its att site. **Non-detection (8) is now the largest cause, with the mobility filter (7)
second** — the tool either never sees the element, or sees it and then drops it; mis-drawn
boundaries are no longer the main failure.

### How the `--min-evidence` waiver was chosen

Of the elements diagnosed `filtered_out`, three were not blocked by the mobility filter at
all — they carry a mobility marker and were dropped by `--min-evidence 2`:

| element | jaccard | sole evidence |
|---|---|---|
| ICE-DQ | 0.52 | `orit` |
| ICEHo35-II | 0.84 | `translocase` (degenerate TraE) |
| ICEHo4235-II | 0.93 | `translocase` (degenerate TraE) |

Letting a lone mobility marker satisfy the threshold would admit 23 regions across the
benchmark, 10 of them in focal genomes. Those 10 were pulled out as FASTA and inspected by
hand (BLAST against NCBI); the verdicts fall exactly along the marker type:

| sole marker | focal | comparator | verdict on the focal regions |
|---|---|---|---|
| oriT | 2 | 2 | *P. syringae* a real element, *B. petrii* plausible |
| translocase | 2 | 2 | both are the validated *M. hominis* ICEs |
| relaxase **+ dCONJ** | 3 | 2 | the three 46.6 kb *S. agalactiae* copies, real |
| relaxase alone | 2 | 1 | *C. difficile*, *M. ciceri*: not elements |
| T4SS alone | 1 | 6 | *M. ciceri*: not an element |

So the waiver is restricted to the markers that stood up: **a lone oriT, a lone translocase,
or a relaxase backed by a conjugation system (complete or decayed)**. A bare relaxase or a
bare T4SS still needs a second evidence type. That admits 13 of the 23 regions (7 focal,
6 comparator) and leaves out all three focal regions judged not to be elements — 6 of the 10
it excludes are comparator T4SS-only regions.

This also matches how discriminating each signal is. Over the 57 regions that match a
validated element, against all 3,705 regions:

| signal | in validated elements | in all regions | enrichment |
|---|---|---|---|
| T4SS | 72% | 14.8% | 4.9x |
| translocase | 33% | 7.1% | 4.7x |
| oriT | 33% | 7.6% | 4.4x |
| relaxase | 79% | 20.2% | 3.9x |
| integrase | 84% | 43.4% | 1.9x |
| tRNA | 42% | 23.6% | 1.8x |
| direct repeat | 46% | 26.2% | 1.7x |
| atypical GC | 54% | 35.0% | 1.6x |

**The mobility markers are the discriminating ones; DR and tRNA are the weakest.** That is
worth stating plainly, because the opposite is easy to assume: a DR pair is the *best
boundary* signal there is (regions with a DR at both edges hit 6 of 6, median jaccard 1.00),
but it says little about whether the region is an element, since a quarter of all regions
carry one. Dropping the mobility requirement for `integrase+DR+tRNA` regions was measured and
rejected: it would add 180 candidates (+20%) to recover one element, against 13 for three.

The headline numbers above predate this change; the waiver was verified on unit tests and on
the `data/test` end-to-end expectations (unchanged), not yet by a re-run of the full sweep.

### The systematic weaknesses, and what is left of them

Five were identified in the first full run. Three have been addressed; the numbers below
are what remains.

1. **Tandem elements — fixed.** *B. petrii* went 0/4 to **4/4** (jaccard 0.82, 0.93, 1.00,
   1.00). A spot region holding several module-bearing marker cores is cut at its
   integration sites: an internal tRNA with an integrase nearby, and copies of the
   attachment site found from such a tRNA. See the case study below.
2. **Giant multipartite symbiosis islands — unchanged.** *Mesorhizobium* is still 0/8.
   ICEMlSym/ICEMcSym are ~500 kb and ICEberg splits them into α/β/γ pieces; three of the
   eight are reciprocal hits in `all_regions` (β at jaccard 0.96) and are then dropped as
   `category = none`, because the island body carries no mobility gene while the small
   fragments that do carry one are the wrong pieces. The tandem splitter does not help:
   these are one island cut up by the *record*, not several elements in a row.
3. **AICEs — addressed, but not recovered.** A translocase step (PF01580, with the
   FtsK-specific α/γ domains and length as exclusions) now gives AICEs and Mollicute ICEs a
   mobility marker of their own. It recovered **2 of the 4 *M. hominis* ICEs** through a
   degenerate TraE. Both actinomycete AICEs are still missed, for reasons that are not the
   marker's: SLP1 has no region overlapping it at all, and pSE211's region contains a
   726 aa FtsK-family protein that scores 17.4 bits — below Pfam's gathering threshold of
   24 and below our floor of 20. Lowering the floor to ~17 would admit 51 further
   in-region proteins across 11 species, mostly in hosts with no TraB or TraE at all;
   telling those apart needs host taxonomy, which the pipeline does not have.
4. **The mobility filter — still second-largest.** 7 `filtered_out`, each delineated at
   jaccard 0.53–0.97. Recall remains limited by the oriT/MOB/T4SS profiles rather than by
   delineation: `all_regions` recovers 7 elements that `ice_candidates.tsv` drops.
5. **Comparator choice inflates RGPs — much improved.** *S. putrefaciens* produced a single
   **1.59 Mb** RGP containing the 111 kb ICESpuPO1, scoring jaccard 0.07; after splitting
   and att-trimming the same element is a **hit at 0.96**. Whether genus-rank comparators
   (`rank_used` marks 28 of them) systematically do worse is still worth testing.

### Boundary accuracy, by the method that set the edge

Measured over the hits of the earlier run, the edge method matters more than anything else:

| Method | n edges | Median abs error |
|---|---|---|
| `dr` (att pair) | 6 | 10–30 bp |
| `trna` | 2 | 26 bp |
| RGP/spot edge | 39 | ~580–720 bp, with tails to ±800 kb |
| `gc` | 4–5 | 5,700–31,400 bp |
| `core` | 3–4 | 11,800–29,600 bp |

Two findings came out of chasing the worst cases. First, the error is **not** systematically
asymmetric: median Δstart was +47 bp and median Δend +0 bp, with an overhang over 1 kb on
the left in 16 of 54 elements and on the right in 17. Second, where the published
coordinates and ours disagree by a lot, **the published ones are right**: ICE-GI6 (18 bp att,
offsets +0/−17), ICEHpa1 (26 bp, +9/+20) and LpcGI-2 (19 bp, −107/−123) all have a clean att
pair at ICEberg's coordinates and none at ours. Gene partition cannot be used to trim the
difference — the overhangs are 85% `cloud` genes against 72% inside the elements, so the
extra DNA is as accessory as the element itself.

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

### *Bordetella petrii*: adjacent elements, and how they were separated

`GCA_000067205.1` carries four experimentally validated ICEs, three of them in tandem
(ICE-GI1 1,083,989–1,339,502; ICE-GI2 1,350,129–1,493,558; ICE-GI3 1,493,541–1,595,651).

PPanGGOLiN puts GI1+GI2+GI3 in **one 569 kb RGP** (`spot_42`) that also runs 57 kb past the
left edge, so every element was fully contained (`frac_truth` ≈ 1.0) but none reached a
reciprocal hit: all four were diagnosed `merged`. Sequence-level recall was perfect,
boundary-level recall zero.

Three changes fixed it, each adding what the previous one could not reach:

| Element | before | + nested markers | + tRNA cuts | + att cut & trim |
|---|---|---|---|---|
| ICE-GI1 | part 0.45 | **hit** 0.57 | **hit** 0.82 | **hit** 0.82, Δend −18 bp |
| ICE-GI2 | part 0.25 | **hit** 0.59 | **hit** 0.56 | **hit** 0.93, Δend −18 bp |
| ICE-GI3 | part 0.18 | part 0.30 | part 0.40 | **hit** 1.00, Δstart **+0 bp** |
| ICE-GI6 | part 0.31 | part 0.39 | **hit** 0.53, Δend −1 bp | **hit** 1.00, Δstart **+0 bp** |

1. `combine_modes.py` now keeps a marker candidate nested inside a spot candidate when it is
   much smaller and carries its own module, instead of dropping it under the 50% overlap
   rule. That alone recovered GI1 and GI2.
2. `split_regions.py` cuts the RGP at `tRNA-Gly(gcc)` (1,339,485), which has an integrase
   227 bp away and *contains* GI1's published end. Cutting between marker cores would have
   missed it — the junction lies inside a core — and the midpoint of the gap between cores
   would have cut GI1 in half.
3. The GI2|GI3 junction has **no tRNA**, and no GC signal either (it ranks 26th of 472
   candidate changepoints). What it does have is the att site: GI2 ends at 1,493,558 and GI3
   starts at 1,493,541, overlapping by exactly one 18 bp att. Tandem elements *share* that
   copy, so `direct_repeats.py`'s pair search cannot see it. Seeding from the tRNA cut
   instead recovers the att (an 18-mer whose second copy is GI1's published start, to the
   base) and finds the junction as a 2-mismatch copy with an integrase 227 bp away — the
   only att cut made in 330 regions. Finally `refine_edges.py` trimmed GI6's region back to
   its own att copy, removing **140,387 bp** and landing on the published start exactly.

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
