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

A third group uses this path without being a `single` group. *M. agalactiae* has 2 genomes,
which is enough for PPanGGOLiN to start and not enough for it to finish (`The gene family
has not been associated to a partition`), so its focal genome `GCA_000089865.1` was run on
its own with `--no-pangenome`. **That group is therefore scored on a different input from
every other group in the benchmark** — the comparator genome is dropped. It is reported here
because the alternative is not scoring it at all, but it is not a like-for-like comparison.
Extending the automatic fallback from 1 genome to "a pangenome that cannot be partitioned"
would make this uniform.

HHGI1 is missed for an ordinary reason rather than a broken path. MacSyFinder finds **no
conjugation system at all** in that genome, there is no relaxase and no translocase, and the
element's only marker is a single tyrosine recombinase inside it (CDS_0261 at
263,405–264,250). The one oriT hit lies 1.4 Mb away at 1,627,540 and fails the E-value
filter (0.15) in any case, so the cluster is integrase-only — which the selection rule
rejects deliberately, because integrase-only clusters are mostly prophages.

## Full run: 49 species groups

All 49 groups, 9 CPUs, shipped defaults, 66 min, no group failed. 48 groups scored,
**all 73 elements**;
*P. carotovorum* is the one unscored group, because its only element is the excluded
record 1088. Every group now runs: the two single-genome groups go through
`--no-pangenome` (pyrodigal + marker mode), and *M. agalactiae* was run from its focal
genome alone for the same reason — see the note at the end of this section.

### Headline

| Measure | Result |
|---|---|
| **Reciprocal hits (≥ 50% both ways)** | **51/73 (70%)** |
| Hit somewhere in `all_regions` (ceiling) | 59/73 (81%) |
| ... in a spot region | 46/60 (77%) |
| ... in a marker region | 42/73 (58%) |
| Partially overlapped (≥ 10% or ≥ 1 kb) | 59/73 (81%) |
| Not overlapped at all | 14/73 (19%) |
| Median jaccard (all elements) | 0.825 |
| Median jaccard (hits only) | 0.965 |
| **Median \|Δstart\| of hits** | **310 bp** |
| **Median \|Δend\| of hits** | **306 bp** |

Categories assigned: `ICE_noOriT` 30, `ICE` 17, `iOriT` 4, `other` 4, `dICE_noOriT` 3,
`dICE` 1. Miss diagnoses: `filtered_out` 8, `not_detected` 8, `partial_overlap` 3,
`merged` 1, `split` 1, `contains_partial_record` 1.

#### Against the previous full run

One element changed, in either direction:

| Element | before → after | why |
|---|---|---|
| ICEHo4235-II | 0.98 hit → **miss** | its only marker was a 123 aa, 22.2 bit PF01580 fragment, admitted by the `traE` rule that has since been removed |

Nothing was gained, nothing else was lost, and no boundary moved by more than 0.02 jaccard.
The ceiling is unchanged at 59/73, so no element became *undetectable*; the delineation
numbers are flat (\|Δstart\| 309 → 310 bp, \|Δend\| 316 → 306 bp).

That is the full cost of three changes made since: dropping the 900 aa translocase length
cap, dropping the Mollicute `traE` rule, and refusing a translocase that CONJScan has
already placed in a T4SS. Two of those remove evidence, so a flat result is the point - the
calls they removed were not describing real proteins.

Worth recording about the third: removing the length cap admits 18 more PF01580 proteins in
*S. coelicolor*, the most translocase-rich genome in the set, and **none** of them became a
candidate (focal candidates unchanged at 5, SLP1 still a hit at jaccard 0.99). Over the 26
groups where a mid-sweep comparison was made, total candidates moved 392 → 399. The region
and evidence gates absorb the extra hits; the cap was not doing the work it claimed to.

#### What the Mollicute groups cost

All 7 Mollicute elements are now missed, in two different ways:

- the 4 *M. hominis* elements are **delineated correctly and then dropped** for want of a
  mobility marker (`filtered_out`; all 4 are hits in `all_regions` at jaccard 0.74, 0.87,
  0.98, 0.98);
- the 3 *M. agalactiae* copies of ICEA are `not_detected` - that group has 2 genomes, so it
  runs marker-mode only, and with no mobility marker there is no seed and no region at all.

This is a deliberate position, not an oversight: see "Counting unplaced CONJScan hits: tried
and reverted" below, and README "Limitations". Earlier runs scored up to 4/7 here, but on
PF01580 hits matching 15-32% of the model at 16-22 bits - the wrong protein family entirely,
since Mollicute ICEs carry no FtsK/SpoIIIE translocase at all.

### Per species

| Species | Elements | Hits | Elements (verdict, jaccard) |
|---|---|---|---|
| *Azoarcus sp.* | 1 | 1 | ICEXTD **hit** 1.00 |
| *Azorhizobium caulinodans* | 1 | 1 | ICEAc **hit** 0.98 |
| *Bacillus subtilis* | 1 | 1 | ICEBs1 **hit** 1.00 |
| *Bacteroides fragilis* | 1 | 1 | CTn9343 **hit** 0.81 |
| *Bordetella petrii* | 4 | 4 | ICE-GI1 **hit** 0.82; ICE-GI2 **hit** 0.93; ICE-GI3 **hit** 1.00; ICE-GI6 **hit** 1.00 |
| *Chryseobacterium sp.* | 1 | 1 | ICECspPOL2 **hit** 1.00 |
| *Clostridium difficile* | 2 | 1 | Tn5397 **hit** 0.98; Tn6194 [CTnCD11] partial 0.28 |
| *Delftia sp.* | 1 | 1 | phn Island **hit** 0.95 |
| *Elizabethkingia anophelis* | 1 | 1 | ICEEa1 **hit** 1.00 |
| *Enterobacter sp.* | 1 | 1 | Tn6397 **hit** 1.00 |
| *Glaesserella parasuis* | 2 | 2 | ICEGpa1804 **hit** 0.96; ICEHpa1 **hit** 0.70 |
| *Glaesserella sp.* | 1 | 1 | 15-184 ICE **hit** 0.99 |
| *H. somni* | 1 | 1 | ICEHs02 **hit** 0.65 |
| *Helicobacter hepaticus* | 1 | 0 | HHGI1 missed 0.00 |
| *Helicobacter pylori* | 1 | 1 | ICEHpyP12-1 **hit** 0.94 |
| *Klebsiella pneumoniae* | 1 | 1 | ICEKp1 **hit** 0.87 |
| *Lactococcus lactis* | 1 | 1 | Tn6098 **hit** 0.98 |
| *Legionella pneumophila* | 2 | 2 | LpcGI-2 **hit** 0.60; Trb-1 **hit** 1.00 |
| *M. hominis* | 4 | 0 | ICEHo35-I missed 0.00; ICEHo35-II missed 0.00; ICEHo4235-I missed 0.00; ICEHo4235-II missed 0.00 |
| *Mannheimia haemolytica* | 1 | 1 | ICEMh1 **hit** 0.55 |
| *Mesorhizobium ciceri* | 4 | 0 | ICEMcSym(1271)-α partial 0.11; ICEMcSym(1271)-β missed 0.00; ICEMcSym(1271)-γ missed 0.00; ICEMcSym1192 partial 0.08 |
| *Mesorhizobium loti* | 4 | 0 | ICEMlSym(R7A) partial 0.15; ICEMlSym(NZP2037)-α partial 0.18; ICEMlSym(NZP2037)-β missed 0.00; ICEMlSym(NZP2037)-γ missed 0.00 |
| *Mycoplasma agalactiae* | 3 | 0 | ICEA(5632)-II missed 0.00; ICEA(5632)-III missed 0.00; ICEA(5632)-I missed 0.00 |
| *N. mucosa* | 1 | 1 | Tn6745 **hit** 0.99 |
| *P. syringae* | 1 | 1 | ICE-DQ **hit** 0.52 |
| *Pasteurella multocida* | 1 | 1 | ICEPmu1 **hit** 0.99 |
| *Proteus cibarius* | 1 | 0 | ICEPciChn180 partial 0.49 |
| *Proteus mirabilis* | 3 | 2 | ICEPmiChnChSC1905 **hit** 0.61; ICEPm1 partial 0.39; ICEPmiUSA1 **hit** 0.98 |
| *Pseudomonas aeruginosa* | 4 | 3 | ICEPae1161 missed 0.00; PAPI-1 **hit** 0.99; Tn6413 **hit** 0.99; Tn6587 **hit** 0.93 |
| *R.anatipestifer RCAD0133* | 1 | 1 | ICERanRCAD0133-1 **hit** 0.87 |
| *Rheinheimera sp.* | 1 | 1 | ICERspD18B **hit** 0.82 |
| *Saccharopolyspora erythraea* | 1 | 0 | pSE211 {AICE} missed 0.00 |
| *Salmonella enterica* | 1 | 1 | SPI-7 **hit** 0.98 |
| *Shewanella halifaxensis* | 1 | 1 | ICEShaJpn1 **hit** 0.79 |
| *Shewanella putrefaciens* | 1 | 1 | ICESpuPO1 **hit** 0.96 |
| *Staphylococcus aureus* | 1 | 1 | Tn5801 **hit** 1.00 |
| *Streptococcus agalactiae* | 4 | 4 | TnGBS2 (genomic island X) **hit** 1.00; TnGBS1 **hit** 0.99; ICESa2603 **hit** 0.82; ICESag37 **hit** 1.00 |
| *Streptococcus equi* | 1 | 1 | ICESe2 **hit** 0.94 |
| *Streptococcus mutans* | 1 | 1 | TnSmu1 **hit** 0.70 |
| *Streptococcus pneumoniae* | 1 | 1 | Tn7089 **hit** 0.53 |
| *Streptococcus salivarius* | 1 | 0 | IME_SsalL25_oriT partial 0.15 |
| *Streptococcus suis* | 2 | 2 | ICESsu90-1330 **hit** 0.59; ICESsu05ZYH33-1 **hit** 1.00 |
| *Streptomyces coelicolor* | 1 | 1 | SLP1 {AICE} **hit** 0.99 |
| *Thiomonas sp.* | 1 | 1 | ICE19 **hit** 0.89 |
| *Vibrio cholerae* | 1 | 1 | ICEVchBan9 **hit** 0.98 |
| *Vibrio vulnificus* | 1 | 1 | MGIVvuTai1 **hit** 0.70 |
| *Y. hibernica* | 1 | 1 | ICEYh1 **hit** 0.83 |

### What predicts success

**By element size**

| Value | Elements | Hits | Hit rate | Median jaccard |
|---|---|---|---|---|
| `50-100 kb` | 22 | 20 | 91% | 0.84 |
| `>100 kb` | 23 | 17 | 74% | 0.93 |
| `20-50 kb` | 19 | 11 | 58% | 0.94 |
| `<20 kb` | 9 | 4 | 44% | 0.28 |

**By which mode made the call**

| Value | Elements | Hits | Hit rate | Median jaccard |
|---|---|---|---|---|
| `spots` | 43 | 39 | 91% | 0.94 |
| `markers` | 17 | 13 | 76% | 0.87 |
| `none` | 13 | 0 | 0% | 0.00 |

**By how the edges were set (marker mode)**

| Value | Elements | Hits | Hit rate | Median jaccard |
|---|---|---|---|---|
| `core/core` | 1 | 1 | 100% | 0.65 |
| `core/gc` | 2 | 2 | 100% | 0.87 |
| `dr/dr` | 8 | 8 | 100% | 0.99 |
| `gc/gc` | 2 | 2 | 100% | 0.83 |
| `gc/core` | 2 | 0 | 0% | 0.33 |
| `trna/core` | 1 | 0 | 0% | 0.39 |
| `trna/gc` | 1 | 0 | 0% | 0.15 |

**By assembly level**

| Value | Elements | Hits | Hit rate | Median jaccard |
|---|---|---|---|---|
| `Contig` | 2 | 2 | 100% | 0.89 |
| `Complete Genome` | 64 | 47 | 73% | 0.85 |
| `Chromosome` | 6 | 3 | 50% | 0.44 |
| `Scaffold` | 1 | 0 | 0% | 0.15 |

**By element type**

| Value | Elements | Hits | Hit rate | Median jaccard |
|---|---|---|---|---|
| `ICE` | 70 | 50 | 71% | 0.87 |
| `IME` | 3 | 2 | 67% | 0.53 |

Element size still dominates: elements of 50-100 kb are found almost always, and those
under 20 kb usually are not, because a small element tends to sit inside a larger region.
The edge method is the other strong predictor - when both edges come from a direct-repeat
pair the delineation is essentially exact.

### Why the 22 non-hits fail

| Diagnosis | n | Meaning |
|---|---|---|
| `filtered_out` | 8 | delineated (jaccard 0.74-0.98) but dropped for lack of a mobility marker |
| `not_detected` | 8 | no region overlaps it |
| `partial_overlap` | 3 | only a fragment of the element was called |
| `merged` | 1 | the element sits inside a region that is far too large |
| `split` | 1 | two or three regions cover it, none reciprocally >= 50% |
| `contains_partial_record` | 1 | ICEberg's record is a fragment; not scorable on boundaries |

Where they concentrate matters more than the totals. **8 are the *Mesorhizobium* symbiosis
islands** and **7 are Mollicute ICEs**; outside those two genera the tool misses only
ICEPae1161, HHGI1, ICEPm1, ICEPciChn180, IME_SsalL25_oriT, pSE211 and the unscorable Tn6194.
So 15 of 22 non-hits are two taxon-specific problems, not a general weakness.

The two causes are sharply separated:

- ***Mesorhizobium* fails on delineation.** The pieces are detected but never joined: 3
  `partial_overlap`, 3 `filtered_out`, 2 `not_detected` across the symbiosis islands.
- **The Mollicutes fail on the marker.** Four are delineated to jaccard 0.74-0.98 and then
  dropped; three have no region at all. Their coupling protein and VirB4 ATPase *are* found,
  at 124-216 bits by CONJScan and 84-146 bits by PF02534, but never as a callable system -
  see the two sections below.

`filtered_out` is now the largest single category, which is the useful reading of this run:
recall is limited by the mobility profiles, not by the delineation. `all_regions.tsv` is
where those 8 elements can still be found.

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

Five were identified in the first full run. Three are now resolved.

1. **Tandem elements — fixed.** *B. petrii* went 0/4 to **4/4** (jaccard 0.82, 0.93, 1.00,
   1.00). A spot region holding several module-bearing marker cores is cut at its
   integration sites: an internal tRNA with an integrase nearby, and copies of the
   attachment site found from such a tRNA. See the case study below.
2. **AICEs — fixed for SLP1, still open for pSE211.** SLP1 went from no overlapping region
   at all to a **hit at jaccard 0.99**, with both edges from its att pair on
   tRNA-Tyr(gta). Three changes were needed together: marker mode seeds on a translocase
   (otherwise an AICE has no marker to cluster on), the TraB rule accepts an att pair on a
   tRNA in place of a recombinase, and `--min-evidence` is waived for a lone translocase.
   pSE211 is still filtered out: its 726 aa TraB scores 17.4 bits, below Pfam's gathering
   threshold of 24 and below our floor of 20, and lowering that floor would admit ~51
   in-region proteins across 11 species in hosts with no TraB at all.
3. **Mollicute ICEs - annotation fixed, thresholds now the blocker.** All 7 are delineated
   (7/7 hits in `all_regions`) and 6 of 7 are filtered out. With translation table 4 their
   TraE proteins are full length and consistent across copies; they score 17-19 bits at
   448-927 aa, under our score floor and over our length cap. See below.
4. **Giant multipartite symbiosis islands — unchanged, and now the largest single cause.**
   *Mesorhizobium* is still 0/8, which is 8 of the 18 non-hits. α, β and γ are **not**
   contiguous pieces of one island: they sit megabases apart (γ at 2.4 Mb, β at 2.7 Mb,
   α at 5.7 Mb), so neither merging nor splitting addresses them. The α pieces
   (419–528 kb) *are* detected — five consecutive regions tile ICEMcSym1192 and union to
   **jaccard 0.98**, with the T4SS and relaxase in the leftmost fragments — but the gaps
   between them are 3–13 genes that PPanGGOLiN calls **persistent**, which is far over
   `--merge-gap 3`, so they are never joined and no single fragment carries enough
   evidence. Those genes are "persistent" only because every comparator is also a symbiont
   carrying nod/nif homologues. Joining them needs a merge rule that can cross a
   persistent-gene gap without re-gluing the tandem arrays the splitter just separated.
5. **Comparator choice inflates RGPs — much improved.** *S. putrefaciens* produced a single
   1.59 Mb RGP containing the 111 kb ICESpuPO1 (jaccard 0.07); after splitting and
   att-trimming the same element is a hit at 0.96.

### The genetic code, and what it revealed

Mollicutes use **genetic code 4** (UGA = Trp, not a stop) and prodigal, pyrodigal and
PPanGGOLiN all default to table 11, so every in-frame UGA truncates a gene. ICE-detector now
chooses the code per genome from coding density (`pick_translation_table.py`): table 11
first, and only if the density is under 0.80 is table 4 tried and kept when it is denser. No
taxonomy is involved.

Across the 262 benchmark genomes exactly **9 fall below the threshold, and all 9 switch to
table 4** (66-73% → 84-91% coding density). All 9 are in the two Mollicute groups, 7/7 and
2/2 of their genomes, so the majority vote never has to break a disagreement and the other
253 genomes are untouched. On *M. agalactiae*: 1,728 genes of median 101 aa at 68.7% density
becomes 831 genes of median 301 aa at 88.9%.

The annotation is plainly better. In *M. agalactiae* each of the three ICEA copies now holds
the same 22-24 genes, including **three identical 928 aa proteins that hit PF01580, one per
copy** - the real TraE, where table 11 gave three 52 aa fragments. But that protein scores
**17.0 bits**, under `--translocase-min-score 20`, and is above `--translocase-max-len 900`,
so all three elements are now missed with no region at all rather than one spurious partial.
In *M. hominis* the same thing costs three hits that table 11 had scored, as described in the
headline.

### The right profile for a Mollicute ICE

The 16 PF01580 hits across the two Mollicute groups fall into tidy size classes that repeat
across strains - 448 aa at 17.2 bits, 663-673 aa at 18.7-18.9, 927-928 aa at 16.5-18.0 - and
none of them carries FtsK_alpha (PF17854) or FtsK_gamma (PF09397) even at E <= 10, so none is
chromosomal FtsK. But none is a translocase either: each matches only **15-32% of the PF01580
model, always the same N-terminal window** (model positions ~17-80 of 221), which is a
Walker-A-sized sliver shared by many P-loop ATPases rather than an FtsK/SpoIIIE ATPase
domain.

The literature agrees. The minimal Mycoplasma ICE backbone is CDS1, CDS5, CDS17 and CDS22,
where **CDS5 is a TraG/VirD4 coupling protein**, **CDS17 a TraE/VirB4 ATPase**, and CDS22 the
DDE transposase that excises and integrates the element; FtsK/SpoIIIE plays no part. These
elements are minimal, divergent T4SS systems, not AICE-style dsDNA translocase systems, and
our translocase marker was never going to describe them.

Searching with the matching profile settles it. **PF02534 (`T4SS-DNA_transf`, the VirD4/TraG
coupling protein) hits one 468 aa protein inside the elements at Pfam's own gathering
threshold, with scores of 84-146 bits** rather than 17:

| Element | CDS5 hit | Score |
|---|---|---|
| ICEA(5632)-I/II/III | one per copy, 468 aa | 136.9 bits each (E = 4e-41) |
| ICEHo35-I | 468 aa | 145.8 bits |
| ICEHo4235-II | 468 aa | 144.5 bits |
| ICEHo4235-I | 468 aa | 84.0 bits (+ a second at 39.4) |
| ICEHo35-II | none | - |

That is 6 of the 7 Mollicute elements, at 5-8x the score of the spurious translocase hits,
from a profile the tool does not currently search. PF03135 (`CagE_TrbE_VirB`, VirB4) finds
nothing at its threshold, so CDS17 is too divergent for Pfam's VirB4 model.

Why MacSyFinder does not already supply this is the point: VirD4/T4CP is a CONJScan
component, but CONJScan calls a *system*, and a minimal Mollicute ICE does not reach the
quorum its models require, so nothing is reported. In *M. agalactiae* PF02534 hits once
outside the three ICEs, at 44.8 bits.

### Counting unplaced CONJScan hits: tried and reverted

CONJScan writes every per-protein hit to `hmmer_results/*.res_hmm_extract`, so the
components it finds but cannot place in a system are already available at no extra cost.
Treating a coupling protein or VirB4 ATPase found there as a weak mobility marker - accepted
only alongside a recombinase, DDE transposase or direct-repeat pair - was implemented and
measured on the two Mollicute groups, then removed. What the measurement showed:

- **As evidence on an existing region it worked**: *M. hominis* went 0/4 to 2/4, both hits on
  PPanGGOLiN spot regions with boundaries untouched (jaccard 0.74 and 0.98).
- **As a marker-mode seed it did not.** All three *M. agalactiae* ICEA cores were seeded in
  the right place, but none was delineated: two were extended to a 24 bp and a 15 bp repeat
  found within the `--max-extend` window of 250 kb, giving regions of 138 kb and 204 kb
  against a 27 kb truth, and the third found no repeat, stayed at its 8 kb core and fell
  under `--min-orfs`. Across both groups the seed produced six candidate regions of 109-244
  kb (14-30% of a chromosome) and no hits at all.
- Over-extension also defeats the deduplication in `combine_modes.py`, which keeps a marker
  candidate when less than `--min-overlap` of *it* lies in a spot candidate. Two *M. hominis*
  elements were reported twice, once at 30-41 kb and once as a 145-244 kb region.

The feature was removed rather than halved because the evidence half had only been measured
on 2 of 49 groups, while 896 unplaced hits exist across the 263 benchmark genomes, 780 of
them in genomes where a system *was* called elsewhere. The cost is the 7 Mollicute elements,
now a documented limitation. The real obstacle is delineation, not detection: see the
direct-repeat window above.

### A bug the genetic-code work found (fixed)

`detect_conjugation.sh` chose where to get proteins by testing whether `pangenome.h5` exists,
rather than from the run mode. In single-genome mode a `pangenome.h5` left in the output
folder by an earlier, failed PPanGGOLiN run was therefore preferred over the pyrodigal
proteins written by the current run: the gene table and the protein FASTA then disagreed on
829 of 831 gene ids, and every HMM hit was mapped to the wrong coordinates. The source now
follows the mode. Only the *M. agalactiae* run directory was affected; the two scored
single-genome groups had no stale pangenome, so ICEAc (0.98) and the HHGI1 miss stand.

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
