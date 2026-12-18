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

## Pilot result (*Bacillus subtilis*)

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

## Second case (*Bordetella petrii*): adjacent elements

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

## Third case (*Clostridium difficile*): a clean hit and a partial record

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

## Fourth case (*Neisseria mucosa*): a draft assembly

`GCA_000173875.1` is a 67-contig draft assembly — the fragmented-input case.

| Element | Verdict | Jaccard | Δstart | Δend |
|---|---|---|---|---|
| Tn6745 (`ACDX02000001.1:182977..219037`, 36 kb) | hit | 0.992 | +217 bp | −91 bp |

Called `ICE_noOriT` (4/7 evidence: T4SS + MOB relaxase, a 16 bp DR, atypical GC) from spot
mode; marker mode agrees on the right edge to the base and sets its left edge 907 bp inside
(`core`, i.e. no DR/tRNA/GC edge found on that side). Being a draft assembly did not hurt
here: the element sits well inside its contig, so neither edge is a contig border.

## Pilot results so far

| Group | Genomes | Elements | Hits | Run time | Note |
|---|---|---|---|---|---|
| *Bacillus subtilis* | 6 | 1 | 1 | 1.1 min | ICEBs1, jaccard 0.997, Δend 0; marker mode only |
| *Bordetella petrii* | 6 | 4 | 0 | 2.6 min | three tandem ICEs in one 569 kb RGP (all `merged`) |
| *Clostridium difficile* | 7 | 2 | 1 | 1.7 min | Tn5397 jaccard 0.984; Tn6194 record is partial |
| *Neisseria mucosa* | 6 | 1 | 1 | 1.5 min | Tn6745 jaccard 0.992 on a 67-contig draft |
| **Total** | | **8** | **3** | | 7 of 8 elements fully contained in a called region |

Of the five elements without a reciprocal hit, four are the *B. petrii* tandem (contained but
merged) and one is a partial ICEberg record — so far not one element has been missed outright.
