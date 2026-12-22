# ICE-detector

<img src="docs/logo.png" alt="ICE-detector logo" width="200">

A tool to detect ICEs in bacterial genomes using pangenomics and function annotation.
Co-developed by Claude Code and myself.

Delineates **integrative conjugative elements (ICEs)** in complete bacterial
genome assemblies of one species. The same evidence is also used to flag
**integrative mobilizable elements (IMEs)**, decayed ICEs and elements that carry
only an oriT. 

Approach (after Cury et al. 2017 and Ares-Arroyo et al. 2026; see [References](#references)):

1. **PPanGGOLiN** builds a pangenome from all genomes and predicts regions of
   genomic plasticity (RGPs), grouped into *spots* (insertion sites shared across genomes).
2. Neighbouring RGPs on the same contig that are at most `--merge-gap` (3)
   genes apart are merged into one region: an element is often split into
   several RGPs by a gene that is persistent in the pangenome. RGPs are not
   merged across a tRNA/tmRNA gene, which usually marks the integration site of a
   separate element. A merged region keeps the ID of its largest RGP; `rgp_ids`
   lists all parts.
   Region edges are then **extended over mobility genes**: if one of the 3 genes
   (`--extend-gap`) just outside an edge carries a relaxase, a conjugation-system
   gene (MacSyFinder) or a tyrosine/serine integrase, the edge moves outward to
   include it, and the search repeats from the new edge. Such genes are often
   called persistent by PPanGGOLiN when the element is common in the genome set,
   and are then left outside the RGP. Extension stops at a tRNA/tmRNA and at genes
   of another region. All later steps (oriT, GC, DRs, tRNA, FASTA, final table)
   use the extended edges; `rgp_start`/`rgp_end` keep the PPanGGOLiN edges.
   Region edges are then **cut back to a tRNA next to an integrase**: if a
   tRNA/tmRNA lies inside a region, a tyrosine/serine integrase is among the 3
   genes (`--trim-gap`) just inside it, and the part between the tRNA and the
   region end holds no mobility gene, the region is trimmed to start (or end) at
   the gene after the tRNA. The tRNA + integrase pair marks the integration site;
   PPanGGOLiN sometimes lets an RGP run past it into flanking host genes that are
   variable in the genome set (in the test set, adding one genome made an RGP run
   15.6 kb past a tRNA-Arg).
   In `--mode both`, a spot region that covers a **tandem array** of elements is
   then **split at its integration sites** (`split_regions.py`). A pangenome spot
   is one locus, so elements integrated next to each other land in a single
   region: in *Bordetella petrii* one 569 kb RGP covers ICE-GI1, GI2 and GI3 and
   matches none of them. A region qualifies when it holds at least
   `--split-min-cores` (2) marker-mode cores that carry a mobility marker of their
   own, and is cut at an internal tRNA/tmRNA with an integrase within
   `--split-integrase-dist` (10 kb), and at copies of the **attachment site**
   found from such a tRNA (the junction att of tandem elements is shared, so the
   pair search below cannot see it; up to 2 mismatches are allowed). Children are
   `<region>_S1`, `_S2`, ... with `split_from`/`split_by`; one without a mobility
   module of its own then fails the mobility filter and never becomes a candidate.
   A region whose edges are **asymmetric** is finally **trimmed to its att site**
   (`refine_edges.py`): the short repeat at an edge that has an integrase within
   `--refine-integrase-dist` (500 bp) is looked up again inside the region, and
   the far edge is pulled in to that copy. It can only shrink a region, and never
   removes its T4SS or relaxase. In the benchmark this recovered ICE-GI6's
   published start to the base, removing 140,387 bp.

   Each region with at least `--min-orfs` genes (counted after merging) is scored for:
   - a **conjugation system** (T4SS): MacSyFinder + CONJScan, chromosome models
   - a **relaxase** (MOB families, from the same CONJScan run)
   - an **integrase**: tyrosine (Pfam PF00589) or serine (PF00239, PF07508)
     recombinase. hmmsearch runs permissively (`-E 10`) and
     `filter_integrase_hits.py` then applies Pfam's curated **sequence** gathering
     threshold. The **per-domain** threshold that `--cut_ga` also enforces is
     deliberately not applied: it exists to stop a long protein from qualifying by
     summing scattered weak matches, but it also rejects diverged recombinases whose
     match is spread over the profile. SLP1's integrase is one (455 aa, E = 1.9e-09,
     sequence score 27.7 against a sequence GA of 27.1, best domain 24.8 against a
     domain GA of 27.1). Across the 260 benchmark proteomes this admits 69 further
     proteins to 3,582 (+1.9%), median 469 aa and none over 1000 aa, so the
     accumulation artefact the domain test guards against does not appear.
     `--cut_nc` would not help: for all four profiles Pfam's noise cutoff sits
     0.1 bits below the gathering threshold. The raw search is kept under
     `integrase/hmmsearch/raw/`. DDE transposases
     (PF00665) are reported but not counted: IS elements carry them everywhere
     (193 hits in the 5 test genomes vs 58 tyrosine/serine recombinases)
   - an **origin of transfer (oriT)**: nhmmscan with oriT DNA profiles, filtered on
     E-value and on how much of the profile the hit covers
   - **GC content**: against the genome (z-score vs same-length windows) and
     against the 35 kb flanking the region on each side
   - **direct repeats (DRs)**: integration duplicates the attachment site, so an
     integrated element is flanked by two identical copies (attL/attR). Each
     region end is searched 5 kb outward and 5 kb inward for an exact,
     same-strand repeat of ≥ 15 bp that occurs only at these two places in the
     genome. When found, the DR pair gives a refined element boundary
     (`element_start`/`element_end`)
   - a **DNA translocase** (FtsK/SpoIIIE family, Pfam PF01580): the motor of
     actinomycete ICEs (AICEs, e.g. SLP1) and of Mycoplasma/Mollicute ICEs, which
     carry no T4SS, relaxase or oriT at all. Chromosomal FtsK is essential and
     carries PF01580 too, so a protein counts only when it lacks the
     FtsK-specific alpha (PF17854) and gamma (PF09397) domains and is at most 900 aa
     (`--translocase-max-len`; AICE TraB is 700-850 aa). This search runs at its own
     threshold (`detect_translocase.sh`, E <= 1e-3, score >= 20) because the TraE of
     Mollicute ICEs scores 20-22 bits, just below Pfam's gathering threshold of 24;
     such a hit, or a protein under 300 aa, is reported as **degenerate**
     (`dTraB`/`dTraE` in `mobility_genes`): the domain is there but the protein is
     too short or too diverged to be an intact motor. Outside a Mollicute-like host
     the translocase counts only in a region that also shows it is integrated: a
     Tyr/Ser recombinase, **or** an att pair overlapping a tRNA (`trna_dr_overlap`),
     which is the product of site-specific integration rather than a proxy for it.
     SLP1 shows why: its 455 aa Tyr recombinase clears PF00589's sequence gathering
     threshold (27.7 vs 27.1) but not the per-domain one (24.8), and `--cut_ga`
     requires both, so no integrase is reported for the region; the 94 bp repeat on
     tRNA-Tyr(gta) is what remains to show the element is integrated.
     Marker mode also **seeds** on a translocase (see below), which is the only way
     an AICE or Mollicute ICE can be found at all when it is present in every genome
   - a **tRNA/tmRNA at a region end**: many ICEs integrate into the 3' end of a
     tRNA or tmRNA gene. tRNAs are predicted with ARAGORN (pyaragorn); a region
     counts when a tRNA lies within 1 kb (`--trna-dist`) of either end, or
     overlaps one of the DR copies
3. Evidence is combined into a table with a category (following Ares-Arroyo et
   al. 2026) and an evidence count:

   | Category | oriT | Relaxase | Conjugation system |
   |---|---|---|---|
   | `ICE` | yes | yes | complete (CONJScan T4SS model) |
   | `dICE` (decayed ICE) | yes | yes | decayed (CONJScan dCONJ model) |
   | `IME` | yes | yes | none |
   | `iOriT` | yes | no | none |
   | `ICE_noOriT` | not found | yes | complete |
   | `dICE_noOriT` | not found | yes | decayed |
   | `IME_noOriT` | not found | yes | none |
   | `other` | any other combination (e.g. conjugation system without relaxase, or a DNA translocase on its own: AICEs and Mollicute ICEs have no relaxase/T4SS/oriT); see `mobility_genes` | | |
   | `none` | no | no | none |

   The `_noOriT` categories exist because the oriT profiles only cover known oriT
   families: many real ICEs and IMEs will have an oriT that is not detected.

All contigs are analysed, so elements on secondary chromosomes, megaplasmids or
other contigs are found too. A region that covers (almost) a whole contig is a
plasmid, not an integrated element, and is not reported; plasmids as such are
out of scope (identify them separately, e.g. with geNomad). See
[Input genomes](#input-genomes).

## Installation

```bash
conda config --set channel_priority strict   # recommended
conda env create -f environment.yml          # add --solver libmamba if solving is slow
conda activate ICE-detector
```

`environment.yml` pins only the tools the pipeline calls (PPanGGOLiN, MacSyFinder,
HMMER, pyaragorn, Biopython, numpy, pandas) and solves on macOS and Linux.
`envs/ICE-detector.osx-arm64.lock.yml` is the full export of the tested macOS
(arm64) environment, with every package version, for exact reproduction on that platform.

Download the reference data once (stored in `db/`, not tracked by git; see `db/README.md`):

```bash
msf_data install CONJScan==2.1.0 -t db/macsy_models
python scripts/download_orit_hmms.py -o db/orit
python scripts/download_pfam_hmms.py -o db/pfam
```

## Usage

Input: a folder with one FASTA per **complete** genome (≥ 5 genomes of the same
species). See [Input genomes](#input-genomes).

```bash
python scripts/run_all.py data/test -o results/test --cpu 8
```

The final result is `results/test/combined/ice_candidates.tsv` (see [Output](#output)).

| Option | Default | Meaning |
|---|---|---|
| `--mode` | `both` | `spots`, `markers` or `both` (spots first, markers adds what spot mode cannot see); see [Marker mode](#marker-mode-conserved-elements) |
| `--density-threshold` | 0.80 | coding density below which the fallback genetic code is tried; see [Genetic code](#genetic-code) |
| `--fallback-table` | 4 | genetic code tried when the density is low (4 = Mollicute) |
| `--translation-table` | auto | force one genetic code and skip the density check |
| `--no-pangenome` | off | single-genome mode: annotate with pyrodigal instead of running PPanGGOLiN, marker mode only. Selected automatically for a one-genome input; see [Single-genome mode](#single-genome-mode) |
| `--seed-gap` | 30 | markers: cluster mobility genes at most this many genes apart |
| `--min-markers` | 2 | markers: minimum distinct marker types (conj, relaxase, integrase, oriT; a relaxase or a translocase is enough on its own) |
| `--max-extend` | 250000 | markers: maximum bp searched outward from each core edge |
| `--min-orfs` | 10 | keep only regions with at least this many genes (after merging) |
| `--merge-gap` | 3 | merge neighbouring RGPs at most this many genes apart; 0 = no merging |
| `--extend-gap` | 3 | extend region edges over a relaxase / conjugation / integrase gene at most this many genes outside the edge; 0 = off |
| `--trim-gap` | 3 | cut a region back to an inner tRNA/tmRNA that has a Tyr/Ser integrase at most this many genes inside it; 0 = off |
| `--max-contig-frac` | 0.9 | drop regions that cover at least this fraction of their contig (whole plasmids) |
| `--min-evidence` | 2 | minimum evidence count (of 8) for `ice_candidates.tsv`; waived for a lone oriT or translocase, or a relaxase with a (decayed) conjugation system |
| `--orit-min-cov` | 0.7 | an oriT hit must cover this fraction of its HMM profile |
| `--orit-max-evalue` | 0.01 | maximum E-value of an oriT hit |
| `--gc-flank` | 35000 | bp up- and downstream used for flank GC |
| `--gc-z` | 2 | \|GC z-score\| at or above which GC counts as atypical |
| `--dr-outside`, `--dr-inside` | 5000, 5000 | bp searched for DRs outside / inside each region end |
| `--dr-min-len` | 15 | minimum DR length (as in Ares-Arroyo et al. 2026) |
| `--dr-max-copies` | 2 | max genome-wide copies of a DR (versions trimmed by ≤ 2 bp per end may have one more) |
| `--trna-dist` | 1000 | bp between a tRNA/tmRNA and a region end |
| `--linear` | off | treat contigs as linear (default: circular) |
| `--skip-ppanggolin`, `--skip-macsyfinder`, `--skip-nhmmscan`, `--skip-hmmsearch` | off | reuse earlier tool output (e.g. to change only the filters) |

## Marker mode (conserved elements)

Spot mode misses elements that are present in all (or nearly all) genomes of
the set: PPanGGOLiN calls their genes persistent, so they form no RGP or spot.
Marker mode (part of the default `--mode both`; alone with `--mode markers`)
starts from the mobility genes instead (`scripts/find_marker_regions.py`):

1. **Selection.** Mobility genes are collected per contig: conjugation-system
   genes (`conj`), relaxases, Tyr/Ser integrases, oriT hits and FtsK/SpoIIIE
   translocases (same filters as spot mode). Genes at most `--seed-gap` (30) genes
   apart are clustered. A cluster is kept if it has a relaxase (enough on its own:
   phages do not carry MOB relaxases), a **translocase** (enough on its own: an AICE
   or Mollicute ICE has no other marker to pair it with, so requiring a second type
   would leave it with no seed at all), or at least `--min-markers` (2) different
   types including a conjugation gene or an oriT. Conjugation genes alone can be a
   secretion system (e.g. a VirB-type T4SS), and clusters of integrases only are
   mostly prophages. A translocase next to a conjugation gene is the one exception:
   there it neither qualifies the cluster nor counts toward `--min-markers`, since an
   FtsK-family protein beside a secretion system is usually the host's own
   segregation machinery. Translocase seeding is therefore strictly additive — it can
   only add clusters that no other marker type could have seeded. The **core** runs
   from the first to the last mobility gene: the smallest the element can be.
2. **Delineation**, outward from the core, at most `--max-extend` (250 kb) per
   side and never into a neighbouring candidate. Each edge records its method
   (`boundary_left`, `boundary_right`):
   - `dr`: a direct-repeat pair (attL/attR) around the core, unique in the
     genome, ≥ 20 bp (≥ 15 bp if a copy lies on a tRNA) and ≤ 500 bp. A copy
     must lie on a tRNA or within 5 kb of an integrase in the core: in 250 kb
     windows, unsupported pairs were chance or paralog matches. Sets both edges.
   - `trna`: a Tyr/Ser integrase at a core edge with a tRNA/tmRNA at most
     `--trna-dist` (1 kb) beyond it; the edge is the tRNA end.
   - `gc`: if the core's GC differs from the host (|z| ≥ 1), the edge moves out
     in 1 kb bins while the GC keeps deviating in the same direction
     (maximum-scoring extension with an X-drop stop, so it does not jump over
     host DNA to the next island).
   - `core`: none of the above; low confidence, the element is likely larger.
   `boundary_at_limit` flags an edge that stopped at the 250 kb limit.
3. All evidence steps and the final table are the same as in spot mode. Output
   is in `<outdir>/markers/`, with the same layout as `<outdir>/spots/`; extra columns: `core_start`,
   `core_end`, `marker_types`, `n_markers`, `boundary_left/right`,
   `boundary_at_limit`, `n_genomes_with_element` (genomes with a marker
   candidate sharing ≥ 50% of the core's gene families) and
   `spot_region_overlap` (spot-mode regions it overlaps; `--mode both`).

With the default `--mode both`, spot mode runs first and marker mode adds the
elements it cannot see; `combined/` merges both (see [Output](#output)). Marker
mode reuses all tool searches, so it adds well under a minute to a run.

On the 7 test genomes, marker mode finds 14 of the 17 spot candidates. The 3
others are conjugation systems without a relaxase (`other`, T4SS only). All 16
DR edges match spot mode exactly, tRNA edges are within 240 bp and GC edges
within 4.5 kb. It finds no additional
elements: the only conserved conjugation system in the set is a type-T T4SS
without a relaxase.

## Input genomes

1. **Input FASTA files are only read**, never modified, renamed, moved or copied.
   All steps read them directly.
2. **All contigs of each genome are analysed**: chromosomes, plasmids and any
   other contigs. `<outdir>/input_contigs.tsv` lists every contig with its length,
   its rank by size within the genome (1 = largest) and its fraction of the assembly.
3. **Whole plasmids are not reported.** An ICE or IME is integrated into a host
   replicon, so it has host DNA on both sides. A region that PPanGGOLiN marks as
   the whole contig, or that covers at least `--max-contig-frac` (90%) of its
   contig, is a plasmid (or another free replicon) and is dropped. Dropped regions
   are listed in `<mode>/regions/excluded_plasmid_regions.tsv`. A region *within* a
   plasmid (an insertion in a plasmid backbone that is shared between genomes)
   is still reported; `contig` and `contig_length` show where it lies.
4. **Contig names must be unique across all genomes** (PPanGGOLiN needs this).
   The run stops with a list of the duplicates otherwise. NCBI accessions are
   always unique; for other assemblies (e.g. `contig_2` in several genomes),
   rename the contigs in the input first, e.g. by prefixing the genome name.
5. **Complete genomes work best.** Draft assemblies are accepted, but an element
   can then be split over contigs; `contig_border` flags regions that touch a
   contig end. A warning is written to `logs/make_fasta_list.log` when the
   largest contig is less than 50% of the assembly.
6. Genome name = file name without extension. Contigs are treated as circular
   unless `--linear` is given.
7. GC is compared to the **largest contig** of the genome (the chromosome, in a
   complete assembly; `genome_gc`, `gc_zscore`), because plasmids often have a
   different GC content. DR uniqueness is counted over all contigs.
8. MacSyFinder runs **per contig**, so a conjugation system never spans two contigs.

## Output

**The final result is `<outdir>/combined/`:**

- `ice_candidates.tsv`: every spot-mode candidate, plus the marker-mode
  candidates that spot mode did not find (less than 50% of their length overlaps
  spot candidates). Column `source` = `spots` / `markers`. Spot candidates that
  marker mode also delineated carry its edges as a second opinion
  (`marker_region`, `marker_start`, `marker_end`, `marker_boundary_left`,
  `marker_boundary_right`); a large difference is worth a look.
- `mode_comparison.tsv`: each spot candidate next to the overlapping marker region,
  with the edge difference in bp (`diff_left`, `diff_right`)
- `ice_fasta/`: genomic sequence of each candidate
- `versions.txt`: tool versions, seeds and settings of every step

A candidate has at least one mobility marker (T4SS, relaxase, oriT or
translocase) **and** evidence count ≥ `--min-evidence`: ICE, dICE, IME and iOriT
candidates, plus `other` combinations.

The evidence threshold is **waived** when the mobility marker is specific enough to
stand on its own — an oriT, a translocase (degenerate TraE included), or a relaxase
together with a conjugation system, decayed (`dCONJ`) or complete. A bare relaxase or
a bare T4SS still needs a second evidence type: both are common in regions that are
not elements (in the benchmark, a relaxase in 20% of all regions and a T4SS in 15%),
whereas a conjugation gene with no integrase, no tRNA, no direct repeat and ordinary
GC is more often host or plasmid machinery than an integrated element. The waiver
recovers three validated elements (ICE-DQ, ICEHo35-II, ICEHo4235-II) and adds about
one candidate per five genomes; see `docs/benchmark.md`.

Per mode, `<outdir>/spots/` and `<outdir>/markers/` have the same layout:
`final/` (`ice_candidates.tsv`, `all_regions.tsv` = every region with all
evidence columns, `ice_fasta/`), `regions/` (regions, their genes, per-region
FASTA, `excluded_plasmid_regions.tsv`) and one folder per evidence step
(`conjugation/`, `integrase/`, `orit/`, `gc/`, `dr/`, `trna/`), plus `logs/`.

Shared by both modes, at the top of `<outdir>`: `ppanggolin/`, and the
genome-wide searches `conjugation/` (proteins, MacSyFinder), `integrase/`
(hmmsearch), `orit/` (nhmmscan) and `trna/` (`trnas.tsv`: every predicted
tRNA/tmRNA), each with its own `versions.txt`; `input_contigs.tsv` (see
[Input genomes](#input-genomes)) and `genomes.fasta.list` (the PPanGGOLiN
input; it points to the input files).

Key columns (all candidate tables):

| Column | Meaning |
|---|---|
| `genome`, `contig`, `contig_length`, `start`, `end`, `length`, `n_orfs` | location of the region |
| `spot_id`, `spot_n_genomes` | PPanGGOLiN spot, and how many genomes have a region in it (spot labels change between runs; compare runs on `region_id`). Merged regions list all their spots (`spot_3;spot_7`) and give the largest genome count |
| `rgp_ids`, `n_merged` | PPanGGOLiN RGPs merged into this region (`;`-joined, genomic order) and how many |
| `rgp_start`, `rgp_end` | region edges as PPanGGOLiN made them (before merging/extension changed `start`/`end`) |
| `extended_left`, `extended_right`, `extended_by` | genes added at each edge by extension, and the mobility genes that triggered it (e.g. `MOBQ`, `Tyr`, `T4SS`) |
| `trimmed_left`, `trimmed_right` | genes removed at each edge by trimming to a tRNA next to an integrase |
| `category` | `ICE`, `dICE`, `IME`, `iOriT`, `ICE_noOriT`, `dICE_noOriT`, `IME_noOriT`, `other`, `none` (see table above) |
| `mobility_genes` | what was found, joined by `+`: `T4SS`, `dCONJ`, `MOB` (relaxase), `oriT`; e.g. `T4SS+MOB` = ICE without a detected oriT |
| `evidence_count` | number of: `t4ss`, `relaxase`, `orit`, `integrase`, `trna`, `gc_atypical`, `dr` |
| `element_start`, `element_end` | outer edges of the DR pair (refined boundaries), if a DR was found |
| `dr_length`, `dr_seq`, `dr_left_offset`, `dr_right_offset` | the DR, and how far each copy lies from the region end (negative = outside the region) |
| `conj_systems` | e.g. `T4SS_typeG:…(21/21)`: system genes inside the region / total |
| `relaxase_types`, `orit_profiles` | MOB families; oriT profiles hit (best E-value) |
| `integrase_types`, `n_integrases`, `integrase_end_dist` | `Tyr` / `Ser` recombinases in the region, how many, and bp from the closest one to a region end |
| `dde_transposase` | DDE transposase (Pfam rve) in the region; information only, not evidence |
| `trna_name`, `trna_end`, `trna_dist`, `trna_dr_overlap` | nearest tRNA/tmRNA (e.g. `tRNA-Gly(gcc)`), which end (`left`/`right`), distance in bp, and whether it overlaps a DR copy |
| `region_gc`, `genome_gc`, `gc_diff`, `gc_zscore` | GC vs the largest contig of the genome (host background) |
| `flank_up_gc`, `flank_down_gc`, `flank_gc`, `gc_diff_flank` | GC vs the flanking DNA |
| `source` | (combined) `spots` or `markers` |
| `core_start`, `core_end`, `marker_types`, `n_markers` | (markers) first to last mobility gene, and which types |
| `boundary_left`, `boundary_right`, `boundary_at_limit` | (markers) how each edge was set: `dr`, `trna`, `gc`, `core`; edge stopped at `--max-extend` |
| `n_genomes_with_element`, `spot_region_overlap` | (markers) genomes with this element; spot regions it overlaps |

## Tests

```bash
pytest           # fast unit tests (< 1 s), no external tools needed
pytest -m slow   # full pipeline on data/test (~2 min), then 10 checks on that run
```

- **Benchmark tests** (`tests/test_benchmark.py`) cover the scoring rules of
  `scripts/benchmark/` on synthetic coordinates (hit rule, split/merged diagnosis, contig
  resolution); no genomes needed. See `docs/benchmark.md`.
- **Unit tests** (`tests/test_units.py`) cover each step on small inputs,
  including marker mode on a synthetic genome where the true element edges are
  known: edges from the att pair, from tRNA + GC when there is no att pair, the
  core fallback, and the selection rule.
- **Pipeline tests** (`tests/test_pipeline.py`) run the default pipeline once and check:
  - spot and marker candidates against `tests/expected/test_candidates.tsv` and
    `tests/expected/test_marker_candidates.tsv` (marker mode: including edges and
    how they were set)
  - input FASTA files unchanged (checksums); every contig listed with its true
    length; the barcode05 plasmid in no region
  - marker mode finds every spot candidate with a relaxase, and no T4SS-only one
  - DR edges found independently by both modes agree to the bp
  - `combined/` follows the 50% overlap rule
  - every candidate FASTA equals the input genome cut at its coordinates
  - every output folder has a `versions.txt`

  Rule checks fail when they have nothing to check, so they cannot pass
  vacuously. Each check was verified to fail on a run with a matching planted
  defect.

The expected files change only when results change on purpose; never edit them
to make a test pass.

## Benchmark

`docs/benchmark.md` describes the benchmark against 73 experimentally validated ICEs/IMEs
from ICEberg 3.0 (`data/benchmark/`, not in git): one ICE-detector run per species group,
scored on reciprocal overlap with the published coordinates and on how far the boundaries
differ. Sensitivity and boundary accuracy only -- the comparator genomes are not verified
negatives, so no precision is computed.

Result over 49 species groups (73 scored elements):

| | |
|---|---|
| Reciprocal hit (>= 50% both ways) | **52/73 (71%)** |
| Found at all (>= 10% or >= 1 kb overlap) | 60/73 (82%) |
| Median \|Δstart\| / \|Δend\| of hits | **309 bp / 316 bp** |
| Best by element size | 50-100 kb: 19/22 (86%); > 100 kb: 17/23 (74%); < 20 kb: 4/9 |
| Best boundary signal | both edges from a direct repeat: median jaccard 1.00 |
| Spot-mode calls | 42/46 (91%) hit; marker-mode calls 13/18 (72%) |

Of the 21 non-hits, 8 are the *Mesorhizobium* symbiosis islands and 6 are Mollicute ICEs;
outside those two genera the tool misses 7 elements. The known
weaknesses are listed in [Limitations](#limitations) and analysed in `docs/benchmark.md`.

```bash
python scripts/benchmark/make_ground_truth.py
python scripts/benchmark/make_groups.py
python scripts/benchmark/run_species.py 1423_Bacillus_subtilis --cpu 8
python scripts/benchmark/score_species.py 1423_Bacillus_subtilis
```

## Genetic code

Prodigal, pyrodigal and PPanGGOLiN all default to translation table 11. That is right for
most bacteria and wrong for Mollicutes and a few other lineages, which read UGA as tryptophan
rather than as a stop: annotating those with table 11 truncates a gene at every in-frame UGA,
and half-length proteins fall below the HMM thresholds this tool depends on, so mobility
genes are missed or called degenerate.

ICE-detector picks the code per genome, from coding density alone, before anything is
annotated (`pick_translation_table.py`, written to `annotation/translation_table.tsv`):

1. measure coding density with table 11;
2. if it is at least `--density-threshold` (0.80), keep table 11 and stop;
3. otherwise measure again with `--fallback-table` (4) and keep whichever is denser.

A correctly annotated bacterial genome is ~85-90% coding, and one annotated with the wrong
code falls well below that. On *Mycoplasma agalactiae* table 11 gives 1,728 genes of median
101 aa at 68.7% density, against 831 genes of median 301 aa at 88.9% with table 4. A genome
that is merely unusual - draft, repeat-rich - also fails the threshold, but then table 4 does
not improve it either and table 11 is kept, so nothing is lost but the time of one extra
pyrodigal training.

No taxonomy is consulted, so the tool behaves the same way whatever organism it is given.
PPanGGOLiN annotates a whole run with a single table, so when genomes in one run disagree the
majority wins and the run logs a warning; genomes of different genetic codes do not belong in
one pangenome in the first place.

## Single-genome mode

`ppanggolin all` cannot build a pangenome from one genome: there are 0 RGPs and 0 spots, and
the run dies drawing an empty spot dendrogram (`ValueError: empty distance matrix`) before
`table/` is written, so nothing downstream gets gene coordinates. With two genomes it gets
further and dies in partitioning instead (`The gene family has not been associated to a
partition`).

Marker mode does not need a pangenome — it starts from the mobility genes themselves — only
PPanGGOLiN's *output*. With `--no-pangenome` (automatic when the input holds a single
genome) `annotate_genomes.py` runs **pyrodigal**, the same gene caller PPanGGOLiN uses and
already a dependency, and writes what the pipeline reads:

- `ppanggolin/table/<genome>.tsv` in PPanGGOLiN's columns — coordinates and strand for
  `find_marker_regions.py`, the `RGP` column (empty) for `summarize_conjugation.py`, and
  `family`, which marker mode uses only to count in how many genomes an element occurs
  (one, here). Every gene is its own family and every partition is `cloud`: with one genome
  there is no frequency across genomes to estimate, so no partition claim would be
  meaningful, and nothing in marker mode branches on it.
- the protein FASTAs in MacSyFinder's `by_contig` layout, so `detect_conjugation.sh` skips
  extracting genes from `pangenome.h5`
- empty `spots.tsv` and `regions_of_genomic_plasticity.tsv`, which `build_table.py` reads
  unconditionally

Spot mode is not available this way, and `--mode` is forced to `markers`. On the two
benchmark species that have no comparator genome, this recovers ICEAc in
*A. caulinodans* at jaccard 0.98 (6/8 evidence); HHGI1 in *H. hepaticus* is still missed,
because its only marker is a single integrase and integrase-only clusters are rejected as
probable prophages.

## Limitations

- Whole plasmids are recognised only by region coverage (`--max-contig-frac`).
  A plasmid that shares a few persistent genes with other genomes may form a
  region that covers less than 90% of it, and is then reported like an
  integrated element (check `contig` / `contig_length`). Conversely, an ICE that
  makes up ≥ 90% of a small contig (e.g. a draft-assembly fragment) is dropped.
- Draft assemblies: elements split over contigs are reported as separate,
  partial regions.
- Region boundaries come from PPanGGOLiN, refined only when a DR pair is found.
  Neighbouring RGPs are merged by gene distance only, so two separate elements
  that sit within `--merge-gap` genes of each other, with no tRNA between them,
  also end up in one region (check `rgp_ids`).
- **Mollicute ICEs are looked for with the wrong marker.** All 7 in the benchmark are
  delineated correctly and then filtered out for want of evidence. They carry no
  FtsK/SpoIIIE translocase: the minimal Mycoplasma ICE backbone is CDS1, CDS5 (a TraG/VirD4
  coupling protein), CDS17 (a TraE/VirB4 ATPase) and CDS22 (a DDE transposase). The PF01580
  hits the tool does find in them match only 15-32% of the model at 16-22 bits and are
  spurious, while PF02534 (`T4SS-DNA_transf`, the coupling protein) hits one 468 aa protein
  inside 6 of the 7 elements at 84-146 bits - a profile the tool does not yet search.
  MacSyFinder does not supply it because CONJScan calls whole systems and a minimal,
  divergent Mollicute T4SS never reaches its quorum.
- **The genetic code is chosen from coding density** (see [Genetic code](#genetic-code)). Mollicutes use
  Mollicutes use translation table 4 (UGA = Trp), and pyrodigal and PPanGGOLiN default to 11, so
  every UGA truncates a gene. On *M. agalactiae* that gives 1,728 genes of median 101 aa at
  68.7% coding density, against 831 of median 301 aa at 88.9% with table 4 — the proteome is
  split roughly in half. This is why its three ICEA elements are missed: their TraE
  translocases are found, one per element, but each is a 52 aa fragment, so the marker core
  is a single gene and falls under `--min-orfs`. Coding density picks the right table without
  any taxonomy, so annotating with both and keeping the denser result would fix it.
- **AICEs: SLP1 is recovered, pSE211 is not.** Actinomycete ICEs transfer
  Actinomycete ICEs transfer double-stranded DNA with an FtsK/SpoIIIE translocase (TraB)
  instead of a T4SS + relaxase. SLP1 is now a hit at jaccard 0.99, which took three things
  together: marker mode seeding on a translocase, the TraB rule accepting an att pair on a
  tRNA in place of a recombinase, and `--min-evidence` waived for a lone translocase.
  pSE211 is still filtered out — its 726 aa TraB scores 17.4 bits, below both Pfam's
  gathering threshold (24) and our floor (20), and lowering that floor would admit ~51
  further in-region proteins across 11 species in hosts with no TraB at all.
- **The mobility filter loses well-delineated elements.** Seven benchmark elements were
  delineated at jaccard 0.53-0.97 and kept out of `ice_candidates.tsv`; three of them
  (ICE-DQ, ICEHo35-II, ICEHo4235-II) are recovered by the `--min-evidence` waiver above,
  and the remaining four carry no recognised T4SS, relaxase, oriT or translocase at all
  (`category = none`). With boundary errors largely fixed, this is the second-largest
  cause of lost hits after outright non-detection. Recall is limited by the profiles, not
  by the delineation; `all_regions.tsv` is where such elements can still be found.
- **Elements under ~20 kb are usually swallowed** by the larger region they sit in
  (benchmark: 3 of 9 hit, against 18 of 20 for 50-100 kb elements). Splitting and att-trimming
  help only where an integration site or an att copy is detectable inside the region.
- **Tandem elements are split, but only on evidence.** Where several ICEs sit next to each
  other they used to be reported as one region: the three tandem ICEs of *Bordetella petrii*
  (ICE-GI1/GI2/GI3, 1,083,989–1,595,651, GI2 and GI3 abutting within 18 bp) all landed in a
  single 569 kb RGP, fully contained but with no boundary right. A region holding two or
  more module-bearing marker cores is now cut at internal integration sites, and all four
  *B. petrii* ICEs are hits (jaccard 0.82–1.00). The cut needs a tRNA with a nearby
  integrase, or an att copy found from one, so an array whose junctions carry neither is
  still reported as one region — and a region with only one module-bearing core is never
  split. See `docs/benchmark.md`.
- Marker mode does not report conjugation systems without a relaxase, and
  without a relaxase it needs two marker types (see above); spot mode still
  reports such regions. A relaxase-only core is one gene: unless a
  tRNA-supported DR pair or GC extends it, it falls under `--min-orfs`. Clusters are not joined across the origin of a circular contig.
- Edge extension can pull a conserved system into a small region: a 5-gene RGP
  next to the species-wide type-T T4SS becomes a 15-gene `other` (T4SS) region.
  Check `extended_by` and `rgp_start`/`rgp_end` for such cases. RGPs that span the origin of a circular contig are not merged.
  Refinement using gene frequencies within the spot (as in Cury et al. 2017) is
  not implemented.
- DRs: only exact repeats are found. A diverged or deleted attR copy (seen in one
  test ICE) gives no DR. Short DRs also occur by chance. On the test genomes,
  fake regions placed at random in the conserved genome got a "DR" in:

  | min length | 3 kb windows | 5 kb windows (default) |
  |---|---|---|
  | 15 bp (default) | 6.7% | 12.0% |
  | 16 bp | 5.7% | 11.0% |
  | 18 bp | 4.0% | 6.7% |
  | 20 bp | 2.0% | 3.7% |

  vs 40% of the real regions. Treat a DR as supporting evidence, and prefer DRs
  whose copies lie close to the region ends (`dr_left_offset`, `dr_right_offset`).
- DR + atypical GC also occurs in elements without mobility genes (e.g. prophages
  or other genomic islands). These are kept out of `ice_candidates.tsv` (a
  mobility marker is required) but remain in `all_regions.tsv`.
- Integrase and tRNA evidence are also found in prophages and other islands; like
  GC and DRs they only support a call that has a mobility marker. Integrases of
  the DDE type (some ICE families) are not counted.
- MacSyFinder can attach a relaxase far from its T4SS (relaxases are "loners" in
  CONJScan); the `(n/total)` counts in `conj_systems` show such partial overlaps.

## References

- Cury J, Touchon M, Rocha EPC (2017). Integrative and conjugative elements and
  their hosts: composition, distribution and organization. *Nucleic Acids Research*
  45(15):8943–8956. doi:10.1093/nar/gkx607
- Ares-Arroyo M, Junker R, Nucci A, Touchon M, Rocha EPC (2026). Genomic Islands as
  minimal hitchers of conjugative elements. *bioRxiv* (v2).
  doi:10.64898/2026.01.13.699239. Source of the ICE / dICE / IME / iOriT categories
  and of the 15 bp minimum DR length.
- Tools: PPanGGOLiN, MacSyFinder with CONJScan models, HMMER, ARAGORN (pyaragorn);
  oriT HMM profiles from figshare doi:10.6084/m9.figshare.31047685; Pfam profiles
  for integrases (see `db/README.md`).

## Layout

```
config/       PPanGGOLiN parameters (seed), benchmark accession map
data/test/    test genomes (read-only)
data/benchmark/  ICEberg 3.0 ground truth + its genomes (not in git; docs/benchmark.md)
db/           downloaded models (gitignored except README.md)
envs/         full export of the tested conda env
scripts/      pipeline steps + run_all.py (shared helpers in common.py)
scripts/benchmark/  ICEberg benchmark (docs/benchmark.md)
tests/        pytest tests and expected outputs
results/      outputs (gitignored)
```
