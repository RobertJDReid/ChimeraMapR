# Changelog

All notable changes to ChimeraMapR are recorded here. Version numbers follow
`APP_VERSION` in `chimera_functions.R`, which is the single source of truth
read by `app.R` and `chimera_cli.R`.

## [0.9.9] - 2026-12-09

### Coverage map: high-depth runs labelled `HIGH_DEPTH`, not `LOW_DEPTH`

`compute_coverage_map()` fits a 2-state mixture on log(depth). The LOW
component is the broader of the two, so it out-scored NORMAL in both tails,
and high-depth runs (subtelomeric pileups, duplications) were labelled
`LOW_DEPTH`. YPD_S09_sm0 chrXVI 14,322-23,440 (153x, ratio 1.458) was
`LOW_DEPTH`.

After Viterbi, any LOW run whose mean log-depth is above the NORMAL
component's mean is relabelled `HIGH_DEPTH`. `depth_state` in
`coverage_table` / `coverage_segments` is now one of `LOW_DEPTH`,
`NORMAL_DEPTH`, `HIGH_DEPTH`.

- Only labels change. Segment boundaries, `depth_mean`, `depth_ratio` and
  `baseline_depth` are identical to 0.9.8, so event calls cannot change: the
  chain rules read the numeric ratios and boundaries, never `depth_state`.
  YPD_S09_sm0: baseline 105 both versions; 4 of 167 LOW segments become HIGH
  (ratios 1.43-1.62); remaining LOW segments are 0.62-0.90.
- A full 3-state EM was not used. On S09 it split the single normal mode into
  90/98/113x and would move the segment boundaries that the deletion rules
  use as local flank baselines (`.abutting_flank_depth()`).
- LOW/HIGH still mean "outside the NORMAL component", not a copy-number call:
  many LOW segments are 0.8-0.9x drift.

## [0.9.8] - 2026-12-08

### `--min-run-snps` renamed to `--min-loh`

- CLI flag `--min-run-snps` is now `--min-loh` (same meaning, default 2). The
  old name is not kept as an alias: passing it is an optparse error.
- `compute_loh_map()`'s argument `min_run_snps` is now `min_loh`; the Shiny
  input id follows. `--min-run` and the internal chain param
  `fallback_min_run_snps` are unchanged.
- No change to results: SYNv3 events tables at `--min-loh 1` and `2` are
  byte-identical to 0.9.7 at `--min-run-snps 1` and `2`.

## [0.9.7] - 2026-11-30

### R03p: terminal CO over an earlier terminal CO whose junction is gap-masked

R03 (`TCO_CAPTURED_TCO`) needs a junction peak on both sides of the inner
tract. When the inner tract's proximal HET->LOH junction falls in a wide SNP
gap (chrXII-R next to the rDNA), no peak can form there: R03 failed, R02 called
the distal tract a plain `CO_TERM`, and the inner tract was dropped as
UNCATEGORIZED_LOH.

New rule **R03p `tco_captured_tco_gapped`** (after R03, before R02) calls
`TCO_CAPTURED_TCO_PROBABLE` (review; plot symbol "2 X TCO*") when: the H->F gap
is >= `provisional_tco_min_gap_bp` with no peak, F is at LOH depth
(>= `depth_drop`), the opposite-state F̄ reaches the telomere, and the F|F̄
junction has a resolved switch peak with >= `min_span` reads. Both arm
orientations are handled.

CPT_S09 chrXII (masked_v2 SNPs, min-run 1): `CO_TERM` 859,109-1,060,174 ->
`TCO_CAPTURED_TCO_PROBABLE` 484,455-1,060,174 (inner ALT tract
484,455-857,501 behind a 32.7 kb gap; distal peak 859,109, 53 reads).

## [0.9.6] - 2026-11-17

### R11: crossover tracts at min-run 1 take their call from the tract reads

At `--min-run 1`, interstitial crossover tracts of 0.5-2 kb in the simulated CO
ladder (20 per genome) went AMBIGUOUS at 2-10% (Q8-12), against 0.1-0.4% in
0.9.1. In 0.9.1 these tracts were called CO_GC by R11c. Since the 0.9.3 label
fallback, both junction peaks are typed "binary", so R11 claims the tract
first. The pair could not settle it:

- A crossover read switches at one junction only. The reads chimeric at both
  peaks are mostly one-SNP base errors, which read as no-return patterns
  (`pair_edge:independent_events`, 0.9.3-0.9.4).
- Once 0.9.5 re-smooths a fallback-typed pair at min-run 2, almost none of
  those reads survive. The pair then falls below `min_span` (`low_coverage`).

**R11 `two_binary_flanking`** now also defers to the tract's both-junction
reads (`.tract_read_outcome()`, R11c's tests) for these two reasons. The
pair-typing code (`compute_peak_pairs()`, `is_loh_crossover_mode`, the
re-smooth) is unchanged.

SYNv10 co20 2 kb Q10 seed 10, chrXI:

| tract | 0.9.5 | 0.9.6 |
|---|---|---|
| 269,930-271,624 | AMBIGUOUS(pair_edge:independent_events) | CO_GC, 37 switched / 0 parental |
| 571,474-573,172 | AMBIGUOUS(low_coverage) | CO_GC, 32 / 0 |
| 586,620-586,937 | AMBIGUOUS(pair_edge:independent_events) | CO_GC, 16 / 9 |
| 602,774-604,582 | AMBIGUOUS(low_coverage) | CO_GC, 33 / 0 |

These values were derived from the 0.9.5 event tables, not from a rerun (see
the commit message).

Across the 0.9.5 simulation store (6,280 event tables), 202 R11 rows carry one
of the two reasons. All of them are in CO-truth sets, and none is in an
NCO-truth set:

- 201 become CO_GC (191 at min-run 1, 10 at min-run 2-4), with 8-56
  switched reads. Every one overlaps a true crossover tract.
- 1 has no tract reads and stays AMBIGUOUS.

`.tract_read_outcome()` has no read-count floor of its own. A tract with
1 switched, 0 returning and fewer than `outcome_min_reads` switched + parental
reads becomes CO_GC on that one read. It is rated `review`
(`tract_read_high_min`), as R11c already does for the same counts.

## [0.9.5] - 2026-11-13

### Fallback-typed junction peaks: pair edges read at the same resolution

At `--min-run 1`, correct NCO calls for 0.7–5 kb tracts at Q8–12 fell by 5–12
points in the simulated sweep (0.9.1 → 0.9.4), almost all to
`AMBIGUOUS(pair_edge:ambiguous)` and `GC_UNRESOLVED`. The cause was the 0.9.3
min-run-2 label fallback (73e6c28): it typed a junction peak "binary" from
reads re-smoothed at min-run 2, so R11 now matched ahead of R11c, but
`compute_peak_pairs()` still classified the pair's zones from the unsmoothed
min-run-1 reads. A one-SNP base error at each peak made the unconverted
homolog look chimeric at both, and its ALT-ALT-ALT / REF-REF-REF reads
(3 of 11 on SYNv1 2 kb Q10 seed 1, pair 118,359–120,386) pushed a clean
gene-conversion pair to "ambiguous". 154 of the 165 such calls in the sweep
had a fallback-typed flanking peak.

- **`compute_peak_pairs()`**: when either peak carries `label_min_run` above
  `zone_min_snps`, the pair's shared reads are re-smoothed at that min-run
  (`.resmooth_peak_reads()`), only reads that still switch inside both peak
  windows are kept, and zones need that many SNPs.
- **R11 `two_binary_flanking`**: when the pair resolves to
  `pair_edge:ambiguous`, `pair_edge:unresolvable` or `binary_no_pair`, the
  call defers to the tract's own both-junction read counts by R11c's tests
  (`tract_read_min_frac`, `homog_frac`) via `.tract_read_outcome()`: returns
  → NCO_GC, switches → CO_GC. Otherwise the previous call stands.

SYNv1 2 kb Q10 seed 1 (min-run 1): 2 `AMBIGUOUS(pair_edge:ambiguous)` and
1 `GC_UNRESOLVED` → NCO_GC. The q8 SYNv1 control and 20-swap 100 bp sets
and SPO11-28 sac_bq7 (min-run 2) are unchanged.

## [0.9.4] - 2026-11-13

### Event table: what n_support counts, and the separate lines of evidence

`n_support` came from about ten different counts depending on the rule: reads
switching at one junction peak, classifiable reads across a peak pair, reads
crossing both junctions of the tract, all spanning reads, parental reads,
deleted reads, and sums or minimums of these. Six columns now say which, and
give the read evidence separately:

- **`support_kind`**: what `n_support` counts for that row (README, "Read-support
  columns in the event table").
- **`n_junction_L` / `n_junction_R`**: each junction peak's own read count
  (`.junction_support()`, from the per-constituent counts now kept on fused
  peak groups as `sub_peak_n_read`).
- **`n_tract_switch` / `n_tract_return` / `n_tract_parental`**: the
  both-junction outcome counts from `count_tract_junction_reads()`, until now
  only in the chain-token CSV.

Peaks carry `n_read_support_kind` from `classify_peak_haplotype()`, and chain
peaks `n_spanning_kind` (`pair_spanning`, or the peak's own kind when it never
paired). The internal `tract_reads` / `parental_reads` labels are replaced by
the finer kinds; `build_event_table()` gates on `TRACT_SUPPORT_KINDS`.

Labelling alone changes no call, `n_support` value or confidence: across 50
test_data runs (min-run 1 and 2) every pre-existing column matched 0.9.3
before the phase-rescue change below.

### Phase-rescue NCO needs returning reads

`resolve_undefined_by_phase()` called an undefined peak's fixed island NCO
whenever its spanning reads did not switch homolog (switch fraction <= 0.2),
and reported every spanning read as support (`phase_spanning`). A low switch
fraction only rules out a crossover. At min-run 1, single SNPs fixed in the
consensus raise peaks of their own, and the rescue turned them into
`NCO_GC_subres` calls by the hundred on SRR_5006 and Qi Spo11, nearly all
rated high.

- **Returning reads required.** Non-switching reads are now split into
  returning (the other allele on both flanks, the island allele across it) and
  parental (the island allele throughout), with the same in-island test as
  `count_tract_junction_reads()`. NCO needs `min_return` (2) returning reads
  making up `min_return_frac` (0.2) of the non-switching ones. Support is the
  returning reads (`phase_return`). Of the 328 rescued islands in the noisy
  runs, 156 had no returning read and 15 had under 10%; the rest sat at
  20-60%, as do the SYNv3 ground-truth tracts. Peaks carry `phase_n_return`
  and `phase_n_parental`.
- **reconcile() keeps the island.** Peak-only events now get the rescued
  island span and the `phase_switch_frac=` note. The peak table `reconcile()`
  built had neither field, so every rescued event was a point with no note.

The returning-read test does not separate a one-SNP conversion from a SNP that
is not heterozygous in the cross: both read as half returning, half parental.

Across the 50 runs, `NCO_GC_subres` drops from 484 to 387 (high 463 -> 365),
all in SRR_5006 and Qi Spo11. Chain calls change only around formerly rescued
peaks in those runs, mostly `GC_UNRESOLVED` review rows. RAD5 calls at min-run
2 and the SYNv3 calls are unchanged; elsewhere only `n_junction_*` values and
rescued-event spans or notes move.

### Peak-only events weighed against their spanning reads

The events `reconcile()` promotes from unclaimed peaks are `NCO_GC_subres`,
`CO_GC_subres` and `CROSSOVER_NO_TRACT`. Apart from a note on
`CROSSOVER_NO_TRACT`, these carried no count of the reads that span the site
without supporting the call. They were rated high on `n_support >= min_span`
alone.

- **No event without supporting reads.** A window that is HET throughout pools
  to a single HET run, which `classify_run_pattern()` labels
  `internal_crossover`. `classify_tract()` reads a 0 count as "no pair count"
  and trusts that label, so peaks with no switching read became
  `CROSSOVER_NO_TRACT`. A gene_conversion or internal_crossover peak now needs
  `min_span` of its own reads, or it stays unclaimed (`low_peak_support`).
- **Spanning reads fill the tract columns.** `.peak_only_read_check()`
  (replacing `.crossover_read_check()`, and now applied to every peak-only
  event) counts reads with 2 or more SNPs on each side of the site.
  - Conversions: `n_tract_return` is the peak's supporting reads and
    `n_tract_parental` the remaining spanning reads.
  - Crossovers: `n_tract_switch` and `n_tract_parental` are the switched and
    same-homolog reads.
  - Each side reaches `tract_flank_bp`, or further to take in the nearest
    `peak_flank_snps` (new parameter, 5) SNPs. A fixed window found no read
    beside a SNP gap. For SPO11-28 (SRR37680460, sac_bq7), chrXV 544,353
    follows an 11.4 kb gap: a 10 kb window counted 0 spanning reads, while
    the widened one counts 15 switched and 1 same-homolog.
  - The zones stop at the ends of the HET token holding the event, as before.
  - With fewer than `outcome_min_reads` spanning reads, the columns stay NA
    and the notes give the count.
- **Share gate.** An `NCO_GC_subres` whose supporting reads are under
  `peak_min_share` (new parameter, 0.30) of the spanning reads is capped at
  review. The crossover cap at `co_min_recomb_frac` (0.5) now also covers
  `CO_GC_subres`.
- **`n_junction_L` / `n_junction_R`** are left empty for a single-peak event,
  where they only repeated `n_support`.

On the q8 SYNv1 simulations (min-run 1, min-run-snps 1):

- **Control (0 swaps):** 6 events -> 4. Both `CROSSOVER_NO_TRACT` calls are
  gone (0 switching reads). The three `NCO_GC_subres` drop to review at
  shares 0.10-0.26.
- **20 swaps of 100 bp:** 17 events -> 9 (high 9 -> 8). All 8
  `CROSSOVER_NO_TRACT` calls were false positives with 0-1 supporting reads,
  and all are gone. The false
  `NCO_GC_subres` at 509,107 (0.14) drops to review. The four true peak-only
  conversions stay high at 0.35-0.50. Calls with tract evidence are unchanged.

SPO11-28 (SRR37680460, sac_bq7) with the paper settings (min-run 2, min-run-snps
2, baseq 7, peak height 3, peak frac 0.25) keeps 20 of its 22 calls unchanged
from main. The two peak-only `gc_pattern` conversions, chrII 485,396 (9 of 37,
share 0.24) and chrX 322,729 (12 of 42, share 0.29), drop from high to review.

## [0.9.3] - 2026-11-02

### min-run 1: tract edges hidden by a single flipped SNP

On RAD5_05_new_seq chrXVI the REF tract 499,673-509,682 carries one SNP
(499,915) that is ALT on every read, both homologs. At `--min-run 2
--min-run-snps 2` it is filtered out and the tract is called `NCO_GC` (12/24
reads returned). At `--min-run 1 --min-run-snps 1` it is kept, and three things
went wrong: the left-edge peak sits on it and is `undefined` (53 reads, both
homologs flipping); R06 folds it into the tract but the merged tract loses its
read counts, so the `NCO_GC` carried peak support 24 instead of 12; and the
flip itself was reported as `POSSIBLE_GC` with `n_support` 0.

- **Peak fallback.** `classify_peak_haplotype()` retries an `undefined` peak
  with its reads re-smoothed at min-run 2 (`.resmooth_peak_reads()`), and
  adopts the result only if it is a binary edge with at least
  `--min-peak-height` switching reads (`fallback_min_support`, plumbed from the
  CLI and the app). The 499,915 peak becomes binary, 23 reads. Without both
  limits, noisy runs (Qi Spo11, SRR_5006 at min-run 1) re-typed hundreds of
  1-read noise peaks as gene conversions. Peaks carry `label_min_run`.
- **R06 does not give a fragment a coarser peak.** A peak typed at a min-run
  above the fragment's SNP count cannot describe it (the fragment is filtered
  out at that resolution); the fragment is absorbed without it and the peak
  stays with the host tract's edge.
- **LOH fallback for read counts.** `annotate_block_read_support()` also
  measures a block as ONE tract of its majority state when every
  minority-state tract is below `fallback_min_run_snps` (2) SNPs, i.e. the
  tract the LOH map would call at min-run-snps 2 (`block_as_tract`). R06's
  merged token inherits those counts when it rebuilds exactly that span. The
  plain block counts are wrong here: on an alternating run the unconverted
  homolog scores as a return (24/24 vs 12/24).
- **The flip is reported, with support.** R06's `POSSIBLE_GC` fragment row now
  has `n_support` = reads carrying its allele (`53/53 reads ALT; within
  REF_fixed 499673-509682`), and the host event's notes gain
  `interior_flip=499915 (53 reads)`.
- **Junction peaks just inside a tract** (from branch
  fix/interior-junction-peak): `.interior_junction_peak()` accepts a binary
  peak up to `junction_inner_tol_bp` (1000 bp, at most a quarter of the tract)
  inside the boundary whose window reaches back across it, and R11 maps
  `pair_edge:unresolvable` to `GC_UNRESOLVED` like `binary_no_pair`. Needed
  for the original RAD5_05 reads, where the fallback peak lands 242 bp inside.

Effect on test_data (50 runs incl. min-run 1 runs of the real sets and both
RAD5_05 read sets), against 0.9.2:

| run | 0.9.2 | 0.9.3 |
|---|---|---|
| RAD5_05_new_seq mnr1 chrXVI 499,673-509,682 | NCO_GC 24 (peak) + POSSIBLE_GC 499,915 n=0 | NCO_GC 12/24 returned + POSSIBLE_GC n=53, host noted |
| RAD5_05 mnr2 / mnr1 same tract | GC_ONE_SIDED | GC_UNRESOLVED two_binary_flanking (+ flip row at mnr1) |
| RAD5_04 mnr1 chrIX 26,863-68,589 | CO_TERM_PROBABLE | CO_TERM, as at mnr2 |
| Qi Spo11-16 mnr1 chrXI | CO_GC 378,089-379,176 + composite block | GC_UNRESOLVED 368,904-435,067, as at mnr2 |
| Qi Spo11-30 mnr1 chrXIII 611,899-630,357 | CO_GC 2/3 reads | GC_ONE_SIDED, as at mnr2 |
| Qi Spo11-88 mnr1 chrX (MA-5) | 6 fragment events | CO_GC 217,367-274,203, as at mnr2 |
| RAD5_02/04/15 two-binary tracts | AMBIGUOUS(pair_edge:unresolvable) | GC_UNRESOLVED |

Plus `binary` replacing `undefined` in some events' `peak_edge_types`. Every
other table is byte-identical; RAD5_05_new_seq at min-run 2 is unchanged.

### App and docs

- **App: `label_min_run` reaches the event caller.** The per-peak plot loop
  labels `snp_peaks` before `compute_peak_pairs()`, which then skips
  already-labelled peaks, so `label_min_run` was NA in Shiny and R06 could not
  tell a coarser-typed peak from the fragment's own. The loop now records it,
  and `compute_peak_pairs()` writes it back to `snp_peaks` with the label.
- **App: "(typed at min-run 2)".** Peak plot titles and segment bars, Peak
  Summary and Post-Fusion Peak Summary append it when a peak's label came from
  the fallback, since the reads drawn are still the min-run-1 reads. Singleton
  fused-peak plots apply the same re-typing so their post-fusion label agrees.
  Help text for Minimum Run Length / Minimum LOH Segment SNPs and the
  post-fusion legend explain it.
- **Docs.** `docs/event-call-flow.html`: R06 gate and output, R11
  `GC_UNRESOLVED` with no read across both peaks, notes on the peak fallback
  and inside-tract junction peaks, `junction_inner_tol_bp` and
  `fallback_min_run_snps` in the parameter table, block-as-tract counting
  under Fig. 2, refreshed source line references. README peak classes and
  min-run rows, CLI tutorial (`label_min_run` column), Shiny tutorial.

## [0.9.2] - 2026-10-26

### Shiny: uploaded inputs are copied into a temp dir

- `restore_ext()` copied each input to `datapath` plus the original name's
  suffix (taken from the first dot). Shiny's `datapath` is normally a temp
  upload, but under `testServer()` it can be the user's own file, and the copy
  then landed beside it (e.g. `x.vcf.vcf`, `S288C_genome_v0.1.0.fasta.fai.1.0.fasta.fai`).
  The copy now goes into a fresh `tempfile()` directory under the original
  file name. Analysis output is unchanged.

## [0.9.1] - 2026-10-26

### Shiny: Curve Fits tab removed

- The tab showed the per-chromosome Whittaker λ table and offered a CSV of
  the fitted curves. Both are in the overview plot's RDS download
  (`chromosome_fits`, and `chr_span` with each chromosome's λ), so the tab and
  its `Download Curve Fits` button are removed.

### Shiny: peak fusion runs inside the event caller

- The separate **Run Peak Fusion** button is gone. **Run Event Caller**
  appears once the analysis finishes and fuses peaks before calling events,
  as the CLI always has; supervised pairs stay unfused until approved.
- Fusion review moves after the fact. The Peak Fusion tab still lists every
  pair, and approving supervised pairs with **Apply and Re-call Events**
  re-runs fusion and the event caller together, so the events table reflects
  the approvals (previously only the fusion tabs were rebuilt).
- Fusion and event calling are now the `run_peak_fusion()` and
  `run_event_caller()` server helpers. The event caller is the yeast-specific
  stage; a caller for another organism would replace `run_event_caller()`.
- Shiny tutorial: event calling is step 07; fusion review is the optional
  step 08.

## [0.8.37] - 2026-10-26

### R06 no longer takes the host tract's peak from a fragment inside it

- A small opposite-state fragment claimed any self-classifying peak whose
  position fell outside it, however deep inside a flank. When that peak was
  the pair fused from the flanks' own tract junctions, the merged flank was
  left with no peak and the tract dropped out as an unclaimed LOH segment.
  R06 now claims such a peak only when it lies between the flanks' inner
  SNPs (plus `peak_pad_bp`), and the merged flank keeps the unclaimed
  peaks lying inside it (more than `peak_pad_bp` from either end; junction
  peaks are still recovered by `.edge_peak()` as before). RAD5_05_pass16 chrXVI
  at min_run 1: NCO_GC 499,673-509,682 is called again (as at min_run 2 and
  3), and the 1-SNP ALT fragment at 499,915 inside it, which had no peak of
  its own, is POSSIBLE_GC rather than an NCO_GC typed from the tract's peak.

### `n_fused` and `phase_switch_frac` folded into the event notes

- The two events-table columns were empty on nearly every row: each serves
  one narrow case. Both are removed, and the value is written into `notes`
  instead, where it reads alongside the reason it exists.
- `n_fused` (CO_TERM_GAPPED only) was already stated as the note's leading
  "N fused terminal crossovers". The overview map now reads the `N X TCO*`
  count from that note, or from an `n_fused` column in an older table.
- `phase_switch_frac` (events whose peak was rescued from `undefined` by read
  phasing) is appended as `phase_switch_frac=0.xx`. It stays a column in the
  peak tables.

## [0.8.36] - 2026-10-21

### Parallel runs no longer race on the Rcpp cache

- Compiling `src/loh_hmm.cpp` is serialised with a lock directory in
  `src/.rcpp_cache`: the first process builds, the others wait and load the
  warm cache. Before this, concurrent runs from a fresh checkout could load a
  `token.rds` or `.so` that another process was still writing ("empty
  (zero-byte) input file", "no input is available", dlopen errors); 3 of 8
  cold-cache jobs failed in a test, now 0 of 8. A lock older than 10 minutes
  is taken to be left by a killed process and removed. If loading still
  fails, the cache is wiped and rebuilt once. No calls change.

## [0.8.35] - 2026-10-21

### CO_GC on an interior piece of a noise-split run; read check for CROSSOVER_NO_TRACT

- A tract with a noise island on both flanks -- an island R11e would bridge
  (at most `edge_pair_max_island_snps` SNPs, REF fraction leaning toward the
  tract) with another fixed tract of the same state beyond it -- is an
  interior piece of a longer run, and its junction reads were judged in zones
  that carry no phase. Its CO_GC becomes GC_UNRESOLVED. Spo11-163 chrXV
  51,697-52,333 (flanks of 3 and 4 SNPs inside an ALT run from 12 to 76 kb,
  5/9 reads "switched", 0 recombinant at +/-15 kb) and Spo11-23 chrIX
  218,801-219,851. A noise island on one side only is not enough: the other
  junction may be the run's real crossover (Spo11-23 chrIX 285,060-312,859,
  the QI-082 T-LOH junction, is kept). Read counts themselves are unchanged;
  extending the flank zones past the islands instead attributed one run's
  counts to every piece of it and duplicated crossovers.
- A peak-only CROSSOVER_NO_TRACT is checked against the reads spanning its
  peak inside the HET token that holds it: with at least
  `outcome_min_reads` reads and a switched share below `co_min_recomb_frac`
  it is capped at "review", with the counts in the note.
- A CO_GC reclassified GC_UNRESOLVED keeps its switched-read count as
  n_support instead of the total spanning count, which made weak calls look
  well supported.
- The 0.8.33 junction-peak lookup searches every overlapping peak only on a
  HET or gap token. On a fixed token it reached a neighbouring tract's own
  junction peak: on R187E_14 S288C_chrXII that let R03 claim the left-arm
  CO_TERM's peak for an 873 kb TCO_CAPTURED_TCO (also R187E_03 chrXIV).
  Both are back to their 0.8.32 calls; the Spo11-88 chrX call is unchanged.

## [0.8.34] - 2026-10-21

### Parental spanning reads weigh against CO_GC and can establish NCO_GC

- The tract and block read counts now also report *parental* reads (the
  tract's allele on both flanks and across the tract) and *opposite* reads
  (the other allele throughout). In a diploid, parental reads exist only
  under NCO: a crossover leaves every molecule spanning the tract switched.
- Every CO_GC, whichever rule made it, is weighed against its spanning reads.
  With at least `outcome_min_reads` (4) switched + parental reads and a
  switched share below `co_min_recomb_frac` (0.5) it becomes GC_UNRESOLVED,
  with the counts in the note. One that passes is "high" only with
  `tract_read_high_min` (4) switched reads; a peak-backed CO_GC was
  previously "high" with a single read. On the Qi Spo11 isolates the real
  CO_GC calls sit at 0.54-0.86 and the calls on noisy fixed tracts in
  low-quality isolates at 0.05-0.33 (Spo11-188 chrX 30-67 kb, Spo11-23
  chrXII 712-718 kb), none with a returning read.
- A GC_UNRESOLVED tract with at least `parental_min_reads` (2) parental reads
  and no switched, returning or opposite read becomes NCO_GC (support kind
  "parental_reads", gated like tract-read calls) when the region is diploid:
  tract depth ratio within `diploid_depth_range` (0.75-1.25) and both HET
  flanks' balance within `diploid_balance_tol` (0.12) of 0.5.
- New rule R11f (`rule_unresolved_het_bounded_tract`, last in priority)
  reports a HET-bounded fixed tract with an undefined junction peak as
  GC_UNRESOLVED instead of leaving it unclaimed. Spo11-28 chrXV
  324,875-360,260 (95 SNPs, copy-neutral, confirmed by Qi's Illumina run)
  had no call: at 318,136 the two homologs switch in opposite directions,
  and at 360,406 two flank SNPs at 3/13 REF miss the ALT cutoff, so neither
  edge peak could be typed and R04, the old fallback, is disabled.
- Step-2 token CSVs gain `n_tract_parental`, `n_tract_opposite` and
  `n_block_parental`.

## [0.8.33] - 2026-10-21

### Long conversion tracts split by noise islands are called from their edge peaks (new rule R11e)

- A crossover with a long conversion tract (Qi et al. MA-Class 5) can be
  missed in a low-quality isolate: short "HET" islands that are only noise
  split the tract into several fixed pieces, so no rule sees both of its
  binary edge peaks. Spo11-88 chrX (ALT tract ~217-274 kb, Q~9.5 reads) was
  cut at 234,635-235,235 (3 SNPs, REF fraction 0.42) and 235,604-237,017
  (10 SNPs, 0.24) and came out as an NCO_GC at an interior 0.4 kb island.
- `rule_edge_paired_loh_run` (R11e, ahead of R11d) bridges such islands
  (at most `edge_pair_max_island_snps` = 10 SNPs, REF fraction leaning toward
  the tract by `edge_pair_island_margin` = 0.05 from 0.5, together at most
  `edge_pair_max_island_frac` = 10% of the run's SNPs). It fires only when the
  run's two outer junctions both carry a binary peak. The outcome comes from
  reads reaching both flanking HET zones, as in R11d: two binary edge peaks
  look the same for a long NCO and a CO with conversion. With no such read
  the tract is GC_UNRESOLVED. Tokenisation and every other rule still treat
  the islands as HET.
- R11e reports the run's tract span and claims every peak inside it, so an
  interior gene_conversion peak no longer becomes a separate NCO_GC or moves
  the event onto its own phase island.
- Junction-peak lookup (`.left_junction_peak` / `.right_junction_peak`) now
  searches every peak overlapping the neighbouring token, not only the single
  `peak_over` slot. Spo11-88's right-edge peak at 277,400 was hidden behind
  a peak at 322,636 on the same wide HET flank.
- Segment tokens carry `meta$balance_mean` (chain schema 1.1).
- Spo11-88 chrX is now CO_GC 217,367-274,203 (2 flank-to-flank reads, both
  switched; review). The other 21 Qi isolates' event tables are unchanged at
  the paper settings.

## [0.8.32] - 2026-10-21

### Clear error when the FASTA is loaded instead of its .fai

- `load_chr_size()` now stops with a readable message when the chromosome
  size file is a FASTA (first line starts with `>`) or otherwise lacks a
  name + numeric length in its first two columns. Previously a FASTA picked
  by mistake (it sits beside its `.fai` with nearly the same name) failed
  with `setnames: NA (or out of bounds) in 'old' at positions [2]`.
- The app checks the chromosome size file when Run Analysis is pressed,
  before clearing earlier results or loading reads, and shows the message
  as an error notification.

## [0.8.31] - 2026-10-14

### Gene-conversion event symbols drawn at full size

- The NCO / gene-conversion symbols (`NCO_GC`, `NCO_GC_subres`,
  `NCO_GC_in_terminal`, `GC_UNRESOLVED`, `GC_ONE_SIDED`, `DOUBLE_GC`) used
  U+1D764 MATHEMATICAL SANS-SERIF BOLD CAPITAL OMICRON. Helvetica / Arial
  lack it, so it was taken from a math font (STIX Two Math) and drawn far
  smaller than the TCO and Δ labels, or as an empty box on devices without
  font fallback. They now use U+039F GREEK CAPITAL LETTER OMICRON (Ο), which
  the plot font has, so they match the other labels.
- README and OVERVIEW_PLOT_KEY.md symbol tables updated to match.

## [0.8.30] - 2026-10-14

### Overview .rds holds everything needed to redraw the plot

- The Overview tab's "Download R Object (.rds)" and the CLI's
  `--overview-rds` now save `chr_span`, `ploidy_map`, `loh_segments`,
  `event_table`, `strain_ref` and `strain_alt` alongside the coverage, fits
  and peaks, under the names `build_overview_plot()` reads, so
  `build_overview_plot(readRDS(f))` redraws the plot as exported. Previously
  the file lacked the LOH band, event symbols and aneuploid shading, and the
  x-axis ended at the last SNP rather than the chromosome end. Both now use
  `overview_rds_payload()` in `chimera_functions.R`.
- CLI: when the chain analysis runs, `--overview-rds` is written after it, as
  the annotated PNG already was, so the file carries LOH and events.
- Existing fields are unchanged.

## [0.8.29] - 2026-10-14

### Peak plot PNG downloads scale with the number of reads

- "Download Plot Image (.png)" on the Peak Plots and Fused Peak Plots tabs
  sized the image from `ggplot_build()`'s `group` count, which with
  `colour = IS_REF` counts the REF/ALT colour groups rather than reads. Every
  PNG came out at the 4 in floor (5.5 in with the haplotype bar), squeezing
  the read rows. Height now uses the number of reads, as intended: 0.4 in per
  read + 2 in, between 4 and 22 in, + 1.5 in for the bar.
- Width (10 in), dpi and the on-screen plots are unchanged.

## [0.8.28] - 2026-10-14

### Peak plot .rds downloads carry everything the plot draws

- "Download Plot Data (.rds)" on the Peak Plots and Fused Peak Plots tabs
  now also saves `peak_points` (centre / bounds), `haplotype_label`,
  `hap_win_start` / `hap_win_end` / `hap_win_expanded`, `display_start` /
  `display_end`, `plot_title`, `subpeak_kb`, `n_sub_peaks` and `edge_type`
  (positions in Kb), so a plot can be redrawn outside the app. Previously
  the peak file lacked the label and window, and the fused file lacked the
  centre, bounds and sub-peak positions. See `peak_plot_meta()` in `app.R`.
- The peak file's `peak_points` is now saved from the plot's own data rather
  than read back out of its second ggplot layer.
- Existing fields are unchanged.

## [0.8.27] - 2026-10-14

### Read plots: larger points; region view sorts chimeric reads by haplotype

- Peak and fused-peak read plots draw points at size 1.5 (ggplot default)
  again, up from 0.8 (since ef9bef6), which left most of each read row empty
  at typical ~60x depth.
- The Selected Region view sorted every group by ALT fraction, which
  interleaved REF->ALT and ALT->REF reads of similar composition in the
  evidence and chimeric groups. Those groups now use
  `order_reads_by_haplotype()`, as the peak plots do; the "Other reads in
  window" background keeps `order_reads_by_composition()`.
- Display only; no change to peaks or called events.

### Read plots: point size and opacity controls

- New collapsed "Read Plot Display" section in the sidebar, below Advanced
  Settings, sets point size and opacity separately for the peak / fused-peak
  plots (default 1.5) and the Selected Region view (default 0.7, unchanged).
- Applied when a plot is drawn, not when it is built, so a change redraws
  without re-running the analysis; PNG downloads use the same settings.
  Inputs are debounced (500 ms), and blank or out-of-range values fall back
  to the default or are clamped (size 0.1-5, opacity 0.05-1).

## [0.8.26] - 2026-10-14

### Peak plots: reads grouped by haplotype, then length

- Individual and fused peak plots ordered reads by junction midpoint alone.
  In real peaks most reads switch between the same two SNPs, so that key was
  nearly all ties and REF->ALT / ALT->REF reads of every length came out
  interleaved (RAD5_05 chrII 783 kb). New `order_reads_by_haplotype()`
  (replacing `order_reads_by_junction()`) puts REF-leading reads above
  ALT-leading reads, sorts the REF-leading block by span ascending and the
  ALT-leading block descending so the longest reads of both orientations
  meet at the boundary, keeps multi-switch reads at the outer edges, and
  breaks ties on junction position. Junction-less and all-NA reads stay last.
- Display only; no change to peaks or called events.

## [0.8.25] - 2026-10-14

### Overview plot: chromosome labels wrap, chromosomes sort by number

- Chromosome names on the overview PNG were drawn vertically and clipped to
  the panel height (S288C_chrXI printed as "S288C_chrX"). The theme set
  `strip.text.y`, but the left-hand strips take `strip.text.y.left`, which
  `theme_bw()` sets to 90 degrees. Names now read horizontally, wrapped by
  new `wrap_chrom_label()` at `_ - . | :` or before a `chr` word, in lines of
  about a third of the longest name (10 characters minimum).
- The plot also turned `chrom` into plain text, so panels ran alphabetically
  (I, II, III, IV, IX, V, ...). New `order_chromosomes()` sets the order used
  for the analysis factor levels, the overview panels and the app's
  chromosome tabs:
  - reads the id after the last `chr` / `chrom` / `chromosome` word, or what
    is left once a shared prefix / suffix is removed (`NC_001133.9`);
  - picks one numbering scheme for the whole set -- Roman, Arabic (including
    zero-padded and accession numbers) or single capital letter -- so I, V
    and X are never read as letters in a Roman genome, nor C or M as numerals
    in a lettered one; `XIIa` / `XIIb` follow `XII`;
  - groups by the text before the `chr` word in multi-genome references, puts
    names it cannot read after the numbered ones in FASTA order, and puts
    organelles and plasmids (`mt`, `chrM`, `2-micron`) last;
  - keeps FASTA order when fewer than two names can be read.
- No change to called events: RAD5_01 gives the same 50 events.

## [0.8.24] - 2026-10-14

### One-SNP gene-conversion tracts typed at `--min-run 1`

- `classify_peak_haplotype()` and `classify_fused_peak_haplotype()` dropped
  every single-SNP consensus run before pattern matching, whatever
  `min_run` was. At `--min-run 1` a one-SNP tract (ALT-REF-ALT) became a lone
  ALT run, labelled `undefined`, and no event was called.
- Runs shorter than `min_run` are now dropped instead. Single-SNP HET runs are
  always dropped, because they are allele-balance blips on noisy reads. The
  default `min_run` of 2 behaves as before.
- RAD5_01 at `--min-run 1` gains `NCO_GC_subres` calls at S288C_chrXV
  558,338 and 1,033,508 and at S288C_chrXII 506,155. SYNv3 events keep the
  same classes at `min_run` 1 and 2.

### Gene-conversion peak support counts reads showing the conversion

- **Output change:** `n_support` for `gene_conversion` peaks changes.
  Previously it counted every chimeric read touching the peak whose left and
  right zones (split at the peak SNP, at least 3 SNPs each) could be called.
  That included reads REF on both flanks and dropped reads crossing a one-SNP
  tract with short flanks.
- New `count_gc_pattern_reads()` counts reads carrying the tract allele
  across the consensus middle run and the flank allele on both sides, each
  flank called from at least `min_run` of the read's own SNPs.
- On RAD5_01 this gives 30 at S288C_chrI 195,193 and 41 at S288C_chrXI
  402,281, matching the reads the app's peak plot shows crossing each tract.

## [0.8.23] - 2026-10-08

### Peak cutoff defaults: `min_peak_height` 5, `min_peak_frac` 0.25

- **Output changes for runs that do not set these.** The defaults move from
  10 / 0 to 5 / 0.25 in `run_chimera_analysis()`, the CLI and the app. The
  per-SNP cutoff is now `max(5, ceiling(0.25 × span))`, so the fraction sets
  it wherever span >= 20 and the floor of 5 only stops 2-4-read peaks at SNPs
  with few spanning reads.
- Heights 3 and 5 gave identical results on every test set at 0.25. 5 keeps a
  margin above the 1-3-read noise peaks seen on SYNv3 at `min_run = 1`.
- No change on SYNv3 `sm50` (14 events), SYNv3 `r15` (13), SYNv1 `co20`
  2000 bp (20), RAD5_01 or RAD5_08. Against the old defaults:

  | sample | event at 10 / 0 | position | at 5 / 0.25 |
  |---|---|---|---|
  | RAD5_03 | `NCO_GC_subres` high, 10 / 103 spanning | S288C_chrXVI 156,908 | lost |
  | RAD5_10 | `NCO_GC_subres` high, 10 / 205 | S288C_chrVII 745,293 | lost |
  | RAD5_10 | `NCO_GC_subres` high, 10 / 239 | S288C_chrXII 21,260 | lost |
  | RAD5_10 | `GC_ONE_SIDED` review | S288C_chrXV 531,590-536,441 | `NCO_GC` review (9-read peak at 536,441 now qualifies) |
  | RAD5_11 | `TERMINAL_DELETION` review | S288C_chrI 143,873-198,900 | lost (8-read peak at 142,772, beside the deletion edge) |

### `--min-peak-frac` scales to per-SNP junction-spanning depth

- The median-depth cutoff below over-tightened on short-read samples, so
  `--min-peak-frac` now applies per SNP: a SNP qualifies as a peak when its
  transition count reaches
  `max(min_peak_height, ceiling(min_peak_frac × span))`, where `span` is the
  number of reads at that SNP that could register a transition there. For a
  SNP of rank r among an alignment block's N calls that means
  `min_run <= r <= N - min_run + 1`, over the same MAPQ + base-quality
  filtered read set as the transition counts.
- A genome-wide median of spanning depth was tried first and does not help:
  RAD5_10's median falls only from 190 to 159. What matters is local spanning
  depth. The RAD5_10 `CO_TERM` junction at S288C_chrXVI 65,154 has 22 reads at
  175× total but 64× spanning (0.13 vs 0.34). Across RAD5_11/01/03/08/10, real
  peaks have a median count / spanning depth of 0.43-0.54, against 0.31-0.48
  for count / total depth.
- `params` drops `min_peak_height_eff` (there is no single cutoff any more) and
  gains `median_span_depth`. `snp_coverage` gains `span` and `min_n` columns.
  The CLI summary and app parameter summary print median total and spanning
  depth, and the CLI prints the per-SNP cutoff formula.
- At 0 the SYNv3 `sm50` peak list and events table are byte-identical to main.
  SYNv3 at 0.25 and 0.3 is unchanged (18 peaks, 14 events); the 15-read chrXI
  31,549 peak that the median-depth version dropped at 0.3 is kept.
- RAD5 sweep (peaks / events at 0, 0.15, 0.2, 0.25, 0.3):

  | sample | median depth / spanning | peaks | events |
  |---|---|---|---|
  | RAD5_11 | 52 / 49 | 73 / 73 / 73 / 73 / 71 | 48 at every setting |
  | RAD5_01 | 76 / 70 | 72 at every setting | 50 at every setting |
  | RAD5_03 | 103 / 93 | 30 / 29 / 29 / 29 / 29 | 24 / 23 / 23 / 23 / 23 |
  | RAD5_08 | 179 / 171 | 39 / 39 / 39 / 39 / 38 | 26 at every setting |
  | RAD5_10 | 190 / 159 | 26 / 24 / 24 / 24 / 24 | 22 / 20 / 20 / 20 / 20 |

  The RAD5_10 `CO_TERM` is kept at every setting. Events lost from 0.15 up are
  three 10-read `peak_only` `NCO_GC_subres` calls whose peaks sit at 5-10% of
  spanning depth: RAD5_03 S288C_chrXVI 156,908 (10 / 103) and RAD5_10
  S288C_chrVII 745,293 (10 / 205) and S288C_chrXII 21,260 (10 / 239). At 0.3,
  RAD5_11 also loses the `CO_GC` S288C_chrIV 236,785-237,826. 0.25 is the
  recommended setting.
- New `check_peak_cutoffs()`, used by the CLI, the app and
  `run_chimera_analysis()`, rejects a `min_peak_height` that is not a whole
  number >= 1 and a `min_peak_frac` outside [0, 1], and warns above 0.5. A
  height of 0 made the per-SNP cutoff 0 wherever no read spans a junction, so
  zero-read SNPs became peaks: 32 on RAD5_10 at 0.25, one at the telomeric end
  of the S288C_chrXVI 20,096-65,154 `CO_TERM` tract, which was then lost. The
  app's `numericInput` min/max only bound the spinner, so typed values are now
  checked before a run.

### Depth-relative minimum peak height (`--min-peak-frac`)

- `min_peak_height` is a raw count of chimeric reads, so the same cutoff of 10
  means very different things at 30x and 150x, and samples sequenced to
  different depths could not be compared at one setting.
- New `min_peak_frac` (CLI `--min-peak-frac`, app "Min Peak Height (fraction
  of median depth)"). `run_chimera_analysis()` now computes the median per-SNP
  depth over the MAPQ + base-quality filtered read set that the transition
  counts come from. The effective cutoff is
  `max(min_peak_height, ceiling(min_peak_frac × median_depth))`.
  `min_peak_height` stays as a floor, so a low-depth sample cannot form peaks
  from 2-3 reads.
- `params` gains `min_peak_frac`, `median_depth` and `min_peak_height_eff`,
  and the CLI run summary and app parameter summary print the median depth and
  the cutoff actually used. `params$min_peak_height` stays the value the user
  passed. `chromosome_fits$min_peak_height` records the effective cutoff.
- The default is 0 (off). SYNv3 `sm50` peak list and events table are
  byte-identical to 0.8.22 at the defaults. With `--min-peak-frac 0.3` (median
  depth 56, so a cutoff of 17), the 15-read `gene_conversion` peak at chrXI
  31,549 drops out. Its tract is still called `NCO_GC` at high confidence, by
  R11c from the read evidence (`loh_only` instead of `peak+loh`), and the call
  count stays at 14.
- **Known limitation: median depth is the wrong denominator when read length
  differs between samples.** Peak height counts reads that cross a junction
  with `min_run` SNPs on each side, and how many do depends on read length as
  much as on depth. Tested on RAD5_11/01/03/08/10 at 0.15 and 0.2:

  | sample | median depth | median read span | cutoff (0.15 / 0.2) | peaks (0 / 0.15 / 0.2) | events (0 / 0.15 / 0.2) |
  |---|---|---|---|---|---|
  | RAD5_11 | 52 | 5.8 kb | 10 / 11 | 73 / 73 / 73 | 48 / 48 / 48 |
  | RAD5_01 | 76 | 3.1 kb | 12 / 16 | 72 / 72 / 72 | 50 / 50 / 50 |
  | RAD5_03 | 103 | 2.5 kb | 16 / 21 | 30 / 29 / 29 | 24 / 23 / 23 |
  | RAD5_08 | 179 | 6.1 kb | 27 / 36 | 39 / 39 / 39 | 26 / 26 / 26 |
  | RAD5_10 | 190 | 1.1 kb | 29 / 38 | 26 / 20 / 17 | 22 / 19 / 19 |

  RAD5_08 and RAD5_10 have similar depth, but their median peak heights are 68
  and 31 reads. RAD5_10's depth comes from about 1.1M short reads. At 0.15 it
  loses the high-confidence `CO_TERM` S288C_chrXVI 20,096-65,154 outright,
  because its binary junction peak at 65,154 has 22 reads against a cutoff
  of 29. Resolved by the per-SNP junction-spanning cutoff above.

## [0.8.22] - 2026-09-26

### R06 calls a gene conversion nested in a long LOH run from the LOH structure

- Since 0.8.15, peak-pair outer zones vote on heterozygous positions only. A
  small opposite-state fragment inside a long fixed run has none on either
  side, so its two binary junction peaks form an `unresolvable` pair and never
  fuse. Every read is REF-ALT-REF (or ALT-REF-ALT) across the fragment whichever
  homolog it came from, so the reads really cannot tell NCO from CO there.
- R06 (`rule_opp_sandwich`) then fell through to `AMBIGUOUS(binary_single_peak)`
  or `POSSIBLE_GC`. It only saw a junction peak when it was attached to the
  fragment itself, and it dropped a binary peak sitting just outside the
  fragment. RAD5_01 chrIV 783,664-784,405 (left peak 231 bp outside,
  past `peak_pad_bp`) and 959,807-960,839 (right peak just past its end) are
  the cases.
- New `.fragment_junction_peaks()` looks for a binary peak at each junction
  among the peaks on the fragment and on both flanks. If `compute_peak_pairs()`
  found the pair between them unphased (`unresolvable`, with an outer zone
  below `ZONE_CALL_HEURISTICS$min_evidence_snps` het SNPs), the fragment is
  called `NCO_GC_in_terminal` with a `loh_structural` note, at review
  confidence. The same-state flanks R06 already requires are the evidence.
  `n_support` is the pair's shared-read count, and the note says those reads
  are phase-uninformative.
- `.get_chr_peaks()` records each peak's unphased partners
  (`unphased_partner_pos`, `unphased_n_shared`) from every pair it ends, not
  only the `best_pair`.
- A fragment carrying its own self-classifying peak keeps the read-based path.
- Effect on the 10-sample set (8 RAD5 + SYNv3 clean/r15): 8 events change
  class in place, with the same spans and no event added or removed. RAD5_01
  chrIV 783,664 and 959,807 and chrXV 776,962, 854,136 and 1,031,122 change,
  as do RAD5_02 chrIV 1,390,561 and chrXII 370,492 and 375,239. All
  go from `AMBIGUOUS(binary_single_peak)` / `POSSIBLE_GC` to
  `NCO_GC_in_terminal`. Their junction peaks leave the unexplained-peaks
  output. The other 8 samples, including RAD5_15 chrI, are byte-identical.

### R03 (`TCO_CAPTURED_TCO`) no longer bridges a callable HET zone

- R03's late anchor treated any non-fixed token as the gap between the inner
  tract and the opposite-state terminal tract, including a phase-callable HET
  zone. In SYNv1 chrXI it bridged 48 kb and 313 HET SNPs between REF
  609,379-611,236 and ALT 660,224-661,506. The ALT tract ends within
  `tel_tol_bp` of the last SNP, so it counted as terminal, and the two
  crossovers were called one `2 X TCO` plus a stray `CO_GC_subres`. Both are
  now `CO_GC`.
- The late anchor must now be a G gap or an H island too thin to phase
  (`.zone_callable()`), which is also what the early anchor allows.
- RAD5_03 chrXII: a `TCO_CAPTURED_TCO` spanning 169,700-1,057,331 across a
  257 kb HET zone is replaced by `GC_UNRESOLVED` (159,037-194,754) and
  `CO_TERM_PROBABLE` (485,198-1,057,331). Both are flagged for review.

## [0.8.21] - 2026-09-25

### Tract-less crossovers are called `CROSSOVER_NO_TRACT`, not `CO_GC_subres`

- A crossover with no conversion tract inside a HET region has no fixed token
  for a motif rule to anchor on. Its `internal_crossover` peak falls through
  to `reconcile()`'s peak-only promotion, which named every crossover
  `CO_GC_subres`. `CROSSOVER_NO_TRACT` was reachable only through R08, which
  matches two adjacent opposite-state fixed tokens and is disabled, so the
  class never fired.
- `reconcile()` now reads the per-SNP LOH calls (`compute_loh_map()$snp_table`,
  before min_run collapse) at the peak's junction. Any fixed SNP within
  `no_tract_flank_snps` (default 2) either side marks a tract too short for the
  LOH map, so the call stays `CO_GC_subres`. If every SNP there is HET, the call
  is `CROSSOVER_NO_TRACT`. A peak-only `CROSSOVER_NO_TRACT` gets the same
  `min_span` confidence floor as the `_subres` classes.
- The CLI and app pass the table through (`run_chain_analysis(loh_snps = )`).
  Without it, the old behaviour is kept.
- Effect on results: on
  `test_data/Het_S288C_SYNv1_20Swaps_0bpLOH_alpha1_seed1_co20_sm0.csv.gz`
  (20 crossovers with 0 bp tracts), all 20 are now `CROSSOVER_NO_TRACT` (high)
  rather than `CO_GC_subres`. On `test_data/RAD5_01.csv.gz`, chrI 108,033
  (36 reads, all junction SNPs HET) becomes `CROSSOVER_NO_TRACT`. chrXI 391,787
  and chrXIII 11,463 each have a single fixed SNP at the peak, so they stay
  `CO_GC_subres`. The SYNv3 sets are unchanged.

### CLI chain settings reach reconcile and the event table

- `chimera_cli.R` called `reconcile()` and `build_event_table()` without the
  chain settings, so they used the defaults. `--min-span` and `--peak-pad` were
  ignored when scoring confidence and claiming junction zones. Both calls now
  get the same settings as the rest of the chain steps.

## [0.8.20] - 2026-09-10

### Allele runs are read *per alignment block*, not per read id

- A split (supplementary) alignment puts the same `read_id` on two
  chromosomes. `full_read` was sorted `read_id, pos` and the chimeric-read
  RLE grouped `by = read_id`, so a read's two alignment blocks concatenated
  into one allele sequence and the rle drew a run boundary at the chromosome
  seam. `transition_pos` grouped the same way and emitted a junction there —
  at the last SNP of one block and the first SNP of the other.
- Such a read is single-allele within each of its own blocks, so it carries
  no haplotype switch at all. It was nonetheless called chimeric, and its
  phantom junction landed on a real SNP position where it stacked with every
  other read sharing that seam into a peak.
- The peak view filters to one chromosome, so only the half of the pattern
  on the displayed chromosome was drawn: a pile of reads plotted as chimeras
  showing REF at every position and no ALT anywhere. The other half was on
  another chromosome and not in the panel.
- The three groupings now key on `(read_id, chrom)`, and `chrom` joins the
  sort key so rows stay position-ordered within each block. A run boundary,
  and therefore a junction, may only be drawn between two SNPs of the same
  alignment block. Every downstream `by = read_id` already operates on a
  chromosome-filtered table and is unaffected.

### Effect on S01_CPT

- 221 of 3268 chimeric reads spanned more than one chromosome; 201 of those
  had no within-chromosome allele switch whatsoever. Cross-chromosome reads
  in `rt_df` go 221 → 0, chimeric reads 3268 → 3066.
- Exactly four peaks are removed, and they are exactly the four the peak
  classifier had labelled `undefined`: chrII 470287 (h 21.9) and 474487
  (h 4.6), chrIV 47998 (h 20.7) and 50198 (h 3.8) — the two ends of a single
  chrIV↔chrII seam, reported once from each side. The `undefined` class is
  now empty; peak types go from binary 27 / gene_conversion 7 / undefined 4
  to binary 27 / gene_conversion 7.
- Nothing genuine is lost. All 32 peaks above `min_peak_height` survive, 28
  with an unchanged height and 4 shifted −0.1 to −2.3 where cross-chromosome
  reads had padded the count. No new peaks appear, and the events table is
  byte-identical — no called event rested on the artifact peaks.
- SYNv3 is unchanged at `min_run` 1/2/3 (1252/450/260 chimeric reads,
  216/18/13 raw peaks, 16/14/14 events), as expected for a single-chromosome
  dataset with no seams to correct.

## [0.8.19] - 2026-09-04

### An LOH-channel call can now be inspected read by read

- A tract shorter than `min_run` raises no chimeric read by construction, so
  the Selected Region view — which drew only chimeric reads — had nothing to
  show for it. The Chromosome View brush was the only way in, and it needs a
  coverage peak to aim at, which these calls do not have. Every event R11c or
  R11d called from tract-spanning reads was therefore uninspectable in the app.
- The evidence was already computed and discarded. `count_tract_junction_reads()`
  and `count_block_junction_reads()` returned only counts; they now also return
  `switch_reads` / `return_reads` / `uninformative_reads`, carried through the
  token by the two annotators along with the flank zones the homolog identities
  were voted in, and read back off the event by `event_evidence_reads()`.
- The counts themselves are unchanged. Event tables are byte-identical on
  SRR_5006 (38 events), SYNv3 clean and degraded at `min_run_snps` 1 and 3, and
  RAD5_02/03/09.

### Selected Region: two entry points, and reads grouped by their role

- Each chromosome tab now offers **Plot Chimeric Reads** (the previous
  behaviour) and **Plot All Reads**. The second is the only way to see a
  sub-`min_run` call; asking for the first in a window with no chimeric read
  says so and points at the other button.
- Reads are faceted by role — switch (CO), return (NCO), spanning but
  uninformative, chimeric, background — and the flanking zones are shaded.
  Showing the evidence reads alone would hide the failure mode that matters:
  on SRR_5006 chrV 441812–444855 a `CO_GC` rests on one switching read, and
  only the backdrop reveals that 31 of the 32 callable reads in its right flank
  vote ALT, so "the flanks disagree" was guaranteed and measured nothing.
- Reads are ordered by ALT fraction, then start, then length
  (`order_reads_by_composition()`), which separates the pile into homolog
  bands. `order_reads_by_junction()` is kept for the peak views, where every
  read is chimeric by construction and a junction anchor means something.
- Facet heights follow membership with a floor of 8 rows, imposed by an
  invisible `geom_blank` that sets the panel's y range — without it
  `space = "free_y"` gives a one-read evidence group a sliver of the panel,
  which inverts the emphasis. A rule separates adjacent groups.
- Membership and the "chimeric" label are both judged over the display window,
  not the brush, so a read that switches inside the padding is not labelled as
  background against the picture. Only the background group is thinned, at 250
  reads, and the subtitle says when that fired.
- An **Inspect event reads** control on the Events tab opens the view directly
  on any called event, which is the route for calls with no peak to brush.
- The `.rds` download keeps its column order and gains `read_class` and
  `read_row`; `read_id`'s factor levels are re-set to the drawn row order so
  `read_order = "as-is"` still reproduces the plot.

## [0.8.18] - 2026-09-04

### `min_run_snps` is now wired, as the LOH channel's own floor

- `compute_loh_map()`'s `min_run_snps` argument existed but was documented
  "retained for API compatibility; not used by the HMM" and was in fact used
  nowhere. The segment-collapse flicker suppressor hard-coded `n == 1L`, so the
  threshold that decides whether an H-F-H structure exists at all was fixed at
  two SNPs and unreachable from either front end.
- It now drives that test (`n < min_run_snps`). New `--min-run-snps` on the CLI
  and "Minimum LOH Segment SNPs" in the app, both defaulting to 2, which
  reproduces the old singleton rule exactly — the events tables for `min_run`
  1/2/3 on SYNv3 are byte-identical to 0.8.17 when the flag is not given.
- It is deliberately NOT coupled to `min_run`. The two channels have different
  noise sources and resolution limits, and coupling makes them fail together:
  raising the LOH floor to 3 drops SYNv3's fixed segments from 14 to 9, and
  since R11c needs an `F` token that would turn `min_run` 3's five `loh_only`
  calls into five silent losses rather than five uncorroborated ones.

### Setting it to 1 makes single-SNP conversions reachable

- A one-SNP tract was previously unrecoverable at `min_run` >= 2 by any route:
  no peak (the run-length filter), and no `F` token (the suppressor absorbed
  it), so no rule could fire. It did not appear as an event, a review flag, or
  a segment.
- At `min_run_snps = 1` the tract keeps its own `F` token and R11c calls it from
  tract-spanning reads. On SYNv3, `--min-run 2 --min-run-snps 1` recovers all
  16 allele-balance-detectable tracts with no spurious events, against 14 at the
  default — the two extra being 568,022 and 615,409, both at allele fraction
  1.000 on 48+ reads. Reported as `loh_only`, which is exactly what they are.
- On the degraded twin it also recovers 470,995, whose two-SNP tract loses
  470,509 to `--del-rate-cutoff` (`del_frac` 0.264) and is left as an effective
  singleton: 16/16 against 13/16 at the default, without having to relax the
  deletion-rate gate.
- The noise cost measured on both datasets is zero. `min_run_snps = 1` yields
  exactly 2 (clean) and 3 (r15) single-SNP fixed segments, all real, all at
  `balance_mean` <= 0.08. The Viterbi prior (`trans_stay` 0.999) is already
  what suppresses balance flicker — a lone SNP is only decoded HOM on
  overwhelming evidence, such as 0 of 51 reads — so the collapse-level
  suppressor was a second, redundant filter that cost real events. This is
  clean synthetic data at ~50x; the guard is cheap to re-measure on a new
  dataset by counting 1-SNP segments in `compute_loh_map()$loh_segments`.

## [0.8.17] - 2026-09-04

### Events now record which evidence channels back them

- New `evidence` column on the events table: `peak+loh`, `loh_only` or
  `peak_only`. Until now the only way to tell a peak-corroborated call from one
  resting on read evidence alone was an empty `peak_edge_types` — incidental,
  not a statement.
- Computed in `.make_event()` from the peaks it already gathers for
  `phase_switch_frac` (`evidence_peaks` plus the tokens' own
  `peak_over`/`peak_left`/`peak_right`) and the presence of an `F` token among
  `tokens_involved`. An R11c call that sits beside an unclaimed peak therefore
  reads `peak+loh`, not `loh_only`.
- The `*_subres` events built in `reconcile()` do not pass through
  `.make_event()` — they are raw lists with `tokens = list()` — so they declare
  `evidence = "peak_only"` at their construction site. Those are the only two
  places an event is constructed; unclaimed LOH tokens never become events.
- Threaded into the `--chain-all` step-3 CSV and the Shiny events table. In the
  app `peak_edge_types` is relabelled "Peak Type": beside an Evidence column the
  old "Peak Evidence" read as though it were the channel indicator, which it is
  not — it is the peak's edge classification.

### Why the distinction earns a column

- The two channels have different resolution limits and fail independently. A
  tract with fewer SNPs than `min_run` raises no peak — the run-length filter in
  `run_chimera_analysis()` drops every call in a run shorter than `min_run`, so
  an N-SNP tract cannot survive `min_run > N`. A one-SNP tract additionally
  leaves no `F` token: the segment-collapse flicker suppressor in
  `compute_loh_map()` absorbs any single-SNP run sitting between identical
  flanks, whatever the depth behind it.
- On `test_data/SYNv3_20Swaps_500bpLOH_sm50.csv.gz`, whose pileup yields 16
  conversion tracts by allele balance, the split tracks that exactly:

  | `min_run` | events | `peak+loh` | `loh_only` | `peak_only` |
  |---|---|---|---|---|
  | 1 | 16 | 14 | 0 | 2 |
  | 2 | 14 | 14 | 0 | 0 |
  | 3 | 14 |  9 | 5 | 0 |

  The five `loh_only` calls at `min_run` 3 are precisely the five two-SNP
  tracts. The two `peak_only` calls at `min_run` 1 are the two one-SNP tracts
  (568,022 and 615,409, both at allele fraction 1.000 on 48+ reads), which have
  no `F` token and therefore no R11c rescue path — they vanish entirely at
  `min_run` >= 2.
- The degraded-quality twin `SYNv3_20Swaps_500bpLOH_r15_sm50.csv.gz` behaves the
  same way, with one addition: `--del-rate-cutoff` excludes 312 SNPs there
  against 3 on the clean reads, which strips 470,509 (`del_frac` 0.264) from its
  own two-SNP tract and drops it below both floors. Poor quality shrinks
  effective tract SNP counts, so the effective detection floor sits above the
  nominal one.
- `confidence` is unchanged, and is not the place for this. Those five
  `loh_only` calls carry 16-32 junction-spanning reads at 100% homogeneity —
  strong evidence on their own channel, and flagging them `review` would be a
  false alarm. `confidence` scores how MUCH evidence backs a call; `evidence`
  records how many independent channels agree.

## [0.8.16] - 2026-09-03

### A hemizygous deletion was being called a gene conversion

- RAD5_03 `S288C_chrII` 428,804-430,361 reported `NCO_GC` on **2 of 70**
  junction-spanning reads. The tract is a hemizygous deletion: 29-35% of
  MAPQ-passing reads register a deletion at every one of its twelve SNPs
  (flanks: 1.4% and 6.7%), 26 reads are deleted at every position they cover
  against 82 at none, and read coherence is 0.98.
- No peak is involved. The only peak in the window sits at 428,687 with height
  **1.66**, far below `min_peak_height` (10), so it carries `snp_pos = NA` and
  never reaches `compute_peak_pairs()`. The call came from R11c
  (`rule_tract_read_evidence`), which by design needs no peak at all.
- `rule_interstitial_deletion` (Rd) missed it by 0.001: `flank_depth_ratio`
  = 0.601 against `depth_drop` = 0.60. The ratio is taken against the *lower*
  of the two flanks — deliberately, so an inflated flank cannot manufacture a
  deletion — and here that is the right flank at 104.3; against the left it is
  0.573. The measurement is not wrong, it is just a proxy sitting on a knife
  edge, and it was the only thing standing between a deletion and a
  recombination call.

### The pipeline already had the evidence and was discarding it

- `find_hemizygous_del_blocks()` (0.8.12) measures exactly the right thing, but
  its verdict was used only to decide whether to KEEP the SNPs; the event
  caller never saw it and re-derived deletion status from depth.
- `run_chimera_analysis()` now returns `del_evidence`: per-SNP `del_frac`
  statistics plus the MAPQ-passing pileup, restricted to over-cutoff positions
  (268 positions and ~27k rows on RAD5_03). It is threaded through
  `chimera_cli.R` and `app.R` into `run_chain_analysis()`.
- Block *bounds* are deliberately not carried. "Contiguous" in that function
  means consecutive in the informative-SNP ordering, so two over-cutoff
  positions hundreds of kb apart are adjacent and the RAD5_03 chrII block spans
  16,711-797,337 — useless as an extent. New `.tract_deletion_evidence()`
  recomputes the same statistics over each tract's own span, with the identical
  coherence definition, and `annotate_tract_deletion_evidence()` attaches them
  to every F token.

### Rd gains a read-level trigger

- Either signal now fires it: the existing depth ratio, or `del_snp_min` (5)
  over-cutoff SNPs inside the tract with `del_frac_min` (0.20) mean deletion
  fraction and `del_coherence_min` (0.50) read coherence. The
  `.has_resolved_switch_peak()` veto still applies to both — a resolved
  haplotype switch proves two homologs are present.
- Reads outrank depth here, and the note says which trigger fired. Depth is
  what a deletion does to the pileup in aggregate; a deletion call at a SNP is
  the individual molecule saying the base is not there.

### Deleted reads can no longer be gene-conversion support

- `count_tract_junction_reads()` and `count_block_junction_reads()` take
  `del_reads` and exclude them from the return count. An absent homolog has
  converted nothing.
- This matters because such a read can clear every other guard. Of the two
  reads carrying the RAD5_03 call, `b24a404c` registers a deletion at **11 of
  the tract's 12 positions**; its one surviving base call is a `base_qual` 10
  call at 428,804 — the breakpoint itself, and exactly at `baseq_cutoff` — which
  satisfied `n_in > 0` and then scored 1/1 against `match_frac`. The tract's
  `n_tract_return` drops 2 → 1.

### DELETION events report their deleted-read count

- `n_support` on a `DELETION` is now the number of reads registering a deletion
  at >= 80% of the tract's over-cutoff positions they cover — the same quantity
  every other class reports, reads that witnessed the event. RAD5_03
  `S288C_chrII` 428,804-430,361 reports 27.
- It is set only when the read trigger fired, and that is not a technicality:
  the two triggers separate by deletion **size**. A short deletion is spanned
  by reads, which align across it and register DEL calls at its SNPs (RAD5_03
  chrII, 1.6 kb, 12 over-cutoff SNPs, 27 such reads). A long one removes the
  homolog's reads altogether — they do not align at all — so depth halves and
  almost nothing registers as a deletion: RAD5_04 `S288C_chrIII`
  158,270-174,590 is 16.3 kb with just 3 over-cutoff SNPs at 0.31 coherence,
  carried entirely by `flank_depth_ratio` 0.58.
- Those 3 SNPs do yield two deletion-consistent reads, and printing "2" beside
  the 27 above would rank a solid 16 kb deletion below a 1.6 kb one on what is
  really misalignment noise at three scattered positions. `NA` is the honest
  answer: for a deletion that large there is no deleted-read count to report.
- One row changes across the 9-sample set; no event class or confidence moves.

### R11c requires a minimum informative share

- New `tract_read_min_frac` (0.10). R11c's homogeneity test runs over
  *informative* reads only — correctly, since an uninformative read is
  genuinely uninformative and cannot vote — but with no floor, two returns and
  no switches read as unanimous however many reads crossed the tract and said
  nothing. RAD5_03 was 2 informative of 70 spanning: 2.9%, reported as 100%
  agreement.
- A share rather than an absolute count, because the absolute count is
  legitimately tiny on a wide tract: RAD5_09 `S288C_chrII` 91,510-98,709 is one
  returning read of five spanning and is real (0.8.14). Across the 9-sample set
  the six genuine R11c calls sit at 17-65% informative; RAD5_03 is the only one
  below 10%.

### Effect on the 9-sample test set

- 220 events before and after; **exactly one changes**: RAD5_03 `S288C_chrII`
  428,804-430,361 `NCO_GC` (n=2, review) → `DELETION` (review), noting
  "read-level deletion at 12 SNPs (mean del_frac=0.31, read coherence=0.98)".
- Each mechanism was verified in isolation. With `del_evidence` withheld and
  `tract_read_min_frac = 0` the run reproduces the 0.8.15 output exactly, so the
  new plumbing is inert on its own. With the floor alone it removes that one
  call and touches nothing else, confirming it separates the artifact from the
  six genuine R11c calls.
- Four diagnostic columns added to the chain token CSVs: `n_del_snps`,
  `del_frac_mean`, `del_read_coherence`, `flank_depth_ratio`.

## [0.8.15] - 2026-09-03

### R12 corroborates its crossover claim at the tract

- `rule_loh_crossover` (R12) asserted `CO_GC` purely from a peak pair's
  `edge_type = "crossover"`, with no check that any read actually carried a
  homolog across the tract. That verdict comes from
  `classify_loh_crossover_edge()` over the two peaks' outer zones, and those
  zones are bounded by the *neighbouring peaks* — not by heterozygosity. When a
  zone lands inside another fixed tract every read reads the same allele there,
  so the L-R "crossing" it scores is the LOH map read back to itself with no
  phase content at all.
- On RAD5_15 `S288C_chrI` that produced a high-confidence `CO_GC` over the
  18.2 kb REF tract at 75,326–93,531. The pair backing it (74,978 ↔ 93,531)
  rests on **one** read, 73,740–94,351, whose left zone (71,797–74,978) is nine
  SNPs of the adjacent 2.7 kb ALT tract plus the single HET SNP at 74,978. The
  read is ALT across the ALT tract because the ALT tract is ALT, REF at 74,978,
  and REF onward — an uninformative read, scored as `ALT-REF` and therefore as a
  crossover.
- R12 now applies the same tract corroboration R10's `gene_conversion` branch
  has carried since 0.8.14, from `annotate_tract_read_support()` — whose
  flanking zones come from the adjacent chain tokens, so an uncallable flank
  yields no spanning reads instead of a fabricated state:
  `n_tract_switch > 0` → `CO_GC`, else `n_tract_return > 0` → `NCO_GC` (the
  reads say the tract closed, whatever the pair said), else `GC_UNRESOLVED`.
  The tract is real either way, so an unobserved outcome downgrades the call
  rather than discarding the event. Absent counts (no `full_read_loh`) leave the
  peak-based call untouched.
- The chrI call becomes `GC_UNRESOLVED` at "review": its left flank is the
  single SNP at 74,978, below `ZONE_CALL_HEURISTICS$min_evidence_snps`, so the
  tract has 0 junction-spanning reads and no CO/NCO outcome is observable. No
  other RAD5_15 event changed (17 events, 14 high / 3 review).

### R12's support comes from the pair that carries the verdict

- `ns_raw <- m$pk_l$n_spanning %||% m$pk_r$n_spanning` took whichever junction
  peak sat on the left, regardless of which one carried the `crossover` record.
  On RAD5_15 `S288C_chrI` `pk_l` was the 71,796 + 74,978 fusion group, whose
  `n_spanning = 23` belongs to its *own* `gene_conversion` pair across the
  2.7 kb ALT tract; the crossover pair backing the call spans one read. The
  event reported 23 reads of support for a claim one read was making — and 23
  cleared `loh_min_span`, so it never reached the low-coverage branch either.
- Support is now taken only from peaks whose `pair_edge_type` is `crossover`,
  as the minimum across them when both carry it (a crossing is witnessed only
  by a read that cleared both junctions, so the thinner junction bounds the
  support — the same reasoning `reconcile()` uses for fused pairs). chrI's
  `n_support` goes 23 → 1.
- New `.crossover_pair_peaks()` also checks the borrowed verdict is about
  *this* tract. `.get_chr_peaks()` overlays a pair onto a peak whenever the
  peak's position falls anywhere within the pair's span, so a crossover pair
  belonging to a neighbouring tract can be inherited; the pair's two endpoints
  must now straddle the tract, each within `merge_gap_bp` of the boundary it
  marks.
- The tract corroboration added above now runs *ahead* of the pair's
  `loh_min_span` gate. With the correct count the chrI call fell through to
  `AMBIGUOUS(low_coverage)`, which is a worse account of the same fact: the
  counts are the direct measurement of what the pair verdict only proxies, so
  "no read crosses both tract junctions" should win over "low coverage" on the
  proxy. The peak-based fallback is unchanged when no counts exist.

### Peak-pair outer zones vote only on heterozygous positions

- This is the root cause the three fixes above worked around. A pair's outer
  zones are bounded by the *neighbouring peaks* (`zone_l_start` /
  `zone_r_end`), never by heterozygosity, and nothing checked what they landed
  on. `classify_zone_state()` answers "which allele does this read carry here",
  and both `classify_edge_type()` and `classify_loh_crossover_edge()` read that
  answer as homolog identity — the same thing only where the sample is
  heterozygous. Inside a fixed tract every molecule carries the tract's allele
  whichever homolog it came from, so the state is the LOH map echoed back.
- New `pos_in_fixed_loh()` flags positions inside a `REF_fixed`/`ALT_fixed`
  segment, and `compute_peak_pairs()` restricts the two OUTER zones to the rest.
  The MIDDLE zone is deliberately left unmasked: it is the candidate conversion
  tract, and being fixed is what it is being asked about.
- `n_spanning` now counts reads the classifier could actually use (both outer
  states non-NA) rather than every read that reached the far zone. It is read as
  support by `classify_two_binary_junction()` and R12, and a read that took no
  part in the verdict is not support for it.
- New `zone_l_het_snps` / `zone_r_het_snps` columns on `peak_pairs` record how
  much phase information each outer zone held, so a pair that went
  `unresolvable` for want of heterozygosity is legible rather than merely blank.
- The crossover-mode branch reached `fusion_mode = "automatic"` from geometry
  alone, on the tacit assumption that the reads crossing the gap produced a
  verdict. They may now produce none, and an edge carrying no verdict is not
  evidence for a merge, so an `unfusable_edge_types` verdict forces `"none"`.
  Without this, RAD5_15 `S288C_chrI` fused the 74,978 and 93,531 peaks — 18.5 kb
  apart, zero classifiable reads between them — because the weighted-interval DP
  that had previously demoted that edge lost its only competitor when the
  71,796 ↔ 74,978 pair dropped to zero weight.

### Effect on the 9-sample test set

- No event added and none removed; 26 change class or support, and 28 of the 110
  peak pairs change verdict.
- **Every** flipped pair but one had 0 or 1 heterozygous SNP in an outer zone —
  the chrI defect was present in all nine samples, not a one-off. Twenty-one
  `gene_conversion` verdicts and three `crossover` verdicts were built entirely
  on positions the LOH map had already called fixed.
- The one pair with real heterozygosity on both flanks (RAD5_07 `S288C_chrII`,
  6 and 523 het SNPs) went `gene_conversion` → `ambiguous` once 18
  unclassifiable reads stopped voting — a reclassification on the merits, not a
  masking artifact. It changed no event.
- Six `NCO_GC_in_terminal` calls become `AMBIGUOUS(binary_single_peak)` and two
  become `POSSIBLE_GC`. These are conversion patches nested inside a *terminal*
  LOH tract, where by construction there is no heterology on either side to
  return to; NCO is not distinguishable from CO there. All three classes are
  pre-existing fallbacks on the same R06 path, and the intervals are still
  reported.
- `n_support` falls on twelve calls (e.g. RAD5_07 `S288C_chrVIII` 96,844–99,830
  `CO_GC` 42 → 15) — the honest count of reads that were actually classifiable.
- One improvement in the other direction: RAD5_06 `S288C_chrXIV` 18,418–145,905
  goes from `AMBIGUOUS(low_coverage)` n=1 to `CO_TERM` n=25 at high confidence.

### Composite LOH blocks are called as one event (new rule R11d)

- Two fixed tracts butted together, or parted only by a het island too thin for
  `classify_zone_state()` to call, are not two independently observable events.
  Nothing inside the run carries phase — within a fixed tract every molecule
  reads the same allele whichever homolog it came from — so the interior only
  repeats what the LOH map said. The phase information is at the two ends, in
  the nearest genuinely heterozygous zones, and a read settles the outcome only
  by reaching **both** of them. A read that begins inside the run has no
  left-hand homolog identity to compare, however far right it travels.
- New `.loh_block()` identifies such a run: a maximal set of F tokens whose only
  separators are G gaps and H islands below
  `ZONE_CALL_HEURISTICS$min_evidence_snps`. `count_block_junction_reads()`
  (`chimera_functions.R`) is the block-level counterpart of
  `count_tract_junction_reads()`, and `annotate_block_read_support()` attaches
  `n_block_spanning` / `n_block_return` / `n_block_switch` to every F token of a
  multi-tract block.
- The one substantive change from the single-tract logic is the uninformative
  test. A return there required the read's flanking homolog to differ from the
  tract's state; here it must differ from **at least one** tract in the run. On
  an alternating run (HET-ALT-REF-HET) every read differs from something, so
  both homologs are informative — which is what makes `AABA`/`BABB` (returns)
  distinguishable from `AABB`/`BABA` (switches). On a run that is all one state
  it reduces exactly to the old rule, and the unconverted homolog reading
  straight through still scores as uninformative rather than as a conversion.
- `rule_composite_loh_block` (R11d) precedes R12/R10/R11/R11b, which cannot see
  this structure: they classify a tract from junction peaks whose own zones are
  bounded by the neighbouring peaks rather than by heterozygosity, so on a
  composite run they read the LOH map back to themselves as if it were phase.
  R11d claims the whole run and reports one event — `CO_GC` / `NCO_GC` /
  `AMBIGUOUS(mixed_block_reads)` / `GC_UNRESOLVED` when nothing spans.
- It claims the run's peaks as well as its tokens (unlike R11c, which leaves a
  shared junction peak for its neighbour): here every peak in the run describes
  the one composite event, and leaving them unclaimed lets `reconcile()` promote
  them into duplicate `*_subres` rows. The claim is bounded **by position**,
  within `merge_gap_bp` of the block, not by which tokens the block spans — a
  flank token is a wide HET region and `.attach_peaks()` binds a peak to it on
  any overlap, so its `peak_over` can be a peak near that token's far end. On
  RAD5_07 `S288C_chrVIII` the 98,736 peak, 16 kb past the block, is carried by
  two of its flanks and marks the separate 96,844–99,830 tract; claiming it lost
  that tract's own `CO_GC`.

### Effect on the 9-sample test set

- 215 → 220 events (156 high / 64 review), no event lost and no new overlapping
  pair (14 before and after, all the intended "GC nested in a terminal CO").
- Five new composite calls: RAD5_07 `chrVIII` 78,924–82,405 `CO_GC` (3 tracts,
  51/51 switching — the known complex-LOH region with two seamless reversal
  junctions), RAD5_07 `chrII` 89,119–90,453 and `chrXIV` 495,919–497,494,
  RAD5_09 `chrIX` 122,923–127,249, and RAD5_02 `chrXIII` 632,293–655,347 as
  `GC_UNRESOLVED` (nothing previously reported there at all).
- Two footprints corrected rather than added: RAD5_06 `chrXV` 61,916–62,330
  `NCO_GC` becomes 61,916–66,679 over both its tracts, and RAD5_15 `chrI`
  becomes the single 64.8 kb `GC_UNRESOLVED` described above.
- RAD5_07 `chrII` 87,529–87,888 keeps its `NCO_GC` and its 36 supporting reads
  but now arrives via R11c rather than R10, R11d having claimed the peak R10 was
  using. Same call, different route.

### Junction distance is measured from the constituent, not the group mean

- `fused_pos_bp` is the *mean* of a fusion group's members, so for anything but
  a singleton it names a coordinate no peak occupies. `.left_junction_peak()` /
  `.right_junction_peak()` measured their `merge_gap_bp` distance test against
  it: chrI's 71,796 + 74,978 group anchors at 73,387, in the middle of the
  neighbouring ALT tract, ~1.6 kb further from the junction it actually marks
  than it is. `.get_chr_peaks()` now carries the constituent positions as
  `sub_peak_pos`, and new `.peak_junction_pos()` picks the one nearest the
  boundary being tested.
- `pair_partner_pos` was keyed off `fused_pos_bp` too, and a group mean equals
  no pair endpoint by construction — so every fused group carried
  `pair_partner_pos = NA` and an unverifiable borrowed verdict. It now matches
  against the constituents. This can make `classify_two_binary_junction()`
  (R11) trust a fused group's `pair_edge_type` where it previously fell through
  to `binary_no_pair`; no RAD5_15 event changed, but it widens R11's reach and
  is worth watching in the full-set re-run.

## [0.8.14] - 2026-09-02

### Gene-conversion outcomes are decided by reads crossing the tract

- R10 (`rule_peak_direct`) treated a `gene_conversion` peak as self-classifying
  and promoted whatever F token it was attached to straight to `NCO_GC`. But
  that label is read off a REF-ALT-REF (or ALT-REF-ALT) return pattern inside
  the *peak's* window, and `classify_peak_haplotype()` scores its `n_support`
  as the reads traversing that window — neither is tied to the tract the peak
  ends up attached to. Since `.attach_peaks()` binds any peak whose `snp_pos`
  falls within `peak_pad_bp` (200 bp) of a token boundary, a peak describing a
  short island could be bound to a tract many kb wide whose far junction no
  read ever reached.
- New `count_tract_junction_reads()` (`chimera_functions.R`) measures what the
  outcome call actually turns on. For a tract and its two flanking zones it
  classifies every read crossing **both** junctions: *return* (same homolog
  both flanks, and it is the one the tract is not — NCO), *switch* (a different
  homolog each side — CO), or *uninformative* (flanks already match the tract
  state: the unconverted homolog running straight through, which inside a fixed
  tract is most of the reads present).
- `annotate_tract_read_support()` attaches `n_tract_return` / `n_tract_switch`
  / `n_tract_spanning` to every F token, after `canonicalise()` since merging
  changes the spans the counts refer to. `full_read_loh` now flows into
  `run_chain_analysis()` and is passed by both `chimera_cli.R` and `app.R`; the
  counts are serialised into the chain step CSVs. When it is not supplied the
  fields are absent and every consumer falls back to the previous peak-based
  behaviour.
- R10 gates on the measurement: `n_tract_return > 0` → `NCO_GC`, else
  `n_tract_switch > 0` → `CO_GC`, else `GC_UNRESOLVED` (𝝤°) — the tract is real
  either way, so an unobserved outcome downgrades the call rather than
  discarding the event. `crossover` and `internal_crossover` peaks are exempt:
  a crossover signature is a single-junction observation by construction, with
  no return that has to span anything.
- The flanking zones come from the adjacent chain tokens rather than a fixed bp
  window either side: on RAD5_09 `S288C_chrII` the left flank of the
  91,510–98,709 tract *is* a 439 bp restored-HET island with another fixed
  tract immediately beyond it, and a fixed window would reach past the island
  into that neighbour and read the wrong state.
- A read counts as a *return* only if it positively carries the tract's allele
  at the in-tract SNPs it covers — its own calls, checked against the tract
  state from the LOH map, at `homog_frac` agreement. Both halves of that matter.
  Using the read's calls rather than a `classify_zone_state()` majority vote
  keeps short tracts observable: a tract can hold fewer SNPs than the zone
  caller needs, which would otherwise force a genuine 4 bp conversion on
  RAD5_07 `S288C_chrII` to "outcome unknown". Requiring the match to be
  *positive* is what keeps the count honest: treating an uncallable tract zone
  as permissive scores every opposite-homolog read that merely overlaps the
  tract as a return — roughly half the spanning reads by construction. On EV_10
  that alone manufactured eight `NCO_GC` calls, four of them "high confidence",
  on tracts with no chimeric peak anywhere near them; every supporting read was
  the *unconverted* homolog reading straight through a coverage dip. And the
  threshold is a fraction, not unanimity, because over a multi-kb tract one
  miscalled base is expected — the RAD5_09 `S288C_chrII` 91,510–98,709 call
  rests on a single read that is ALT at 35 of its 36 in-tract SNPs.

### New rule R11c — a tract's own reads can call it

- `rule_tract_read_evidence` fires on an F token whose reads settle the
  outcome, classifying from `n_tract_return` / `n_tract_switch` with
  `homog_frac` requiring the informative reads to agree; a mixed tract reports
  `AMBIGUOUS(mixed_tract_reads)` with the split in its notes.
- This is the fallback for a tract no peak-based rule can reach. R10 needs a
  self-classifying peak bound to the token, R11 needs a *binary* peak at each
  junction, R11b needs one binary peak and genuinely no peak opposite. A tract
  whose junction peak happens to be typed `gene_conversion` — because it
  describes a short restored-het island between two conversion patches —
  satisfies none of them, and fell through to `reconcile()` as an uncalled LOH
  even when reads plainly crossed it.
- It claims the LOH token but **no peak**. Peak exclusivity ("peaks are shared
  observations that back a single event") is right for calls whose evidence is
  the peak; here the evidence is the reads, and the junction peak may
  legitimately be the shared boundary between this tract and its neighbour,
  already consumed by the neighbour's call. Claiming the token still keeps one
  call per tract, while leaving the peak unclaimed lets a shared junction back
  both adjacent events. Placed last in `MOTIF_RULES` so the peak-based rules
  keep priority through the resolver's score.

### Confidence on read-supported calls

- Events carrying `support_kind = "tract_reads"` are gated on the new
  `tract_read_high_min` (4): one to three returning/switching reads → "review",
  more than three → "high". Tract-spanning reads are a far scarcer observation
  than peak-window traversals — crossing both junctions of a tract of any size
  outruns most reads — so a handful establishes the event without settling it.
- Applied ahead of the per-class rule but only for classes that could otherwise
  reach "high", so an `AMBIGUOUS` call is never promoted by having plenty of
  reads behind its ambiguity.

### Two ways one event was being reported twice

- `reconcile()` promoted unclaimed peaks by iterating `fused_peaks`, which
  holds one row **per peak** while `fused_pos_bp` is the fusion *group*
  aggregate (the mean of the constituent peaks' `snp_pos`). A conversion tract
  bracketed by two binary junction peaks is one fused pair sharing one
  position, so it emitted two identical `*_subres` events differing only in
  `n_support` - the two junctions' separate read counts. RAD5_09
  `S288C_chrVII` 435,397 (n=41) and 436,829 (n=37) both reported at 436,113,
  their midpoint; likewise `S288C_chrVIII` 418,921 (n=10) and 419,699 (n=11) at
  419,310. Four such pairs across the 43-sample set (also RAD5_07
  `S288C_chrIX` 202,877 and RAD5_13 `S288C_chrVII` 109,694).
- `compute_peak_pairs()` deliberately leaves `n_read_support` off the group
  aggregate, on the reasoning that self-classifying peak classes are excluded
  from fusion and so always form singletons. That holds for a peak whose own
  `haplotype_label` is `gene_conversion`; it does not hold here, where the
  *pair's* `edge_type` is `gene_conversion` while both *peaks* are `binary`,
  which is fusion-eligible. `reconcile()` now collapses the peak source to one
  row per position, combining support as the **minimum** across the group: an
  NCO is the claim that the tract closed, witnessed only by a read crossing
  both junctions, so the thinner junction bounds the achievable support.
- Separately, `.fired_claim_keys()` derived a candidate's claim keys from the
  tokens it consumed, but `.make_event()` can re-anchor an event off its
  matched token onto a peak's phase island. Two rules claiming different tokens
  could therefore describe the same interval with no collision visible to the
  resolver. On R187E_13 `S288C_chrI`, R10 matched the F token 28,705-122,023
  through the `internal_crossover` peak at 129,863, re-anchored onto that peak's
  island, and landed on 130,264-130,305 - the exact tract R11c had claimed on
  its own reads. Both committed, giving one crossover twice (n=39 and n=42).
  Claim keys now include each event's post-anchor footprint, so the two contend
  and `MOTIF_RULES` priority settles it in favour of the peak-backed call.

### Effect on the 43-sample RAD5-OE set

- 449 -> 451 events. Six new calls from R11c (three `NCO_GC`, two `CO_GC`, one
  `AMBIGUOUS(mixed_tract_reads)`), spread over five samples, and four surplus
  rows removed by the fused-pair collapse. No event was lost. Every new call
  sits on a tract the LOH map calls unambiguously fixed (`balance_mean`
  0.006-0.016 or 0.992-1.000, with a single 3-SNP tract at 0.113).
- One class change: RAD5_09 `S288C_chrII` 69,647-90,558 (20.9 kb), previously
  `NCO_GC` at high confidence with `n_support = 20`, now `GC_UNRESOLVED`. The
  `gene_conversion` peak at 90,610 describes the 439 bp island - its window is
  89,087-93,687 - but sat 52 bp inside the pad at that tract's right edge. No
  read crosses both of its junctions: the one read spanning the interval is the
  unconverted homolog, pure ALT throughout. The adjacent 91,510-98,709 tract,
  previously uncalled, is now `NCO_GC` on the single read that does return
  across it.
- Eleven `NCO_GC` calls move from "high" to "review", each resting on one to
  three returning reads. Several are large (18.5 kb, 16.7 kb, 20.8 kb), where
  thin junction-spanning support is expected rather than suspicious.
- Final split: 348 high / 103 review. No sample now reports the same interval
  twice.

### Known limitation exposed by this work

- R11c calls a tract from its reads alone, with no requirement that a chimeric
  peak sit anywhere near it. That is deliberate - it is the whole point of the
  rule - but it means the call inherits whatever the LOH map decided, and the
  LOH map is not equally trustworthy in every sample. On EV_10 all fifteen
  "fixed" segments have `balance_mean` between 0.72 and 0.87; none approaches 0
  or 1, and the sample carries no chimeric peaks at all. A sample with no
  genuine LOH gives the beta-binomial EM no fixed-state population to fit, and
  its fixed component appears to settle on the most allele-skewed positions
  available - typically local coverage dips. Compare RAD5_09, cleanly bimodal
  at 0.000-0.021 and 0.998-0.999.
- Nothing upstream guards against this: the local-deletion-rate SNP filter
  targets positions where reads register deletions, and Rd
  (`rule_interstitial_deletion`) needs `flank_depth_ratio < 0.60` where these
  dips sit at 0.62-0.85. The positive in-tract match now keeps such tracts from
  producing events (EV_10 goes from eight calls to none), so the problem is
  latent rather than active, but the LOH map itself is unchanged and no rule
  currently checks a tract's `balance_mean` before trusting it.

## [0.8.13] - 2026-08-05

- **Event labels moved below the LOH band**, on both the genome-wide overview
  map and the app's per-chromosome coverage tab. Symbols were drawn centred
  inside the coloured band, so on a short LOH region the glyph covered the
  region it was annotating and on a long one it read as text printed over a
  solid colour. They now hang just beneath the band, clear of the rectangles.
- To keep the vertical footprint close to what it was, the band itself is 20%
  shorter on both plots: 0.15 → 0.12 of the y ceiling on the overview, 0.10 →
  0.08 on the per-chromosome tab.
- The label lane below the band is reserved explicitly by lowering the y-axis
  floor. `geom_text` extents are physical rather than data units, so they
  neither grow the scale nor shrink with it; without a reserved lane the
  symbols are simply clipped at the panel edge. The lane is sized from the
  glyph height against the estimated panel height — on the overview that comes
  from the chromosome count (matching how the app and CLI size the export),
  and the symbol size drops from 5 to 4 above two chromosomes; the
  per-chromosome tab is a single panel and keeps size 5.
- `add_event_symbols()` gained `place = c("center", "below")` and `gap`. The
  default remains `"center"`, so any other caller is unaffected.
- **New plot palette**, collected into a single `CHIMERA_COLOURS` constant in
  `chimera_functions.R` so the overview map, the per-chromosome coverage tab
  and the read-level haplotype views can no longer drift apart. REF is
  `#3AA2FC` (was `dodgerblue`, `#1E90FF`) and ALT is `#A51301` (was
  `firebrick`, `#B22222`), applied to the LOH bands, the haplotype segment
  strips and the per-SNP read colours alike. SNP peak highlights are now
  `#FFC300` (they previously shared the REF blue, which made a peak marker
  hard to tell from an LOH call at a glance) and the uniform-coverage fit line
  is `#6D28D9` (it previously shared the ALT red). The two no longer share a
  colour: a peak marker and the fit it sits on are different claims. Amber and
  mid-green were both tried and dropped for the fit line — amber is ~9 ΔE from
  the ALT red even for normal colour vision and mid-green is within ~14 ΔE of
  the HET grey, while violet adds no confusable pair. Neither hue carries an
  alpha channel any more; the geoms set their own alpha, and an `#RRGGBB3F`
  line drawn at `alpha = 0.7` was compounding to ~17% opacity and disappearing
  into the pale 1N panel background. The overview fit line also goes from
  `linewidth` 0.6 to 0.8, matching the per-chromosome tab. Remaining colours —
  the ploidy panel backgrounds, HET grey, gridlines, boundary and sub-peak
  markers — are unchanged.
- Read-level SNP colours no longer come from `scale_color_viridis_d(option =
  "turbo", …)`; `IS_REF` is mapped through an explicit `scale_color_manual()`
  instead, with `NA` calls still drawn in `grey50` as before.

## [0.8.12] - 2026-08-05

- Interstitial hemizygous deletions are detected again. Two independent gates
  were suppressing them, and both had to be lifted before a known 5 kb deletion
  on `test_data/SYNv1_delta_test.csv.gz` (chrXI 500.2–505.3 kb) would call.
- **The SNP-level deletion-rate QC was erasing its own evidence.** A hemizygous
  deletion leaves one homolog absent, so at every SNP it spans ~50% of
  MAPQ-passing reads register a deletion instead of a base call — 36–46% across
  the SYNv1 block. That is the same per-SNP signature `del_rate_cutoff` (0.10)
  exists to catch in repeats/homopolymers, so all 38 informative SNPs were
  dropped, the region collapsed into a single 128 kb HET segment, and the
  chain caller saw an unremarkable `G` gap instead of a fixed tract. Nothing
  was drawn and nothing was called. The two cases differ in *distribution*, not
  in `del_frac`: an artifact hits a random subset of reads at isolated
  positions, whereas a deletion hits the same reads at every position across a
  contiguous block. New `find_hemizygous_del_blocks()` applies that test —
  a run of `del_block_min_snps` (5) consecutive over-cutoff SNPs spanning
  `del_block_min_bp` (500) with `del_block_read_coherence` (0.50) of its
  deletion calls coming from reads deleted across the block — and exempts
  qualifying blocks from exclusion. The SYNv1 block scores 0.99 coherence
  (21 reads deleted at all 38 positions; 7 stray single-position calls).
- **The deletion rule's depth test was biased upward by long flanks.**
  `.interstitial_flank_depth_ratio()` averaged real depth over the *entire*
  flanking token. Flank tokens run 50–100 kb and coverage drifts across them,
  so the 68 kb left flank averaged 51.2 against ~59 immediately beside the
  tract, putting the ratio at 0.62 and missing `depth_drop` (0.60) even once
  the SNPs were retained. It now measures each flank over the coverage segment
  *abutting* the tract — `compute_coverage_map()` has already located the
  changepoints, so that segment is the local diploid baseline by construction
  and no window width has to be guessed. SYNv1 chrXI: 31.7 against the
  abutting 491.0–499.8 kb segment (mean 54.5) → 0.58, a clear call. The `min()`
  of the two flanks is unchanged, so the sub-telomeric false-positive guard
  from 0.8.7 (RAD5_3 chrIII) still holds.
- Effect on results: `SYNv1_delta_test` now reports `DELETION S288C_chrXI
  500217–505314` (5.097 kb, `flank_depth_ratio=0.58`, review confidence)
  alongside its four pre-existing events, and the Δ symbol appears on the
  overview. Regression-checked on `test_data` chrI, chrII, chrIII, chrXI,
  chrXIII and chrXV: events tables byte-identical to 0.8.11, and the
  high-`del_frac` SNPs on those chromosomes (2–29 per chromosome, all isolated
  artifacts) are still excluded — no block qualified for the exemption on any
  real dataset.
- New parameters, exposed on both interfaces: `--del-block-min-snps`,
  `--del-block-min-bp`, `--del-block-read-coherence` in `chimera_cli.R`, and
  Min SNPs / Min Read Coherence inputs in the app sidebar. Setting
  `del_block_min_snps` arbitrarily high restores 0.8.11 behaviour exactly.
  `run_chimera_analysis()` also returns `$del_blocks` listing any exempted
  blocks.

## [0.8.11] - 2026-08-04

- Event symbols no longer depend on the LOH band. `build_overview_plot()` and
  the app's per-chromosome coverage plot both called `add_event_symbols()` from
  *inside* their LOH block, so a sample with no `REF_fixed`/`ALT_fixed` segment
  had every symbol silently dropped — the events were still called, still in
  the events table, and still visible on the individual peak plots, but the
  overview showed a bare coverage trace. `build_overview_plot()` compounded it
  with an early `return()` when the fill legend was empty, which on a 2N
  chromosome with no LOH bailed out before the symbol layer entirely. The
  symbol layer is now unconditional in both places and the fill-legend block is
  conditional rather than terminal.
- The classes most affected are exactly the ones that cannot produce an LOH
  tract by construction — `CO_GC_subres`, `NCO_GC_subres`,
  `CROSSOVER_NO_TRACT`, `GC_ONE_SIDED` — so the plot was hiding events
  precisely where the tract was too short for the LOH map to resolve.
- Sub-resolution calls are no longer automatically "review". `CO_GC_subres` and
  `NCO_GC_subres` are promoted from a self-classifying peak
  (`gene_conversion` / `internal_crossover`) whose per-read haplotype pattern
  is the authoritative evidence — which is why `classify_tract()` deliberately
  exempts these edge types from its `min_span` gate. Scoring them "review"
  regardless of depth meant a crossover with 60 supporting reads was flagged
  the same as one with 2. `build_event_table()` now applies the `min_span`
  floor itself: at or above it the call is "high", below it "review". The
  `_subres` suffix is unchanged and still records that no fixed tract was
  resolvable. Every other class keeps its previous confidence.
- Effect on results: on the synthetic crossover sets (`test_data/co_1bp.csv.gz`
  and `co_100bp.csv.gz`, 20 known crossovers each) all 20 events now plot and
  score high, where `co_1bp` previously plotted none and scored 0 high / 20
  review. `co_100bp` had been labelling correctly only by accident — a single
  junction resolved a 2 bp `REF_fixed` island, which flipped the LOH gate on
  and let all 20 symbols through. Regression-checked on `test_data` chrIII: 4
  events, LOH band, legend, caption and symbols unchanged, with
  `TERMINAL_DELETION` correctly still "review".

## [0.8.10] - 2026-08-03

- Per-read zone calls now require read evidence. `classify_zone_state()`
  resolved a zone by majority vote with no floor on the evidence behind it, and
  because the test was `majority >= 0.5` a dead tie (a read contributing 1 REF
  and 1 ALT SNP) always resolved to REF — a directional artefact that
  manufactures spurious REF calls and never spurious ALT ones, so it does not
  cancel out with depth. A zone now returns `NA` unless the read contributes at
  least `min_evidence_snps` SNPs to it *and* the vote clears `min_margin`,
  letting the existing `classifiable` filters drop the read as they already do
  when it has no SNPs in the zone at all. The new thresholds live in
  `ZONE_CALL_HEURISTICS` (3 SNPs, 0.15 margin — which keeps 3-SNP 2:1 splits at
  0.167 while rejecting ties).
- Edge calls are now weighted by read count. `classify_edge_type()` tested its
  motifs against `unique(patterns)`, the *set* of distinct L-M-R patterns, so
  one stray read vetoed an otherwise unanimous verdict. Patterns are now
  filtered to those held by at least `(1 - homog_frac)` of classifiable reads,
  and the survivors must account for `homog_frac` of the population before any
  positive call is made; otherwise the edge stays "ambiguous".
- `homog_frac` (0.80) moves into `FUSION_HEURISTICS` as the single source of
  truth and is threaded through the `compute_peak_pairs()` call sites. It was
  previously replicated as a literal function-argument default in three places.
  A `NULL` or out-of-range value now errors instead of silently collapsing
  every comparison to zero length and calling everything "ambiguous".
- Effect on results: clean gene conversions previously reported as
  `AMBIGUOUS(pair_edge:ambiguous)` now classify as `NCO_GC`. On the simulated
  swap sets every such AMBIGUOUS call resolves, with no events gained or lost
  and no unmatched calls; results are identical across `--min-run 1` and `2`,
  removing a sensitivity that previously changed the verdict on three tracts.
  Regression-checked on `test_data` chrXI and chrI (byte-identical) and RAD5_01
  (48 events, unchanged, its one ambiguous pair edge resolving to `NCO_GC`);
  crossover classes (`CO_GC`, `CO_TERM`, `TCO_CAPTURED_TCO`) are preserved.
  Remaining misses are tracts with ≤ 1 SNP, a resolution floor rather than a
  classification failure.

## [0.8.9] - 2026-08-03

- `chimera_cli.R` output flags are now combinable instead of mutually
  exclusive. `--peak-list`, `--overview-rds`, `--events-table` and the new
  `--peak-plot` each request one file, and any combination may be given in a
  single run (e.g. `--peak-list --peak-plot`). Previously choosing more than
  one was an error, so producing several outputs meant re-running the whole
  analysis per file.
- The default (no output flag) is now the three-file set `--peak-plot
  --peak-list --events-table`, where it was the overview PNG alone. Because the
  events table comes from the chain-based caller, a default run now also runs
  chain analysis and the PNG is the annotated overview (LOH band + event
  symbols). Pass `--peak-plot` alone for the previous peaks-only PNG behaviour.
- `--events-table` and `--chain-all` are no longer mutually exclusive. Given
  both, the events table is written to the `--output` path *and* as the
  `_step4_final_events.csv` step file, so each flag still delivers its
  documented output.
- `-o/--output` handling follows the multi-file outputs: a directory (or no
  `--output`) auto-names each file with its own suffix, a file path is used
  verbatim when exactly one output is selected, and with several outputs it is
  treated as a name stem.

## [0.8.8] - 2026-07-31

- Peak-to-SNP mapping is now deterministic. When several SNPs inside a peak
  interval tied on raw chimeric-read count *and* on distance to the smoothed
  peak position, `run_chimera_analysis()` broke the tie with an unseeded
  `sample()`, so repeat runs on identical input could assign different SNPs to
  the same peak — changing `snp_pos`/`snp_n` in the peak table and, through
  peak association, the downstream chain analysis. The remaining tie is now
  resolved by taking the leftmost candidate (`which.min(pos)`), chosen over
  first-row order so the result does not depend on the row order of the
  upstream coverage table. Candidates reaching this branch are equal in height
  and equidistant from the peak, so the choice among them is arbitrary; only
  its stability across runs changes.

## [0.8.7] - 2026-07-28

- `chimera_cli.R --peak-list` now writes only peaks that mapped to a qualifying
  SNP (raw chimeric-read count at or above `--min-peak-height`), matching the
  rows shown in the app's "Peak Summary" table. Previously the CLI exported
  every detected peak, including those whose interval held no SNP above the
  cutoff (`snp_pos = NA`, shown as "None above cutoff" in the app). The run
  summary gains a `Peaks above min height` line so the reported count and the
  CSV row count agree. Chain/fusion analysis is unaffected — it continues to
  receive the unfiltered peak table and applies its own filtering internally.

## [0.8.6] - 2026-07-13

- Single-chromosome coverage views now offer image and data downloads. Each
  per-chromosome tab in the "Chromosome plots" panel gains a **Download Plot
  Image (.png)** link and a **Download Plot Data (.rds)** link. The PNG renders
  the exact on-screen figure (shared `build_chr_cov_plot()` helper), and the
  `.rds` bundles the SNP coverage, fitted curve, peaks, and SNP peaks for the
  chromosome plus its LOH strip data (fixed-haplotype `REF_fixed`/`ALT_fixed`
  segments) and event labels when available, with `strain_ref`/`strain_alt`
  labels and metadata.
- Selected-region read plots now include their LOH strip data in the downloaded
  `.rds`. The LOH band that was drawn on the plot is persisted (`loh_data`)
  alongside `strain_ref`/`strain_alt` so the download reflects everything shown.
- Provisional terminal-crossover calling for peakless, gap-masked terminal LOH
  (`CO_TERM_PROBABLE`, rendered `TCO*`, `review` confidence). New rule
  `rule_terminal_loh_gapped_nopeak` (R02d) fires on `H {G:wide} [F]{tel}`: a
  terminal LOH tract reaching the telomere at diploid (2N) depth with no
  chimeric peak on its proximal boundary, where a wide SNP-desert gap (default
  `>= provisional_tco_min_gap_bp = 10000` bp) separates the bounding HET from
  the LOH. A recombination junction inside a gap that wide leaves no read able
  to span it, so no binary peak can form even though the tract is a genuine
  terminal crossover. The wide gap is the positive evidence for the missing
  peak; without it (HET abutting F) the tract stays `UNCATEGORIZED_LOH`, as the
  disabled `rule_terminal_no_peak` (R02b) intended.
- Fused gapped terminal crossovers are now surfaced and enumerated. When R02g
  (`rule_terminal_loh_gapped`) walks a binary-peaked proximal LOH across a wide
  gap to a telomere-reaching tract and the haplotype *switches* across the gap
  (e.g. `REF_fixed -> ALT_fixed`), the event is reported as the new class
  `CO_TERM_GAPPED` (`high` confidence) instead of a single `CO_TERM`. The number
  of fused terminal crossovers (proximal peak-confirmed junction + one per
  internal gap-switch) is carried in a new `n_fused` events-table column and
  rendered on the overview map as `N X TCO*`; the notes enumerate each
  transition. A wide gap that merely splits one *same-state* tract (no switch)
  stays a plain `CO_TERM`.
- Overview-map symbols: removed all `?` marks. `CO_TERM_PROBABLE` is now `TCO*`
  and `AMBIGUOUS(low_coverage)` is now `*`; the asterisk consistently marks a
  gap-inferred junction across the terminal-crossover family (`TCO*`,
  `N X TCO*`). To keep the two gene-conversion review classes distinct without
  a `?`, `GC_ONE_SIDED` is now a bold omicron with a superscript one and
  `GC_UNRESOLVED` a bold omicron with a degree sign.
- Phase-based rescue of `undefined` peaks. When a peak's consensus run pattern
  is a HET-bounded fixed-allele island (e.g. the `REF-HET-ALT-HET` signature a
  broad smoothed peak produces when it straddles an LOH island plus a
  neighbouring tract), `classify_peak_haplotype()` now phases every read
  spanning the island by its left- and right-flank majority allele instead of
  relying on population consensus — which reads HET on both flanks because the
  two reciprocal crossover orientations average out. A switch fraction
  `>= 0.80` is relabeled `internal_crossover` (crossover), `<= 0.20`
  `gene_conversion` (NCO); otherwise the peak stays `undefined`. This uses all
  reads (`full_read_loh`), so non-switching reads stay in the denominator —
  the ratio that separates a crossover from a fixed conversion patch on a het
  background. The island is located in the full-read consensus (not the
  chimeric subset), so only a genuine population-level fixed LOH tract — the
  same signal the LOH HMM sees — triggers a rescue; a fixed tract merely
  abutting a HET region is not misread as a het-bounded island. A rescued
  event's reported footprint is recalculated to that excised island tract
  rather than the broad smoothed peak window or a neighbouring LOH tract the
  motif scanner happened to anchor to. New `phase_call` / `phase_switch_frac`
  columns are surfaced in the peak table and the switch fraction is carried
  into the Recombination Events table. `full_read_loh` is threaded through
  `label_snp_peaks_haplotypes()` / `compute_peak_pairs()`; when absent the
  prior `undefined` behaviour is unchanged.
- Added an interstitial hemizygous-deletion call (`DELETION`, rendered as a
  `Δ` on the overview map). A HET-bounded fixed-allele LOH tract whose
  SNP-site read depth drops below `depth_drop` (default 0.60) of its HET
  flanks is labeled a deletion of the missing homolog rather than a
  copy-neutral LOH tract. Uses the existing SNP-position coverage map only
  (no BAM/CNV/breakpoint modelling), so it is reported at `review`
  confidence. The *lower* of the two flanks is used as the diploid reference,
  so the ratio only falls below threshold when the tract is depth-depressed
  against BOTH flanks — a single anomalously HIGH flank (common for short
  sub-telomeric HET islands, whose repetitive content inflates mapped depth)
  no longer manufactures a false deletion out of a full-depth tract. A
  resolved haplotype-switch junction peak (binary / crossover / gene
  conversion, with real spanning support) also vetoes the call: such a peak
  requires both homologs across the junction, which is incompatible with a
  hemizygous deletion, so the tract is deferred to the recombination rules
  (crossover / gene-conversion). Complements the existing terminal-deletion
  rule (R01).
- `rule_tel_adjacent_het_loh` (R02c, `CO_TERM_PROBABLE`) now recognises a
  subtelomeric MISALIGNMENT pileup interposed between an LOH tract and the
  telomere. Previously the interposed HET had to be within `tel_tol_bp` (5 kb)
  of the chromosome end for the tract to count as terminal; a wider island
  deferred the call to `rule_one_sided_binary` (`GC_ONE_SIDED`) — or, if the
  island's inflated depth dragged the tract's flank ratio below threshold, to a
  false `DELETION`. Yeast subtelomeres are repetitive, so reads from paralogous
  ends pile up there and manufacture a spurious HET island with anomalously
  HIGH depth. Such an island (depth ratio `>= subtel_misalign_depth`, default
  1.4, AND narrower than `subtel_misalign_max_bp`, default 25 kb — the width
  gate keeps a genuine wide diploid arm with globally elevated depth from being
  swallowed) is now treated as artifactual: the LOH tract behind it is called a
  probable terminal crossover (`CO_TERM_PROBABLE`, review confidence) rather
  than a one-sided gene conversion or a deletion. Thresholds calibrated on
  TEL-adjacent HET depth ratios across the test panel (real arms 0.77–1.26;
  thin subtelomeric pileups 1.4–1.9).

## [0.7.0] - 2026-07-07

- Ported the beta-binomial EM + Viterbi LOH HMM to Rcpp/C++ for speed.
- Added aneuploidy detection: per-chromosome ploidy is estimated and shown
  as background shading on the overview plot.
- Extensive chaining-rule work on `loh_chain_analysis.R`: new
  `rule_one_sided_binary` (R11b, `GC_ONE_SIDED`) and `GC_UNRESOLVED` labels,
  gap-aware TEL-LOH chaining, exemptions so self-classifying peaks
  (gene_conversion / crossover / internal_crossover) aren't dropped or
  gated out by coverage/out-of-span checks, collapsing of interrupted or
  single-SNP-flight LOH regions, and disabling terminal-no-peak TCO calls.
- Added a `compound_binary` peak class (REF-ALT-REF-ALT / ALT-REF-ALT-REF
  patterns) that behaves like a binary peak for fusion/chaining but is
  reported separately in `--peak-list` output.
- Peak-fusion fixes: same-tract LOH pairs no longer incorrectly blocked
  from fusion, `peaks_bridge_independent_tracts()` fixed to use the peak
  window instead of the pad, and haplotype labeling moved into
  `compute_peak_pairs()` (simplifying the CLI).
- Added `del_rate_cutoff` as a SNP filtering parameter (default 10%,
  configurable under Advanced Settings).
- Added spanning-read counts (n-reads) to event/peak tables for support.
- Recombination Events tab now lists unresolved LOH regions/peaks as
  "Other Events" instead of silently dropping them; fixed three bugs
  affecting claimed/unclaimed event bookkeeping.
- Interface cleanup: help text on sidebar file inputs, dropped an unused
  legend on the Recombination Events tab, peaks below the qualifying
  height no longer shown in the displayed list, download-button layout
  fix.

## [0.6.0] - 2026-06-09

- Reworked `loh_chain_analysis.R` to handle long LOH tracts with crossovers,
  including CO-TERM / internal-CO classification at the single-peak level.
- Replaced Mclust GMM + RLE with a beta-binomial EM + Viterbi HMM for LOH
  calling; fixed the resulting namespace issue.
- Added LOH table display/output and LOH plots to each overview panel.
- Peak-fusion refactor (binary-only fusions, NA-peak filtering).
- Plot layout fixes.
- Added back the embedded gene-conversion rule and ASC bug fixes.
- Added depth calculation to help identify terminal deletions; peak-fusion
  fix.
- Fixed two event types over-extending their footprint on the chromosome.

## [0.5.0] - 2026-05-21

- First use of Whittaker-smoothed peak analysis.
- RDS download for the main graph and for peak/region plots (replacing
  oversized ggplot object downloads).
- Broke analysis functions out of `app.R` into `chimera_functions.R` so they
  can be sourced without Shiny (enables the CLI).
- Various interface and README updates.

Earlier versions (0.1.0–0.4.9) predate this changelog; see `git log` for
that history.
