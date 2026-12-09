![ChimeraMapR](images/logo.png)

_version 0.9.9_ — coverage map labels high-depth runs `HIGH_DEPTH` (event calls unchanged); see [CHANGELOG](CHANGELOG.md)

An interactive **R Shiny app** for identifying **haplotype switches** in long-read DNA sequencing data, by tracking allele changes across known SNP positions, summarizing where chimeric reads cluster along each chromosome using Whittaker smoothing and peak detection, and classifying the underlying recombination events (crossovers, terminal crossovers, gene conversions) from the resulting LOH structure.

Chimeric reads contain sequence derived from more than one parental chromosome — for example, reads spanning a recombination breakpoint in a hybrid or cross. The app classifies each base call at known biallelic SNP positions as REF or ALT, then uses run-length encoding to detect reads where the allele identity switches and is sustained across multiple consecutive SNPs, marking a transition between parental haplotypes within a single read. A separate chain-analysis stage calls loss-of-heterozygosity (LOH) tracts along each chromosome and combines them with the detected peaks to label each event as a crossover, terminal crossover, gene conversion, or an ambiguous/review case.

The core input is a CSV of per-read base calls at biallelic SNP positions extracted from a BAM alignment file (read ID, base call, mapping quality, strand, and related fields — see [Features](#features) for the full set of required inputs). These bam file features are extracted using the [bamCore](https://github.com/RobertJDReid/bamCore) python app. _ChimeraMapR_ groups these calls by read, flags all reads containing haplotype switches, and plots per-read base calls at known SNP sites. A batch-mode [command-line interface](#command-line-interface) (`chimera_cli.R`) is also available for running the same analysis outside the Shiny app.

---

## Features

- Upload three input files: **read-level SNP calls (CSV)**, **SNP definition file (CSV or VCF)**, and **chromosome sizes (FAI)**
- Accepts SNP definitions as a simple CSV, a plain VCF, or a gzipped VCF (`.vcf.gz`)
- Detects chimeric reads where allele identity switches and is sustained across consecutive SNPs
- Creates an **overview per-chromosome plot** (counts + curve fit + peak markers), with aneuploid chromosomes shaded by estimated ploidy
- Reports a **peak summary table** (positions, boundaries, heights, and haplotype classification)
- Classifies each peak's underlying read pattern (`binary`, `compound_binary`, `gene_conversion`, `internal_crossover`, `undefined`) from the run of REF/ALT calls spanning it. At Minimum Run Length 1, an `undefined` peak is re-typed at run length 2 and keeps that label only if it resolves as a binary edge with at least Min Peak Height reads, so a single flipped SNP inside a tract does not hide the tract's edge. When such a peak is paired with its neighbour, the pair's reads are also re-smoothed at run length 2 before the pair is typed, so one-SNP base errors at both peaks do not make the unconverted homolog look like it switched
- **Peak fusion**: evaluates adjacent peak pairs by shared-read Jaccard similarity and haplotype signature, auto-fusing, flagging for supervised review, or keeping independent as appropriate
- **LOH region calling**: a beta-binomial EM + Viterbi HMM (compiled C++ via Rcpp) segments each chromosome into REF-fixed / ALT-fixed / heterozygous tracts
- **Recombination event classification**: a rule-based chain analysis combines LOH tracts and peak calls to label each event (crossover, terminal crossover, gene conversion, one-sided/ambiguous, etc.) with a confidence level, surfaced in the **Recombination Events** tab
- Generates **per-peak read-level plots** showing all reads intersecting the peak SNP, plus fused-peak plots for post-fusion groups
- Chromosome order follows the input FAI file, preserving the original FASTA sequence order
- __Exports:__
  - Overview plot (PNG/RDS)
  - Peaks table, fused-peak table, peak-pair analysis, and post-fusion summary (CSV)
  - LOH regions table (CSV)
  - Recombination event table (CSV) and chain objects (RDS)
  - Chimeric read IDs (TXT)

Exported read IDs can be used to filter the original alignment file, producing a BAM file of just the chimeric reads for use as a genome browser track.

---

## Installation

### Requirements
- R (recommended: ≥ 4.1)
- A C++ compiler toolchain (Xcode Command Line Tools on macOS, Rtools on Windows, or `build-essential` on Linux) — required to compile the LOH-calling HMM (`src/loh_hmm.cpp`) via Rcpp on first load
- R packages:
  - shiny ≥ 1.12.0
  - data.table ≥ 1.15.0
  - ggplot2 ≥ 3.4.0
  - pracma ≥ 2.4.4
  - R.utils _for some installs_
  - patchwork
  - Matrix
  - Rcpp
  - igraph
  - optparse (only needed to run `chimera_cli.R`)

_note: shiny must be ≥ 1.12.0 to avoid a region selection bug for individual chromosome plots_

Install packages in R:

```r
install.packages(c("shiny", "data.table", "ggplot2", "pracma", "Matrix", "Rcpp", "igraph", "optparse", "patchwork", "R.utils"))
```

**Linux:** the igraph binary needs the GLPK and libxml2 system libraries. On Debian/Ubuntu:

```bash
sudo apt-get install libglpk40 libxml2
```

Without them igraph installs but fails to load, and the events table / chain analysis cannot run.

### Docker (command-line interface)

A `Dockerfile` is included for running the CLI in a Linux container (R 4.5.1, all packages and system libraries preinstalled):

```bash
docker build -t chimeramapr .
docker run --rm -v "$(pwd):/data" chimeramapr \
  -o /data/results/ /data/reads.csv.gz /data/snps.vcf.gz /data/genome.fasta.fai
```

In Windows PowerShell, use `-v "${PWD}:/data"` instead of `$(pwd)`. All paths given to the CLI must be inside the mounted `/data` folder.

---

## Running the app locally (recommended)

```bash
R -e "shiny::runApp('path/to/app.R', launch.browser = TRUE)"
```

or from within R:

```r
shiny::runApp("app.R")
```

On macOS/Linux, `chimera.sh` can be symlinked into a directory on your `PATH` (e.g. `/usr/local/bin/chimera`) to launch the app with a bare `chimera` command from any directory.

---

## Command-line interface

For batch processing without the Shiny UI, `chimera_cli.R` runs the same analysis pipeline from the terminal:

```bash
Rscript chimera_cli.R [options] <read_data> <snp_data> <chr_size.fai>
```

Three positional arguments are required, in order: the **read data** file (`.csv`/`.csv.gz`), the **SNP data** file (`.csv`/`.vcf`/`.vcf.gz`), and the **chromosome size** file (`.fai`).

#### Output flags

These may be combined freely — each flag adds its own file. With none of them given, the default set is `--peak-plot --peak-list --events-table` (three files).

| Flag | In default set | Output |
|---|:---:|---|
| `--peak-plot` | ✓ | Genome-wide overview plot (PNG) |
| `--peak-list` | ✓ | Detected peaks, including haplotype classification, as CSV. Restricted to peaks with a qualifying SNP at or above the minimum peak height (`--min-peak-height`, raised at each SNP by `--min-peak-frac` if set), matching the app's "Peak Summary" table |
| `--events-table` | ✓ | Runs the chain-based caller and writes the final events table as CSV (no intermediate step CSVs) |
| `--overview-rds` | | Overview plot data as RDS, including LOH and events when the chain analysis runs (redraw with `build_overview_plot(readRDS(f))`) |

For example, `--peak-list --peak-plot` writes just the peak CSV and the PNG.

Whenever the chain-based caller runs (`--events-table` or `--chain-all`), a requested `--peak-plot` is rendered from its results, so the PNG carries the LOH band and event annotations. Without the chain caller the PNG shows peaks only.

#### Additional output flags

Layer extra outputs on top of the flags above.

| Flag | Description |
|---|---|
| `--coverage-map` | Also write the per-position coverage table and collapsed coverage segments as CSVs |
| `--chain-all` | Run the chain-based LOH recombination-event caller and write one CSV per pass (steps 0–4). Requires `loh_chain_analysis.R` alongside `chimera_functions.R` |

#### Analysis parameters

| Flag | Default | Description |
|---|:---:|---|
| `-n, --sample-name NAME` | `Sample_01` | Sample name used in output filenames and plot titles |
| `--mapq-cutoff INT` | `20` | Minimum MAPQ value; reads below this are excluded |
| `--baseq-cutoff INT` | `10` | Minimum base quality at the SNP position; calls below this are excluded |
| `--del-rate-cutoff FLOAT` | `0.10` | SNPs where more than this fraction of confidently-mapped reads register a deletion are excluded |
| `--del-block-min-snps INT` | `5` | Consecutive SNPs above `--del-rate-cutoff` needed to treat a run as a hemizygous deletion and exempt it from exclusion |
| `--del-block-min-bp BP` | `500` | Minimum bp span for such a hemizygous-deletion block |
| `--del-block-read-coherence FLOAT` | `0.50` | Minimum fraction of a block's deletion calls that must come from reads deleted across the block, rather than scattered single-position misalignments |
| `--min-run INT` | `2` | Minimum consecutive same-allele calls to count as a run. At `1`, peaks left `undefined` are re-tried at `2` (see the peak classification note above) |
| `--min-loh INT` | `2` | Minimum consecutive same-state SNPs for an LOH run to survive as its own segment; shorter runs between identical flanks are absorbed as flicker. Independent of `--min-run`: `1` lets a single HOM SNP stand as a fixed tract, `2` requires a 2-SNP tract. Renamed from `--min-run-snps` in 0.9.8 |
| `--min-peak-height INT` | `5` | Minimum transition count at a SNP to qualify as a peak. Must be at least 1 |
| `--min-peak-frac FLOAT` | `0.25` | Relative cutoff: a SNP qualifies as a peak when its transition count reaches `max(--min-peak-height, ceiling(FLOAT × spanning depth))`, where spanning depth is the number of reads at that SNP with `--min-run` SNPs on each side (see the note below). Must be between 0 and 1, with a warning above 0.5. `0` disables it |
| `-l, --lambda FLOAT` | `1` | Whittaker smoothing penalty λ (lower = tighter fit) |

> **How `--min-peak-frac` is scaled:** a SNP's transition count only includes reads that cross a junction there with `--min-run` SNPs on each side, so the number of reads that *could* contribute depends on read length and local SNP spacing as well as on depth. The cutoff is therefore scaled to each SNP's own junction-spanning depth, not to total depth. In testing on five samples with 1.1–6.1 kb median read spans, real peaks had a median count of 43–54% of spanning depth, and at `0.25` only peaks below about 10% of spanning depth were removed. A terminal crossover junction on a short-read sample (22 reads, 175× total but 64× spanning) is kept, where a cutoff scaled to total depth would drop it.

#### Chain-analysis tuning parameters

Apply only when `--chain-all` or `--events-table` is used.

| Flag | Default | Description |
|---|:---:|---|
| `--tel-tol KB` | `5` | Telomere tolerance in kb |
| `--merge-gap KB` | `5` | Same-state NA-gap merge threshold in kb |
| `--min-span INT` | `3` | Minimum spanning reads required for a read-based chain call |
| `--peak-pad BP` | `200` | Peak association padding in bp; a peak is attached to a token junction if its SNP position falls within this distance of the token boundary |

#### Output path

| Flag | Default | Description |
|---|:---:|---|
| `-o, --output PATH` | _cwd_ | Output file path or directory. If a directory (or omitted), dated filenames are auto-generated (`.png`, `_peaks.csv`, `_events.csv`, `_overview.rds`). A file path is used verbatim when exactly one output is selected; with several it is treated as a name stem and each output gets its own suffix |

Run `Rscript chimera_cli.R --help` for the same list from the terminal.

---

## Input files

### 1) Read Data File (CSV / GZ)

Output from `bamCore.py` is used for read data at SNP positions. Gzipped files can be read without unzipping.

Required columns:

| Column | Description |
|---|---|
| `chrom` | Chromosome name |
| `pos` | Position on chromosome |
| `read_id` | Unique read identifier |
| `call` | Base call at this position |
| `mapq` | Read mapping quality score |
| `base_qual` | Base quality score at this position |
| `is_del` | Deletion flag (rows with `is_del == 1` are filtered out) |

Typical origin: per-read SNP pileups generated from minimap2 + bcftools or pysam.

---

### 2) SNP Definition File (CSV or VCF)

Defines which base is REF and which is ALT at each SNP position. Two formats are accepted:

#### Option A: CSV

A plain CSV with the following required columns:

| Column | Description |
|---|---|
| `CHROM` | Chromosome name |
| `POS` | Position on chromosome |
| `REF` | Reference allele |
| `ALT` | Alternate allele |

#### Option B: VCF (plain or gzipped)

Standard VCF format (v4.x) is accepted, including gzipped `.vcf.gz` files. The app automatically detects the format from the file extension. Only biallelic SNP sites are used — indels, multi-allelic sites, and any site where REF or ALT is not a single nucleotide are silently skipped.

VCF files can be generated directly from bcftools:

```bash
bcftools mpileup -f reference.fasta sample.bam | bcftools call -mv -Oz -o variants.vcf.gz
```

---

### 3) Chromosome Size File (FAI)

Standard FASTA index format generated by `samtools faidx`. Only the first two columns are used:

| Column | Description |
|---|---|
| column 1 | Chromosome name |
| column 2 | Chromosome length (bp) |

Chromosomes are displayed in the order they appear in this file, which matches the order of sequences in the original FASTA.

Generate with:

```bash
samtools faidx reference.fasta
```

---

## Analysis parameters

All parameters are set in the sidebar panel before running the analysis.

| Parameter | Default | Description |
|---|---|---|
| **Sample Name** | _(blank)_ | REF strain label used in exported file names and LOH band legends |
| **ALT Strain Name** | _(blank)_ | Optional ALT strain label for LOH band legends; generic REF/ALT labels are used if blank |
| **Minimum Run Length** | `2` | Minimum number of consecutive same-allele calls required to count as a sustained run. Increase for noisier or lower-coverage data. At 1, peaks left undefined are re-tried at 2 and kept only as binary edges |
| **Minimum Peak Height** | `5` | Minimum chimeric read count for a peak to be reported. Acts as a floor when the fractional cutoff below is set. Must be at least 1 |
| **Min Peak Height (fraction of spanning depth)** | `0.25` | Relative cutoff: a SNP qualifies as a peak when its count reaches max(Minimum Peak Height, ceiling(fraction × spanning depth)), where spanning depth is the number of reads at that SNP with Minimum Run Length SNPs on each side (see the note under [Analysis parameters](#analysis-parameters)). Must be between 0 and 1, with a warning above 0.5. `0` disables it |

### Advanced settings

Collapsed by default in the sidebar; also exposed as `chimera_cli.R` flags.

| Parameter | Default | Description |
|---|---|---|
| **Minimum MAPQ Value** | `20` | Minimum mapping quality score; reads below this threshold are excluded |
| **Base Quality Minimum** | `10` | Minimum base quality score at the SNP position; calls below this are excluded |
| **Max Local Deletion Rate** | `0.10` | SNPs where more than this fraction of confidently-mapped reads register a deletion (rather than a base call) are excluded — typically a sign of a nearby repeat/homopolymer destabilizing alignment |
| **Hemizygous Deletion Block: Min SNPs** | `5` | A real hemizygous deletion trips the cutoff above at every SNP it spans, so the plain filter would erase the evidence for it. A run of at least this many consecutive over-cutoff SNPs, spanning at least 500 bp, whose deletion calls come consistently from the same reads, is kept instead of excluded. Raise to disable the exemption |
| **Hemizygous Deletion Block: Min Read Coherence** | `0.50` | Fraction of a block's deletion calls that must come from reads deleted across the whole block, rather than scattered single-position misalignments |
| **Whittaker Lambda (λ)** | `1` | Smoothness penalty for the Whittaker smoother. Lower = tighter fit (preserves sharp peaks); higher = smoother curve |
| **Jaccard Threshold for Auto-Fusion** | `0.20` | Minimum Jaccard index of peak-associated reads to trigger automatic peak fusion |
| **Telomere Tolerance (Kb)** | `5` | LOH regions within this distance of a chromosome end are treated as terminal |
| **Same-State Merge Gap (Kb)** | `5` | NA gaps smaller than this between two same-state LOH runs are merged |
| **Min Spanning Reads for Read Call** | `3` | Minimum spanning reads required to make a read-based event call; below this, the result is Ambiguous |
| **Peak Association Padding (bp)** | `200` | A peak is attached to a token junction if its SNP position falls within this distance of the token boundary |
| **NCO-GC Homogeneity Fraction** | `0.80` | Fraction of spanning reads that must share the return pattern (e.g. REF-ALT-REF) to call a non-crossover gene conversion (NCO-GC) |

---

## Example input files

The following minimal examples illustrate the expected format of each input file. These are intentionally small and suitable for testing that the app runs end-to-end.

### Example 1: Read-level SNP calls (`example_reads.csv`)

```csv
chrom,pos,read_id,call,mapq,base_qual,is_del
S288C_chrI,1001,readA,A,60,35,0
S288C_chrI,1005,readA,G,60,34,0
S288C_chrI,1001,readB,A,55,30,0
S288C_chrI,1005,readB,A,55,31,0
S288C_chrI,1010,readB,G,55,33,0
S288C_chrI,1001,readC,G,48,29,0
S288C_chrI,1005,readC,G,48,32,0
S288C_chrI,1010,readC,G,48,30,0
```

In this example:
- `readA` switches from REF→ALT across SNPs (chimeric)
- `readB` switches from REF→ALT (chimeric)
- `readC` is consistently ALT (not chimeric)

### Example 2a: SNP definition table as CSV (`example_snps.csv`)

```csv
CHROM,POS,REF,ALT
S288C_chrI,1001,A,G
S288C_chrI,1005,A,G
S288C_chrI,1010,A,G
```

### Example 2b: SNP definition table as VCF (`example_snps.vcf`)

```
##fileformat=VCFv4.2
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
S288C_chrI	1001	.	A	G	.	.	.
S288C_chrI	1005	.	A	G	.	.	.
S288C_chrI	1010	.	A	G	.	.	.
```

Both formats define the same REF/ALT alleles at each SNP position. The app detects the format automatically from the file extension.

### Example 3: Chromosome sizes (`example_genome.fai`)

```tsv
S288C_chrI	230218	6	60	61
```

Only the first two columns are used; additional `.fai` columns are ignored.

---

## Analysis overview

1. **Allele classification** — each base call is classified as REF, ALT, or OTHER by joining to the SNP definition file. Calls are first filtered by MAPQ, base quality, and local deletion-rate cutoffs
2. **Chimeric read detection** — run-length encoding identifies reads with sustained allele switches across consecutive SNP positions
3. **SNP-wise coverage** — chimeric reads are counted at each SNP position across all chromosomes
4. **Whittaker smoothing** — a smoothed curve is fit per chromosome
5. **Peak detection** — `pracma::findpeaks` identifies peaks in the smoothed signal above the user-defined minimum height, each classified by its underlying REF/ALT run pattern (`binary`, `compound_binary`, `gene_conversion`, `internal_crossover`)
6. **Peak fusion** — adjacent peaks are evaluated by shared-read Jaccard similarity and haplotype signature, then auto-fused, flagged for supervised review, or left independent
7. **LOH calling** — a beta-binomial EM + Viterbi HMM segments each chromosome into REF-fixed, ALT-fixed, and heterozygous tracts; chromosome-wide ploidy is estimated to flag aneuploid chromosomes
8. **Recombination event classification** — a rule-based chain analysis combines LOH tracts with (fused) peak calls to label each event as a crossover, terminal crossover, gene conversion, or an ambiguous/review case, with a confidence level
9. **Visualization** — per-peak and fused-peak plots show all chimeric reads spanning each event, coloured by REF (blue) vs ALT (red)

---

## Outputs

| File | Format | Description |
|---|---|---|
| Overview plot | PNG / RDS | Per-chromosome read counts with fitted curve, peak markers, LOH band, event symbols and aneuploidy shading; the RDS holds the data to redraw it with `build_overview_plot()`, including the Whittaker curve fits and per-chromosome λ |
| Peak table / fused-peak table | CSV | Peak positions, boundaries, heights, and haplotype classification for all chromosomes |
| Peak-pair analysis / post-fusion summary | CSV | Jaccard scores and fusion decisions; blended pre/post-fusion peak classification |
| LOH regions | CSV | REF-fixed / ALT-fixed / heterozygous tract boundaries per chromosome |
| Recombination event table | CSV | Called events (crossover, terminal crossover, gene conversion, ambiguous, etc.) with confidence level |
| Chain objects | RDS | Intermediate chain-analysis objects for the Recombination Events tab |
| Chimeric read IDs | TXT | One read ID per line, for use with `samtools view -N` |

#### Read-support columns in the event table

`n_support` is the headline read count for a call, but different rules count different things. `support_kind` says which, and five more columns give the separate lines of read evidence:

| Column | Meaning |
|---|---|
| `support_kind` | What `n_support` counts (see below). `none` when `n_support` is NA |
| `n_junction_L`, `n_junction_R` | Reads at the event's left / right junction: the junction peak's own count (switching reads for a binary peak, conversion-pattern reads for a gene_conversion peak). NA where there is no peak, e.g. the telomeric side of a terminal event |
| `n_tract_switch` | Reads crossing both junctions of the tract on different homologs either side (crossover outcome) |
| `n_tract_return` | Reads crossing both junctions on the same homolog either side, carrying the tract allele across it (NCO outcome) |
| `n_tract_parental` | Reads carrying the tract allele on both flanks and across it, with no switch. Counts against a crossover |

The three `n_tract_*` columns are NA when the call has no single tract (or run / block) or no full-read LOH table was available.

**Peak-only events** (`evidence = peak_only`: `NCO_GC_subres`, `CO_GC_subres`, `CROSSOVER_NO_TRACT`) have no tract, so the columns are filled from the reads spanning the site instead: those with at least 2 SNPs on each side. Each side reaches `tract_flank_bp`, or further to take in the nearest `peak_flank_snps` (5) SNPs, and stops at the ends of the HET token holding the event. With fewer than `outcome_min_reads` (4) spanning reads, the columns stay empty.

- Conversions: `n_tract_return` is the peak's own supporting reads (= `n_support`) and `n_tract_parental` is the remaining spanning reads. A conversion on one homolog shows in about half of them. A share below `peak_min_share` (0.30) caps the call at review.
- Crossovers: `n_tract_switch` and `n_tract_parental` are the spanning reads that switch homolog or keep it. A switched share below `co_min_recomb_frac` (0.5) caps the call at review.
- The notes give the count and share.
- `n_junction_L` / `n_junction_R` are left empty for a single peak, whose count is already `n_support`.

**Two binary junction peaks whose pair cannot be typed** (`pair_edge:ambiguous`, `pair_edge:unresolvable`, `pair_edge:independent_events`, fewer than `min_span` pair reads (`low_coverage`), or the peaks never paired) take their call from the reads crossing the whole tract, by the same tests as the tract-read rule: enough spanning reads must be informative (`tract_read_min_frac`) and the informative ones must agree (`homog_frac`). Returns give NCO_GC and switches CO_GC (`support_kind` `tract_return` / `tract_switch`, and the notes name the pair outcome). Otherwise the call stays AMBIGUOUS or GC_UNRESOLVED.

A gene_conversion or internal_crossover peak with fewer than `min_span` supporting reads makes no event and stays in the unclaimed peaks (`low_peak_support`).

`support_kind` values:

- **Peak window**: `junction_switch` (reads switching across one junction peak), `gc_pattern` (reads showing flank–tract–flank), `snp_boundary` (chimeric reads with a run boundary at an untyped peak's SNP), `phase_switch` / `phase_return` (an undefined peak rescued by read phasing: switching reads for a crossover, returning reads for an NCO), `pair_spanning` (classifiable reads across a peak pair, whichever way they voted)
- **Combined peaks**: `sum:<kinds>` (two junction counts added) or `min:<kinds>` (the smaller of them)
- **Tract**: `tract_switch`, `tract_return`, `tract_mixed` (switch + return), `tract_spanning` (every read crossing both junctions, informative or not), `parental`
- **Other**: `deletion` (reads deleted across the tract), `unphased_shared` (reads crossing both junctions of a fragment with no phase information), `state_reads` (reads carrying a sub-floor fragment's allele)

Calls whose kind is `tract_switch`, `tract_return`, `tract_mixed` or `parental` are rated on `tract_read_high_min` rather than the per-class rule.

---

## Reading the overview plot

Symbols and markings drawn on the genome-wide overview plot (`build_overview_plot()` in `chimera_functions.R`).

### Recombination event symbols

Event symbols are drawn in bold just below the LOH band, centred on the bp midpoint of each event's span. They come from `EVENT_SYMBOL_MAP` in `chimera_functions.R`; event classes not in the map are not drawn.

| Symbol | Event class(es) | Meaning |
|---|---|---|
| ✖ | `CO_GC` | Crossover with an associated gene conversion tract |
| ✖ | `CO_GC_subres` | Crossover with a conversion tract too short for the LOH map (some flanking SNPs show a fixed call) |
| ✖ | `CROSSOVER_NO_TRACT` | Crossover with no detectable tract (all flanking SNPs HET); called from peak evidence alone |
| Ο | `NCO_GC` | Non-crossover gene conversion |
| Ο | `NCO_GC_subres` | Non-crossover gene conversion with no flanking LOH tract (below LOH resolution) |
| Ο | `NCO_GC_in_terminal` | Non-crossover gene conversion sitting inside a terminal LOH tract |
| Ο° | `GC_UNRESOLVED` | Confirmed gene-conversion tract (LOH flanked by two binary peaks), but NCO vs CO can't be determined |
| Ο¹ | `GC_ONE_SIDED` | One confirmed binary junction peak; the other boundary has no peak at all |
| ΟΟ | `DOUBLE_GC` | Two NCO gene conversions resolved within one token |
| TCO | `CO_TERM` | Terminal crossover (LOH running to the telomere) |
| TCO* | `CO_TERM_PROBABLE` | Provisional terminal crossover; its only junction is gap-masked (no peak) |
| N X TCO* | `CO_TERM_GAPPED` | N terminal crossovers fused across a SNP gap; the * marks the junction(s) inferred from the gap (falls back to plain "TCO*" if no count is available) |
| 2 X TCO | `TCO_CAPTURED_TCO` | A terminal crossover laid over an earlier terminal crossover |
| 2 X TCO* | `TCO_CAPTURED_TCO_PROBABLE` | Provisional terminal crossover over an earlier terminal crossover; the inner tract's proximal junction is gap-masked (no peak), so only the distal junction is peak-backed (review) |
| Δ | `TERMINAL_DELETION` | Terminal deletion |
| Δ | `DELETION` | Interstitial hemizygous deletion (HET-bounded, about half depth) |
| * | `AMBIGUOUS(low_coverage)` | Too few spanning reads to make a call (fewer than `min_span` = 3); shown as a marker for manual review |

### Other markings

| Mark | Meaning |
|---|---|
| Small black open circles | Read coverage at each SNP (y = number of reads) |
| Large pale-green filled circles with a black ring | SNPs inside a detected chimeric-read peak |
| Grey line | Uniform-coverage fit for each chromosome |
| Blue band under the x-axis | REF-fixed LOH (labelled with the REF strain name) |
| Red band under the x-axis | ALT-fixed LOH (labelled with the ALT strain name) |
| Pale yellow panel background, black border | Chromosome estimated at less than 2N ("<2N" in the legend) |
| Pale lilac panel background, black border | Chromosome estimated at more than 2N (">2N" in the legend) |
| White panel background | Diploid (2N) chromosome |
| Thin red vertical gridlines | Major x breaks |
| Thin black vertical gridlines | Minor x breaks, every 100 kb |

The same key is also available as [`OVERVIEW_PLOT_KEY.md`](OVERVIEW_PLOT_KEY.md).

---

## To do

- [ ] **Allele-ratio calibration** — measure genome-wide REF/ALT read balance and use it to correct for allele-specific mapping or sequencing bias, as a cross-check for ploidy, LOH and deletion calls (after COmapper's Col/Ler ratio correction)
- [ ] **Per-molecule frequency mode** — for pooled meiotic products (spores or gametes) rather than a clonal isolate, report switching molecules per Gb and per parental molecule, without requiring several reads to support each event as peak calling does

---

## License

MIT License © 2026 Robert J. D. Reid

Contributions welcome.
