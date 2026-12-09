# =============================================================================
#  chimera_functions.R
#  Pure analysis functions for ChimeraMapR.
#
#  No Shiny dependency — safe to source from app.R or any CLI/batch script.
#
#  Main entry point:
#    results <- run_chimera_analysis(read_path, snp_path, fai_path, ...)
#
#  Plot builder (used by both the Shiny download handler and the CLI):
#    p <- build_overview_plot(results)
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(pracma)
  library(ggplot2)
  library(Matrix)
  library(Rcpp)
  if (requireNamespace("igraph", quietly = TRUE)) library(igraph)
})

APP_VERSION <- "0.9.9"

# -----------------------------------------------------------------------------
#  Compile the beta-binomial EM + Viterbi HMM (src/loh_hmm.cpp), used by
#  compute_loh_map() below. Located relative to this file — not getwd() —
#  so this works whether sourced from app.R (cwd = app dir), chimera_cli.R
#  (may run via a PATH symlink from any directory), or an Rmd.
# -----------------------------------------------------------------------------
.chimera_script_dir <- local({
  for (i in rev(seq_len(sys.nframe()))) {
    of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of, mustWork = FALSE)))
  }
  getwd()
})
#  Parallel runs from a fresh checkout race on the shared dylib cache (one
#  process loads a token/.so another is still writing), so compiling is
#  serialised with an atomic mkdir lock: the first process builds, the rest
#  wait and then load the warm cache. A lock older than 10 min is treated as
#  left behind by a killed process. A cache already corrupted by an earlier
#  race is wiped and rebuilt once.
local({
  cpp_file  <- file.path(.chimera_script_dir, "src", "loh_hmm.cpp")
  cache_dir <- file.path(.chimera_script_dir, "src", ".rcpp_cache")
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  lock_dir  <- file.path(cache_dir, ".compile.lock")
  repeat {
    if (dir.create(lock_dir, showWarnings = FALSE)) break
    age <- as.numeric(difftime(Sys.time(), file.mtime(lock_dir), units = "secs"))
    if (!is.na(age) && age > 600) unlink(lock_dir, recursive = TRUE)
    else Sys.sleep(0.5)
  }
  on.exit(unlink(lock_dir, recursive = TRUE), add = TRUE)
  ok <- tryCatch({ sourceCpp(cpp_file, cacheDir = cache_dir, env = globalenv()); TRUE },
                 error = function(e) e)
  if (!isTRUE(ok)) {
    message("Rebuilding Rcpp cache after load failure: ", conditionMessage(ok))
    unlink(setdiff(list.files(cache_dir, full.names = TRUE, all.files = TRUE,
                              no.. = TRUE), lock_dir), recursive = TRUE)
    sourceCpp(cpp_file, cacheDir = cache_dir, env = globalenv())
  }
})

# -----------------------------------------------------------------------------
#  Whittaker smoother
#  y      : numeric vector (the signal to smooth)
#  lambda : smoothness penalty — smaller = tighter fit, larger = smoother
#  d      : penalty derivative order (2 = standard, penalises curvature)
#
#  Eilers PHC (2003). A perfect smoother. Anal Chem 75(14):3631-3636.
#  doi:10.1021/ac034173t
#
#  Solves (I + lambda * D'D) z = y with sparse matrices. Algebraically
#  identical to pracma::whittaker() and (for d = 2) ptw::whit2(); both agree
#  to ~1e-14. pracma's is dense, so it is O(n^2) in memory and ~1000x slower
#  by n = 4000 — unusable at chromosome-scale SNP counts, hence this version.
# -----------------------------------------------------------------------------
whittaker <- function(y, lambda = 1, d = 2) {
  n <- length(y)
  if (n < d + 2L) return(y)
  E <- Matrix::Diagonal(n)
  D <- Matrix::diff(E, differences = d)
  as.numeric(Matrix::solve(E + lambda * Matrix::t(D) %*% D, y))
}


# -----------------------------------------------------------------------------
#  RLE helper — returns per-position run lengths for a vector x
# -----------------------------------------------------------------------------
rle_helper <- function(x) {
  r  <- rle(x)[[1]]
  rn <- rep(r, r)
  rn
}


# -----------------------------------------------------------------------------
#  File loaders
# -----------------------------------------------------------------------------

#' Load read data CSV (plain or gzipped)
load_read_data <- function(path) {
  fread(path)
}

# -----------------------------------------------------------------------------
#  split_alignment_units()
#
#  Rewrites read_id so each id names one contiguous alignment of a read rather
#  than the read as a whole. Every downstream step reads a read_id as one
#  molecule traversing the genome in order -- the chimeric-read RLE, the peak
#  classifier's zones, count_tract_junction_reads()'s "same homolog on both
#  flanks" -- and that only holds within a single alignment.
#
#  A long read commonly aligns in pieces on the SAME chromosome: a primary
#  record plus supplementary ones. Grouping by (read_id, chrom) splices them
#  back into one allele sequence and lets a run span the seam, the within-
#  chromosome counterpart of the cross-chromosome seam that grouping fixed. On
#  YPD_sup S288C_chrV the SK1 homolog's reads align up to 32,325, then resume
#  as a supplementary at 34,368 (read e66f429b: read_pos 20,468 -> 228). The
#  REF calls at 32,313/32,325 made each read ALT-REF-ALT across the gap: 26
#  "returns" behind an NCO_GC over what is an alignment break.
#
#  What makes a seam dangerous is the SNPs it skips: the read holds no call
#  there, yet the splice lets it be read as having traversed them. Same-strand,
#  non-overlapping pieces are therefore rejoined when either
#    * the read provably runs straight through -- read_pos advances in step
#      with the reference across the junction (within max(join_tol_bp,
#      join_tol_frac * gap)) -- so it is one molecule whatever the aligner did;
#    * or the seam skips no SNP position, so the spliced allele sequence is
#      exactly what an unbroken alignment would have given.
#  Everything else stays split: a discontinuous seam that skips SNPs (a hard-
#  clipped supplementary restarts read_pos near 0, so its continuity cannot be
#  shown -- the chrV case above skips five), a strand flip (foldback read), or
#  pieces overlapping on the reference. Splitting every seam instead cost
#  10-20% of read support genome-wide on the RAD5 panel, almost all at seams
#  between adjacent SNPs where nothing can be fabricated.
#
#  "SNP position" means any position present in read_data for the chromosome,
#  i.e. the pileup's own site list.
#
#  Records are recovered from the columns present: flag separates primary from
#  supplementary and strand from strand; within one flag, read_pos falling back
#  marks a new record. Rows without read_pos (deletions) inherit the record of
#  the nearest preceding call. Inputs lacking read_pos split on flag alone and
#  rejoin only at seams that skip no SNP; inputs lacking flag are returned
#  unchanged.
#
#  The first unit keeps the original id; later ones get "#2", "#3", ... in
#  reference order.
# -----------------------------------------------------------------------------
split_alignment_units <- function(read_data, join_tol_bp = 200L,
                                  join_tol_frac = 0.20) {
  if (!all(c("read_id", "chrom", "pos", "flag") %in% names(read_data)))
    return(read_data)
  has_rp <- "read_pos" %in% names(read_data)

  rd <- copy(read_data)
  rd[, .ord := .I]
  if (!has_rp) rd[, read_pos := NA_integer_]
  setorder(rd, read_id, chrom, flag, pos)

  # Records: a flag change, or read_pos stepping backwards within one flag.
  rd[, .rp := nafill(nafill(as.numeric(read_pos), "locf"), "nocb"),
     by = .(read_id, chrom, flag)]
  rd[, .rec := {
    back <- c(FALSE, !is.na(.rp[-1]) & !is.na(.rp[-.N]) & .rp[-1] < .rp[-.N])
    cumsum(back)
  }, by = .(read_id, chrom, flag)]

  rec <- rd[, .(start = min(pos), end = max(pos),
                rp_first = .rp[1], rp_last = .rp[.N]),
            by = .(read_id, chrom, flag, .rec)]
  # Only reads with more than one record on a chromosome need any work.
  rec[, n_rec := .N, by = .(read_id, chrom)]
  multi <- rec[n_rec > 1L]
  if (nrow(multi) == 0L) {
    if (!has_rp) rd[, read_pos := NULL]
    setorder(rd, .ord)
    rd[, c(".ord", ".rp", ".rec") := NULL]
    return(rd[])
  }

  # Rank of each site along its chromosome, to count the SNPs a seam skips.
  sites <- unique(rd[, .(chrom, pos)])
  setorder(sites, chrom, pos)
  sites[, rank := seq_len(.N), by = chrom]
  multi[sites, on = .(chrom, start = pos), rank_start := i.rank]
  multi[sites, on = .(chrom, end   = pos), rank_end   := i.rank]

  setorder(multi, read_id, chrom, start)
  multi[, strand_bit := bitwAnd(flag, 16L)]
  multi[, unit := {
    gap      <- start[-1] - end[-.N]
    drp      <- rp_first[-1] - rp_last[-.N]
    skipped  <- rank_start[-1] - rank_end[-.N] - 1L
    in_step  <- has_rp & !is.na(drp) &
                abs(drp - gap) <= pmax(join_tol_bp, join_tol_frac * gap)
    joins    <- strand_bit[-1] == strand_bit[-.N] & gap > 0 &
                (in_step | skipped == 0L)
    cumsum(c(TRUE, !joins))
  }, by = .(read_id, chrom)]

  rd[multi, on = .(read_id, chrom, flag, .rec), .unit := i.unit]
  rd[multi[unit > 1L], on = .(read_id, chrom, flag, .rec),
     read_id := paste0(read_id, "#", i.unit)]

  if (!has_rp) rd[, read_pos := NULL]
  setorder(rd, .ord)
  rd[, c(".ord", ".rp", ".rec", ".unit") := NULL]
  rd[]
}

#' Load SNP data — auto-detects VCF (.vcf, .vcf.gz) vs plain CSV.
#' Returns a data.table with columns: CHROM, POS, REF, ALT  (+ QUAL for VCF)
load_snp_data <- function(path) {
  is_vcf <- grepl("\\.vcf(\\.gz)?$", tolower(path))

  if (is_vcf) {
    dt <- fread(
      path,
      sep       = "\t",
      skip      = "#",
      col.names = c("CHROM", "POS", "ID", "REF", "ALT",
                    "QUAL", "FILTER", "INFO", "FORMAT", "DET")
    )
    # Keep only biallelic SNPs (single-character REF and ALT)
    dt <- dt[nchar(REF) == 1 & nchar(ALT) == 1,
             .(CHROM, POS = as.integer(POS), REF, ALT, QUAL)]
  } else {
    dt <- fread(path)
    dt <- dt[, .(CHROM, POS, REF, ALT)]
  }
  dt
}

#' Load chromosome size from a FASTA index (.fai).
#' Returns a data.table with columns: CHROM, length
#' Stops with a readable message when given the FASTA itself (it sits beside
#' its .fai with nearly the same name) or any file without name + length.
load_chr_size <- function(path) {
  first <- readLines(path, n = 1L, warn = FALSE)
  if (length(first) && startsWith(first, ">"))
    stop("Chromosome size file looks like a FASTA (first line starts with '>'). ",
         "Select its .fai index instead (made by: samtools faidx <fasta>).",
         call. = FALSE)
  dt <- fread(path, header = FALSE)
  if (ncol(dt) < 2L || !is.numeric(dt[[2]]))
    stop("Chromosome size file is not a .fai index: expected tab-separated ",
         "sequence name and length in the first two columns.", call. = FALSE)
  setnames(dt, 1:2, c("CHROM", "length"))
  dt[, .(CHROM, length)]
}

# -----------------------------------------------------------------------------
#  Chromosome order and labels
#
#  References name chromosomes many ways -- S288C_chrXVI, chrXVI, XVI, Chr16,
#  chr16, NC_001148.4, chrA -- and the FASTA itself may be sorted by name or
#  by length. order_chromosomes() puts them in chromosome-number order:
#
#  1. Each name is cut to an id: the text after its last "chr" / "chrom" /
#     "chromosome" word, up to the next "_" "." "|" or ":"; for a name with no
#     such word, the name minus the prefix and suffix that all such names
#     share (NC_001133.9 -> 001133.9). A shared prefix or suffix is backed off
#     so it never ends inside a numeral (chrXI + chrXII share "chrXI", not
#     the prefix to cut).
#  2. Ids are read as Roman numerals (I-XCIX), Arabic numbers (16, 016,
#     001148.4) or single capital letters (A-Z). One scheme is chosen for the
#     whole set -- the one that reads the most ids, ties going Roman > Arabic
#     > letter -- so I, V and X are never letters in a Roman genome, nor C or M
#     numerals in a lettered one. A trailing lowercase letter (XIIa, XIIb)
#     orders after the bare number.
#  3. Read names come first in number order, grouped by the text before the
#     chr word (S288C_chr* then SK1_chr* in a two-genome reference, groups in
#     FASTA order). Names the scheme cannot read follow in FASTA order, and
#     organelle / plasmid sequences (mt, chrM, mitochondrion, 2-micron) last.
#
#  When fewer than two names read under any scheme the FASTA order is kept.
# -----------------------------------------------------------------------------
CHROM_ORGANELLE_RE <- "(?i)^(m|mt|mtdna|mito.*|chrm|2[-_]?micron|2u|2mu|plasmid.*)$"

# Longest prefix shared by every string in x, backed off past any trailing
# capitals / digits so it cannot end inside a Roman or Arabic numeral.
shared_chrom_prefix <- function(x) {
  if (length(x) < 2) return("")
  n <- min(nchar(x))
  k <- 0L
  while (k < n && length(unique(substr(x, k + 1L, k + 1L))) == 1L) k <- k + 1L
  sub("[A-Z0-9]+$", "", substr(x[1], 1L, k))
}

order_chromosomes <- function(chroms) {
  chroms <- unique(as.character(chroms))
  n <- length(chroms)
  if (n < 2) return(chroms)

  # 1. ids, plus the text before the chr word as a group label
  m <- regmatches(chroms, regexec("(?i)^(.*)(?:chromosome|chrom|chr)[_. -]?(.+)$",
                                  chroms, perl = TRUE))
  has_word <- lengths(m) == 3L
  group    <- ifelse(has_word, vapply(m, `[`, "", 2L), "")
  rest     <- ifelse(has_word, vapply(m, `[`, "", 3L), chroms)
  if (sum(!has_word) >= 2) {
    bare   <- rest[!has_word]
    pre    <- shared_chrom_prefix(bare)
    rev_s  <- function(s) vapply(strsplit(s, ""), function(ch) paste(rev(ch), collapse = ""), "")
    # Shared suffix: the prefix of the reversed names, reversed back (its
    # back-off then trims the suffix's leading capitals / digits).
    suf    <- rev_s(shared_chrom_prefix(rev_s(bare)))
    bare   <-substr(bare, nchar(pre) + 1L, nchar(bare) - nchar(suf))
    rest[!has_word] <- bare
  }
  organelle <- grepl(CHROM_ORGANELLE_RE, rest, perl = TRUE)
  id <- ifelse(has_word, sub("[_.|:].*$", "", rest), rest)

  # 2. read ids under each scheme
  roman_m  <- regmatches(id, regexec("^((?:XC|XL|L?X{0,3})(?:IX|IV|V?I{0,3}))([a-z]?)$",
                                     id, perl = TRUE))
  roman_v  <- vapply(roman_m, function(g) if (length(g) == 3L && nzchar(g[2]))
    as.integer(utils::as.roman(g[2])) else NA_integer_, 0L)
  arabic_m <- regmatches(id, regexec("^0*([0-9]+)(?:\\.[0-9]+)?([a-z]?)$", id))
  arabic_v <- vapply(arabic_m, function(g) if (length(g) == 3L)
    as.numeric(g[2]) else NA_real_, 0)
  letter_v <- ifelse(grepl("^[A-Z]$", id), match(id, LETTERS), NA_integer_)
  suffix   <- function(mm) vapply(mm, function(g) if (length(g) == 3L) g[3] else "", "")

  ok <- !organelle
  counts <- c(roman  = sum(!is.na(roman_v)  & ok),
              arabic = sum(!is.na(arabic_v) & ok),
              letter = sum(!is.na(letter_v)))
  if (max(counts) < 2) return(chroms)
  scheme <- names(counts)[which.max(counts)]
  value  <- switch(scheme, roman = roman_v, arabic = arabic_v, letter = letter_v)
  sfx    <- switch(scheme, roman = suffix(roman_m), arabic = suffix(arabic_m),
                   letter = rep("", n))
  # A lone "M" is mitochondrial except in a lettered genome (C. glabrata chrM).
  if (scheme == "letter") organelle <- organelle & id != "M"
  value[organelle] <- NA

  # 3. read names by group then number; unread names; organelles last
  tier <- ifelse(organelle, 2L, ifelse(is.na(value), 1L, 0L))
  grp  <- match(group, unique(group))
  chroms[order(tier, ifelse(tier == 0L, grp, 0L), value, sfx, seq_len(n))]
}

# Wraps chromosome names for facet strips: lines of at most `width`
# characters, broken after "_" "-" "." "|" ":" or before a chr word
# (S288C_chrXVI -> "S288C_" / "chrXVI"). A trailing break character and a
# 1-2 character piece may overrun `width` rather than sit on a line alone
# (NC_001133.9 stays whole). A piece longer than `width` with no break point
# is split hard.
wrap_chrom_label <- function(x, width = 10L) {
  fit_len <- function(s) nchar(sub("[_.|:-]$", "", s))
  vapply(as.character(x), function(s) {
    if (is.na(s) || fit_len(s) <= width) return(s)
    marked <- gsub("([_.|:-])", "\\1\001", s)
    marked <- gsub("(?<=[^\001])(?=(?i:chr))", "\001", marked, perl = TRUE)
    pieces <- strsplit(marked, "\001", fixed = TRUE)[[1]]
    pieces <- unlist(lapply(pieces[nzchar(pieces)], function(p) {
      if (fit_len(p) <= width) return(p)
      starts <- seq(1L, nchar(p), width)
      substring(p, starts, pmin(starts + width - 1L, nchar(p)))
    }))
    lines <- pieces[1]
    for (p in pieces[-1]) {
      last <- length(lines)
      if (fit_len(paste0(lines[last], p)) <= width || fit_len(p) <= 2L)
        lines[last] <- paste0(lines[last], p)
      else lines <- c(lines, p)
    }
    paste(lines, collapse = "\n")
  }, "", USE.NAMES = FALSE)
}


# -----------------------------------------------------------------------------
#  find_hemizygous_del_blocks()
#
#  Separates a genuine hemizygous deletion from the alignment artifacts that
#  the local-deletion-rate QC filter is meant to remove.
#
#  Both produce the same per-SNP signature — a high fraction of MAPQ-passing
#  reads registering a deletion instead of a base call — so del_frac alone
#  cannot tell them apart, and the plain filter therefore discards exactly the
#  positions that carry the evidence for a real deletion. The two differ in
#  how those deletion calls are distributed:
#
#    artifact  — a repeat/homopolymer destabilizes alignment for a random
#                subset of reads at one or two isolated positions; the reads
#                affected differ from position to position.
#    deletion  — one homolog is absent, so the SAME subset of reads registers
#                a deletion at EVERY informative SNP across a contiguous
#                multi-kb block, at ~50% of local depth.
#
#  This function keeps only high-del_frac positions that sit in a run long
#  enough, wide enough, and read-coherent enough to be the second case; the
#  caller drops the rest as before.
#
#  Arguments
#    read_data       : full read table (chrom, pos, read_id, is_del, mapq)
#    high_del        : data.table of candidate positions (chrom, pos) whose
#                      del_frac exceeded the cutoff, restricted to SNP sites
#    mapq_cutoff     : MAPQ floor, applied to match del_frac's denominator
#    min_snps        : minimum consecutive high-del_frac SNPs in a block
#    min_bp          : minimum bp span of a block
#    min_read_coherence : minimum fraction of the block's deletion calls that
#                      must come from deletion-consistent reads (a read that
#                      registers a deletion at >= 80% of the block positions
#                      it actually covers, over >= 2 covered positions)
#
#  Returns a data.table of accepted blocks with columns
#  chrom, start, end, n_snps, read_coherence — empty if none qualify.
# -----------------------------------------------------------------------------
find_hemizygous_del_blocks <- function(read_data, high_del, mapq_cutoff,
                                       min_snps           = 5L,
                                       min_bp             = 500L,
                                       min_read_coherence = 0.50) {

  empty <- data.table(chrom = character(), start = integer(), end = integer(),
                      n_snps = integer(), read_coherence = numeric())
  if (is.null(high_del) || nrow(high_del) == 0L) return(empty)

  # ── Contiguous runs of high-del_frac SNPs ──────────────────────────────────
  # "Contiguous" means consecutive in the *informative SNP* ordering, not in
  # bp: an intervening SNP with a normal deletion rate breaks the run, because
  # a homolog that is present at that SNP is not deleted across the block.
  cand <- unique(high_del[, .(chrom, pos)])
  setorder(cand, chrom, pos)
  cand[, snp_idx := seq_len(.N), by = chrom]

  blocks <- cand[, {
    # Runs of consecutive snp_idx values.
    brk <- c(TRUE, diff(snp_idx) != 1L)
    .(block_id = cumsum(brk), pos = pos)
  }, by = chrom][, .(start = min(pos), end = max(pos), n_snps = .N),
                 by = .(chrom, block_id)]

  blocks <- blocks[n_snps >= min_snps & (end - start) >= min_bp]
  if (nrow(blocks) == 0L) return(empty)

  # ── Read coherence ─────────────────────────────────────────────────────────
  # Pull every MAPQ-passing pileup row at the candidate SNP positions inside
  # the surviving blocks, then ask, per read, what fraction of the block
  # positions it covers are deletions. A read that is missing the homolog
  # answers ~1.0; a read caught by a local misalignment answers ~1/n.
  blk_pos <- merge(cand[, .(chrom, pos)], blocks,
                   by = "chrom", allow.cartesian = TRUE)
  blk_pos <- blk_pos[pos >= start & pos <= end, .(chrom, pos, block_id)]

  rows <- merge(
    read_data[mapq >= mapq_cutoff, .(chrom, pos, read_id, is_del)],
    blk_pos, by = c("chrom", "pos")
  )
  if (nrow(rows) == 0L) return(empty)

  per_read <- rows[, .(n_cov = .N, n_del = sum(is_del == 1L)),
                   by = .(chrom, block_id, read_id)]
  per_read[, consistent := n_cov >= 2L & (n_del / n_cov) >= 0.80]

  coherence <- per_read[n_del > 0L, .(
    read_coherence = sum(n_del[consistent]) / sum(n_del)
  ), by = .(chrom, block_id)]

  blocks <- merge(blocks, coherence, by = c("chrom", "block_id"), all.x = TRUE)
  blocks <- blocks[!is.na(read_coherence) & read_coherence >= min_read_coherence]
  blocks[, block_id := NULL]

  setorder(blocks, chrom, start)
  blocks[]
}

# -----------------------------------------------------------------------------
#  check_peak_cutoffs()
#    Validates min_peak_height and min_peak_frac before a run. Shared by
#    run_chimera_analysis(), chimera_cli.R and app.R so all three reject the
#    same values.
#
#    min_peak_height must be a whole number >= 1. At 0 the per-SNP cutoff
#    max(min_peak_height, ceiling(min_peak_frac * span)) is 0 wherever no read
#    spans a junction (e.g. a chromosome's first and last SNPs), so a count of
#    0 qualifies and phantom zero-read peaks appear. On RAD5_10 at 0.25 that
#    made 32 of them, one at the telomeric end of the S288C_chrXVI
#    20,096-65,154 CO_TERM tract, and the event was lost.
#
#    min_peak_frac must lie in [0, 1]. Above 0.5 is allowed with a warning:
#    real junction peaks run at a median 0.43-0.54 of spanning depth on RAD5,
#    so such a cutoff removes real events.
#
#    Returns list(errors = character(), warnings = character()).
# -----------------------------------------------------------------------------
check_peak_cutoffs <- function(min_peak_height, min_peak_frac) {
  errors   <- character(0)
  warnings <- character(0)
  ok_num <- function(x) length(x) == 1L && is.numeric(x) && is.finite(x)

  if (!ok_num(min_peak_height) || min_peak_height < 1 ||
      min_peak_height != round(min_peak_height))
    errors <- c(errors, paste0(
      "Minimum peak height must be a whole number of at least 1 (got ",
      format(min_peak_height), "). At 0, SNPs with no junction-spanning ",
      "reads qualify as zero-read peaks."))

  if (!ok_num(min_peak_frac) || min_peak_frac < 0 || min_peak_frac > 1)
    errors <- c(errors, paste0(
      "Minimum peak fraction must be between 0 and 1 (got ",
      format(min_peak_frac), "). 0 disables it; the default is 0.25."))
  else if (min_peak_frac > 0.5)
    warnings <- c(warnings, paste0(
      "Minimum peak fraction ", min_peak_frac, " is above 0.5. Real junction ",
      "peaks typically reach 0.4-0.55 of spanning depth, so real events will ",
      "be dropped; the default is 0.25."))

  list(errors = errors, warnings = warnings)
}


# -----------------------------------------------------------------------------
#  Core analysis pipeline
#
#  Returns a named list that mirrors the `results` reactiveValues in app.R:
#    $rt_df              — chimeric reads (full allele table)
#    $chimeric_read_ids  — unique read IDs
#    $transition_pos     — boundary positions
#    $snp_coverage       — per-SNP transition counts
#    $peaks_genomic      — raw peak table from findpeaks / fallback
#    $snp_peaks          — peaks mapped to best qualifying SNP
#    $chromosome_fits    — Whittaker fitted curves (exportable)
#    $chr_span           — per-chromosome lambda / SNP count table
#    $params             — the parameter list used for this run, including
#                          median_depth and median_span_depth (median per-SNP
#                          total and junction-spanning depth, for reporting)
# -----------------------------------------------------------------------------
run_chimera_analysis <- function(
    read_data_path,
    snp_data_path,
    chr_size_path,
    sample_name     = "Sample_01",
    mapq_cutoff     = 20L,
    baseq_cutoff    = 10L,
    min_run         = 2L,
    min_peak_height = 5L,
    # Relative peak cutoff: a SNP qualifies as a peak when its transition
    # count reaches max(min_peak_height, ceiling(min_peak_frac * span_depth)),
    # where span_depth is the number of reads at that SNP that could register
    # a transition there (see step 2). One fraction then applies across samples
    # of different depth and read length. 0 disables it and min_peak_height is
    # used as given.
    min_peak_frac   = 0.25,
    lambda          = 1,
    del_rate_cutoff = 0.10,
    # Gates that exempt a contiguous hemizygous deletion from del_rate_cutoff
    # — see find_hemizygous_del_blocks(). Set del_block_min_snps to Inf to
    # restore the previous behaviour (every high-del_frac SNP excluded).
    del_block_min_snps      = 5L,
    del_block_min_bp        = 500L,
    del_block_read_coherence = 0.50,
    warn_fn         = function(msg) message("WARNING: ", msg)
) {

  # Backstop for callers other than the CLI and app, which check up front.
  chk <- check_peak_cutoffs(min_peak_height, min_peak_frac)
  if (length(chk$errors)) stop(paste(chk$errors, collapse = "\n"), call. = FALSE)
  for (w in chk$warnings) warn_fn(w)

  # ── 1. Load data ─────────────────────────────────────────────────────────────
  message("  Loading read data ...")
  read_data   <- load_read_data(read_data_path)
  # One read_id per contiguous alignment, before anything groups by read_id
  # (see split_alignment_units).
  read_data   <- split_alignment_units(read_data)
  chromosomes <- unique(read_data$chrom)

  message("  Loading SNP data ...")
  allele_data <- load_snp_data(snp_data_path)

  message("  Loading chromosome sizes ...")
  chr_size    <- load_chr_size(chr_size_path)

  # Chromosome-number order where the names allow it, else FASTA order (see
  # order_chromosomes()); restrict to chromosomes in read data
  fasta_chr_order  <- order_chromosomes(chr_size$CHROM)
  allele_data_used <- allele_data[CHROM %in% chromosomes]
  chr_size_used    <- chr_size[CHROM %in% chromosomes]

  # ── SNP-level QC: drop SNPs with an excessive local deletion rate ──────────
  # A position where a large fraction of confidently-mapped (MAPQ-passing)
  # reads register a deletion rather than a base call usually sits in/near a
  # short repeat or homopolymer that destabilizes alignment for a subset of
  # reads; the reads that do get a base call there can carry a spurious
  # substitution, which masquerades as a single-SNP flip in an otherwise
  # fixed haplotype block. Excluding such SNPs here removes them from every
  # downstream read set (chimeric-read RLE, LOH allele balance, peak/
  # breakpoint detection) with no special-casing needed further down.
  del_stats <- read_data[
    mapq >= mapq_cutoff,
    .(n_total = .N, n_del = sum(is_del == 1L)),
    by = .(chrom, pos)
  ]
  del_stats[, del_frac := n_del / n_total]

  allele_data_used <- merge(
    allele_data_used, del_stats,
    by.x = c("CHROM", "POS"), by.y = c("chrom", "pos"), all.x = TRUE
  )
  allele_data_used[, high_del := !is.na(del_frac) & del_frac > del_rate_cutoff]

  # ── Rescue contiguous hemizygous deletions from that filter ────────────────
  # A real hemizygous deletion trips the del_frac cutoff at every SNP it spans
  # (the absent homolog's reads all register a deletion, ~50% of local depth),
  # so the plain filter would delete the only evidence the deletion exists and
  # leave a SNP desert the downstream caller reads as an unremarkable gap.
  # find_hemizygous_del_blocks() distinguishes the two cases by contiguity and
  # read coherence; positions inside an accepted block are kept so the retained
  # homolog's calls form the fixed tract that rule_interstitial_deletion needs.
  del_blocks <- find_hemizygous_del_blocks(
    read_data          = read_data,
    high_del           = allele_data_used[high_del == TRUE,
                                          .(chrom = CHROM, pos = POS)],
    mapq_cutoff        = mapq_cutoff,
    min_snps           = del_block_min_snps,
    min_bp             = del_block_min_bp,
    min_read_coherence = del_block_read_coherence
  )

  allele_data_used[, in_del_block := FALSE]
  if (nrow(del_blocks) > 0L) {
    for (b in seq_len(nrow(del_blocks))) {
      allele_data_used[CHROM == del_blocks$chrom[b] &
                       POS   >= del_blocks$start[b] &
                       POS   <= del_blocks$end[b], in_del_block := TRUE]
    }
    for (b in seq_len(nrow(del_blocks))) {
      message(sprintf(
        paste0("  Hemizygous deletion candidate retained: %s:%d-%d ",
               "(%.1f kb, %d SNPs, read coherence %.2f)"),
        del_blocks$chrom[b], del_blocks$start[b], del_blocks$end[b],
        (del_blocks$end[b] - del_blocks$start[b]) / 1000,
        del_blocks$n_snps[b], del_blocks$read_coherence[b]
      ))
    }
  }

  # ── Deletion evidence for the chain caller ────────────────────────────────
  # The block detector above decides only whether to KEEP these SNPs; its
  # verdict never reached the event caller, which re-derived deletion status
  # from coverage alone. That proxy is a knife edge -- on RAD5_03
  # S288C_chrII:428,804-430,361 it reads 0.601 against a 0.60 threshold, while
  # the reads say 30% deletion at every one of the tract's 12 SNPs with 0.94
  # coherence -- so carry the read-level evidence forward and let
  # rule_interstitial_deletion use it directly (.tract_deletion_evidence).
  #
  # Block BOUNDS are deliberately not carried: "contiguous" there means
  # consecutive in the informative-SNP ordering, so two over-cutoff positions
  # hundreds of kb apart are adjacent and a block can span most of a
  # chromosome (RAD5_03 chrII: 16,711-797,337). The per-position statistics
  # are sound; the extents are not, so the chain caller recomputes coherence
  # over each tract's own span.
  #
  # Restricted to over-cutoff positions, which is all any consumer asks about
  # and keeps this small -- 268 positions and ~27k pileup rows on RAD5_03.
  del_snp_stats <- del_stats[del_frac > del_rate_cutoff]
  del_evidence  <- list(
    stats  = del_snp_stats,
    pileup = if (nrow(del_snp_stats) > 0L)
      read_data[mapq >= mapq_cutoff][del_snp_stats[, .(chrom, pos)],
                                     on = .(chrom, pos), nomatch = 0L][
        , .(chrom, pos, read_id, is_del)]
    else
      data.table(chrom = character(), pos = integer(),
                 read_id = character(), is_del = integer())
  )

  n_high_del <- sum(allele_data_used$high_del & !allele_data_used$in_del_block)
  if (n_high_del > 0L) {
    warn_fn(paste0(
      n_high_del, " SNP position(s) excluded: local deletion rate exceeds ",
      round(del_rate_cutoff * 100), "% of confidently-mapped reads."
    ))
  }
  allele_data_used <- allele_data_used[high_del == FALSE | in_del_block == TRUE]
  allele_data_used[, c("n_total", "n_del", "del_frac",
                       "high_del", "in_del_block") := NULL]

  snp_number   <- nrow(allele_data_used)
  genome_size  <- sum(chr_size_used$length)
  snp_density  <- snp_number / genome_size

  # ── 2. Filter reads and classify alleles ─────────────────────────────────────
  message("  Filtering reads and classifying alleles ...")
  full_read <- read_data[
    mapq      >= mapq_cutoff  &
    base_qual >= baseq_cutoff &
    is_del    == 0
  ]

  full_read <- merge(
    full_read, allele_data_used,
    by.x  = c("chrom", "pos"),
    by.y  = c("CHROM", "POS"),
    all.x = TRUE
  )

  full_read[, IS_REF := call == REF]
  full_read[, ALLELE := fcase(
    call == REF, "REF",
    call == ALT, "ALT",
    default = "OTHER"
  )]
  full_read <- full_read[ALLELE != "OTHER"]
  full_read <- full_read[, .(chrom, pos, read_id, IS_REF, ALLELE)]
  setorder(full_read, read_id, chrom, pos)

  # Snapshot of all filtered reads BEFORE chimeric-only subsetting.
  # Returned as $full_read so the caller can build a population-level LOH map
  # that covers fixed-haplotype regions even where no chimeric reads exist.
  full_read_all <- copy(full_read)

  # ── Junction-spanning depth (relative peak cutoff) ─────────────────────────
  # A SNP's transition count is a count of reads that cross a junction there
  # with min_run SNPs on each side, so how many reads CAN contribute depends on
  # read length and local SNP spacing as much as on depth. Total depth is the
  # wrong denominator: on RAD5_10 (190x, 1.1 kb reads) the 22-read junction
  # peak of a high-confidence CO_TERM at S288C_chrXVI 65,154 sits at 175x total
  # but only 64x spanning, a fraction of 0.13 vs 0.34. Real peaks on RAD5_01,
  # 03, 08, 10 and 11 have median count / spanning depth of 0.43-0.54, against
  # 0.31-0.48 for count / total depth. The cutoff is therefore per SNP, scaled
  # to that SNP's own spanning depth rather than to a genome-wide median.
  #
  # A block's SNP of rank r (of N calls) is counted at r as the last SNP of a
  # run when r >= min_run and N - r >= min_run, and as the first SNP of the
  # next run when r - 1 >= min_run and N - r + 1 >= min_run. The union is
  # min_run <= r <= N - min_run + 1. Ranks are taken over this MAPQ +
  # base-quality filtered read set, the one the transition counts are drawn
  # from, grouped by (read_id, chrom) like the RLE in step 3.
  span_depth <- full_read[, {
    r <- seq_len(.N)
    .(pos = pos[r >= min_run & r <= .N - min_run + 1L])
  }, by = .(read_id, chrom)][, .(span = .N), by = .(chrom, pos)]
  median_depth <- if (nrow(full_read) > 0L)
    as.numeric(median(full_read[, .N, by = .(chrom, pos)]$N)) else NA_real_
  median_span_depth <- if (nrow(span_depth) > 0L)
    as.numeric(median(span_depth$span)) else NA_real_
  message(sprintf(
    "  Median SNP depth %.1f, junction-spanning %.1f; min peak height %s",
    median_depth, median_span_depth,
    if (isTRUE(min_peak_frac > 0))
      sprintf("max(%d, ceiling(%.3g x spanning depth)) per SNP",
              as.integer(min_peak_height), min_peak_frac)
    else as.character(min_peak_height)
  ))

  # ── LOH-specific read set: MAPQ + is_del only, NO base-quality filter ────────
  # Allele balance for LOH calling benefits from maximum SNP depth; the base
  # quality filter applied to the chimeric-read pipeline is intentionally
  # omitted here so that bulk allele frequencies reflect the full pileup.
  full_read_loh <- read_data[
    mapq   >= mapq_cutoff &
    is_del == 0
  ]
  full_read_loh <- merge(
    full_read_loh, allele_data_used,
    by.x  = c("chrom", "pos"),
    by.y  = c("CHROM", "POS"),
    all.x = TRUE
  )
  full_read_loh[, IS_REF := call == REF]
  full_read_loh[, ALLELE := fcase(
    call == REF, "REF",
    call == ALT, "ALT",
    default = "OTHER"
  )]
  full_read_loh <- full_read_loh[ALLELE != "OTHER"]
  full_read_loh <- full_read_loh[, .(chrom, pos, read_id, IS_REF, ALLELE)]

  # ── 3. Detect chimeric reads via RLE ─────────────────────────────────────────
  message("  Detecting chimeric reads ...")
  # Grouped by (read_id, chrom), never read_id alone: a split/supplementary
  # alignment puts the SAME read_id on two chromosomes, and an rle over the
  # concatenation manufactures an allele run boundary at the chromosome seam.
  # Those reads are each single-allele within their own alignment block, so
  # grouping per block drops them here instead of calling them chimeric.
  full_read[, runs := rle_helper(ALLELE), by = .(read_id, chrom)]
  full_read <- full_read[runs >= min_run]
  full_read[, new_runs := rle_helper(ALLELE), by = .(read_id, chrom)]

  rt_df <- full_read[
    full_read[, .I[.N > min_run & new_runs[1] != .N], by = .(read_id, chrom)]$V1
  ]
  rt_df[, c("runs", "new_runs") := NULL]

  chimeric_read_ids <- unique(rt_df$read_id)

  # ── 4. Extract transition boundaries ─────────────────────────────────────────
  message("  Extracting transition boundaries ...")
  # Same (read_id, chrom) grouping as the RLE above -- a transition may only be
  # drawn between two SNPs of the same alignment block, never across the seam
  # joining a read's two chromosomes.
  transition_pos <- rt_df[, {
    is_last_of_run  <- c(ALLELE[-1] != ALLELE[-.N], FALSE)
    is_first_of_run <- c(FALSE, ALLELE[-1] != ALLELE[-.N])
    .SD[is_last_of_run | is_first_of_run, .(pos)]
  }, by = .(read_id, chrom)]

  pos_count <- transition_pos[, .(n = .N), by = .(chrom, pos)]

  snp_coverage <- allele_data_used[, .(chrom = CHROM, pos = POS)]
  snp_coverage <- merge(snp_coverage, pos_count,
                        by = c("chrom", "pos"), all.x = TRUE)
  snp_coverage[is.na(n), n := 0L]
  # Per-SNP qualifying threshold. min_peak_height stays as a floor: at low
  # spanning depth a pure fraction would let 2-3 reads form a peak.
  snp_coverage <- merge(snp_coverage, span_depth,
                        by = c("chrom", "pos"), all.x = TRUE)
  snp_coverage[is.na(span), span := 0L]
  snp_coverage[, min_n := if (isTRUE(min_peak_frac > 0))
    pmax(as.integer(min_peak_height),
         as.integer(ceiling(min_peak_frac * span)))
    else as.integer(min_peak_height)]
  snp_coverage[, chrom  := factor(chrom, levels = fasta_chr_order)]
  snp_coverage[, pos_kb := pos / 1000]

  # ── 5. Build per-chromosome lambda table ─────────────────────────────────────
  snp_counts_by_chr <- allele_data_used[, .N, by = CHROM]
  chr_span <- chr_size[CHROM %in% chromosomes]
  chr_span[, chrom := factor(CHROM, levels = fasta_chr_order)]
  chr_span <- merge(chr_span, snp_counts_by_chr, by = "CHROM", all.x = TRUE)
  chr_span[is.na(N), N := 0L]
  chr_span[, lambda := lambda]
  chr_span <- chr_span[, .(chrom, lambda, length, snp_count = N)]

  # ── 6. Whittaker smoothing and peak finding (per chromosome) ─────────────────
  message("  Fitting Whittaker smoother and finding peaks ...")
  snp_coverage[, chrom := droplevels(chrom)]
  snp_by_chr <- split(snp_coverage, by = "chrom", keep.by = TRUE)

  model_results <- lapply(snp_by_chr, function(snps_dt) {
    snps_dt     <- snps_dt[order(pos)]
    chr_name    <- as.character(snps_dt$chrom[1])
    uniform_pos <- seq(min(snps_dt$pos), max(snps_dt$pos), by = 200)

    uniform_fit <- tryCatch({
      med_step    <- if (nrow(snps_dt) > 1L) median(diff(snps_dt$pos)) else 200
      scaled_lam  <- lambda * (200 / med_step)^2
      smoothed    <- whittaker(snps_dt$n, lambda = scaled_lam, d = 2)
      approx(snps_dt$pos, smoothed, xout = uniform_pos, rule = 2)$y
    }, error = function(e) {
      warn_fn(paste0(
        "Whittaker smoother failed for ", chr_name,
        " (too few SNPs) — raw data shown, no curve."
      ))
      rep(NA_real_, length(uniform_pos))
    })

    # (A) findpeaks on the Whittaker fit
    raw_peaks <- if (all(is.na(uniform_fit))) NULL else pracma::findpeaks(
      uniform_fit,
      minpeakheight = 1,
      threshold     = 0
    )

    findpeaks_positions <- if (!is.null(raw_peaks) && nrow(raw_peaks) > 0) {
      uniform_pos[raw_peaks[, 2]]
    } else {
      numeric(0)
    }

    # (B) Raw-signal fallback: cluster high-count SNP positions
    cluster_gap_bp <- 10000L
    raw_hi         <- snps_dt[n >= min_n]

    if (nrow(raw_hi) > 0) {
      raw_hi  <- raw_hi[order(raw_hi$pos), ]
      gaps    <- c(cluster_gap_bp + 1L, diff(raw_hi$pos))
      raw_hi$cl <- cumsum(gaps > cluster_gap_bp)

      region_peaks_df <- do.call(rbind, lapply(split(raw_hi, raw_hi$cl), function(cl_rows) {
        best <- cl_rows[which.max(cl_rows$n), ]
        ui   <- which.min(abs(uniform_pos - best$pos))
        data.frame(
          peak_height = best$n,
          peak_index  = ui,
          peak_start  = max(1L, ui - 5L),
          peak_end    = min(length(uniform_pos), ui + 5L)
        )
      }))
    } else {
      region_peaks_df <- NULL
    }

    # (C) Deduplicate — keep fallback peaks not already found by findpeaks.
    # Use the findpeaks valley-to-valley extent (raw_peaks columns 3–4) to test
    # coverage: a fallback peak is redundant if its SNP position falls inside
    # any findpeaks peak's own extent.  The old approach used the fallback's
    # narrow ±5-step window to test for findpeaks *positions*, which failed when
    # the smoother placed its maximum >1 000 bp away from the raw-SNP cluster.
    if (!is.null(region_peaks_df) && nrow(region_peaks_df) > 0) {
      if (!is.null(raw_peaks) && nrow(raw_peaks) > 0) {
        fp_left  <- uniform_pos[raw_peaks[, 3]]
        fp_right <- uniform_pos[raw_peaks[, 4]]
      } else {
        fp_left  <- numeric(0)
        fp_right <- numeric(0)
      }
      region_peaks_df$is_new <- vapply(seq_len(nrow(region_peaks_df)), function(i) {
        fb_pos <- uniform_pos[region_peaks_df$peak_index[i]]
        !any(fp_left <= fb_pos & fb_pos <= fp_right)
      }, logical(1))
      novel_region_peaks <- region_peaks_df[region_peaks_df$is_new, , drop = FALSE]
    } else {
      novel_region_peaks <- NULL
    }

    # (D) Combine findpeaks + novel fallback peaks
    combined_peaks <- raw_peaks
    if (!is.null(novel_region_peaks) && nrow(novel_region_peaks) > 0) {
      novel_mat <- as.matrix(novel_region_peaks[,
        c("peak_height", "peak_index", "peak_start", "peak_end")])
      combined_peaks <- if (is.null(combined_peaks)) novel_mat else
                         rbind(combined_peaks, novel_mat)
    }

    list(
      chrom       = chr_name,
      lambda      = lambda,
      uniform_pos = uniform_pos,
      uniform_fit = uniform_fit,
      peaks       = combined_peaks
    )
  })

  # ── 7. Extract peak positions into a flat data.table ─────────────────────────
  peaks_list <- lapply(model_results, function(res) {
    if (is.null(res$peaks) || nrow(res$peaks) == 0) return(NULL)
    pk <- as.data.table(res$peaks)
    setnames(pk, c("peak_height", "peak_index", "peak_start", "peak_end"))
    pk[, chrom      := res$chrom]
    pk[, peak_pos   := res$uniform_pos[peak_index]]
    pk[, peak_start := res$uniform_pos[peak_start]]
    pk[, peak_end   := res$uniform_pos[peak_end]]
    pk[, peak_index := NULL]
    pk
  })
  peaks_genomic <- rbindlist(peaks_list, fill = TRUE)
  if (nrow(peaks_genomic) > 0)
    peaks_genomic[, chrom := factor(chrom, levels = fasta_chr_order)]

  # ── 8. Map each peak interval to its best qualifying SNP ─────────────────────
  message("  Mapping peaks to SNP positions ...")
  if (nrow(peaks_genomic) > 0) {

    snp_peaks_list <- lapply(seq_len(nrow(peaks_genomic)), function(i) {
      row      <- peaks_genomic[i]
      chr_name <- as.character(row$chrom)
      chr_cov  <- snp_coverage[as.character(chrom) == chr_name]

      in_interval <- chr_cov[
        pos >= row$peak_start &
        pos <= row$peak_end   &
        n   >= min_n
      ]

      if (nrow(in_interval) > 0) {
        max_n      <- max(in_interval$n)
        candidates <- in_interval[n == max_n]

        if (nrow(candidates) > 1L) {
          candidates[, dist_to_peak := abs(pos - row$peak_pos)]
          min_dist   <- min(candidates$dist_to_peak)
          candidates <- candidates[dist_to_peak == min_dist]
          candidates[, dist_to_peak := NULL]
        }

        # Any candidates still tied here are equal in height and equidistant
        # from the peak; take the leftmost so repeat runs on identical input
        # give identical results.
        best <- if (nrow(candidates) == 1L) candidates else candidates[which.min(pos)]

        data.table(
          chrom       = row$chrom,
          peak_pos    = row$peak_pos,
          peak_height = row$peak_height,
          peak_start  = row$peak_start,
          peak_end    = row$peak_end,
          snp_pos     = best$pos,
          snp_n       = best$n
        )
      } else {
        data.table(
          chrom       = row$chrom,
          peak_pos    = row$peak_pos,
          peak_height = row$peak_height,
          peak_start  = row$peak_start,
          peak_end    = row$peak_end,
          snp_pos     = NA_real_,
          snp_n       = NA_integer_
        )
      }
    })

    snp_peaks <- rbindlist(snp_peaks_list, fill = TRUE)
    snp_peaks[, chrom := factor(as.character(chrom),
                                levels = levels(peaks_genomic$chrom))]

    snp_peaks[, chimeric_reads_at_snp := {
      chr_name <- as.character(.BY$chrom)
      vapply(snp_pos, function(sp) {
        if (is.na(sp)) return(NA_integer_)
        uniqueN(rt_df[as.character(chrom) == chr_name & pos == sp, read_id])
      }, integer(1))
    }, by = chrom]

  } else {
    snp_peaks <- data.table(
      chrom                 = factor(character(0), levels = fasta_chr_order),
      peak_pos              = numeric(0),
      peak_height           = numeric(0),
      peak_start            = numeric(0),
      peak_end              = numeric(0),
      snp_pos               = numeric(0),
      snp_n                 = integer(0),
      chimeric_reads_at_snp = integer(0)
    )
  }

  # ── 9. Build chromosome_fits table (exportable curve data) ───────────────────
  chromosome_fits <- rbindlist(lapply(model_results, function(res) {
    data.table(
      sample_name     = sample_name,
      chrom           = factor(res$chrom, levels = fasta_chr_order),
      uniform_pos     = res$uniform_pos,
      uniform_fit     = res$uniform_fit,
      pos_kb          = res$uniform_pos / 1000,
      smoother        = "whittaker",
      lambda          = res$lambda,
      mapq_cutoff     = mapq_cutoff,
      baseq_cutoff    = baseq_cutoff,
      min_run         = min_run,
      min_peak_height = min_peak_height,
      run_date        = as.character(Sys.Date())
    )
  }))

  # ── Return all results ────────────────────────────────────────────────────────
  list(
    rt_df             = rt_df,
    full_read         = full_read_all,   # complete filtered reads (pre-chimeric filter); used for LOH
    full_read_loh     = full_read_loh,   # MAPQ-only filtered reads (no base-qual); used for LOH allele balance
    chimeric_read_ids = chimeric_read_ids,
    transition_pos    = transition_pos,
    snp_coverage      = snp_coverage,
    peaks_genomic     = peaks_genomic,
    snp_peaks         = snp_peaks,
    chromosome_fits   = chromosome_fits,
    chr_span          = chr_span,
    del_blocks        = del_blocks,     # hemizygous-deletion blocks exempted
                                        # from the del_rate_cutoff QC filter
    del_evidence      = del_evidence,   # per-SNP deletion stats + pileup at
                                        # over-cutoff positions, for the chain
                                        # caller's own per-tract assessment
    params = list(
      sample_name     = sample_name,
      mapq_cutoff     = mapq_cutoff,
      baseq_cutoff    = baseq_cutoff,
      min_run         = min_run,
      min_peak_height = min_peak_height,
      min_peak_frac   = min_peak_frac,
      median_depth    = median_depth,
      median_span_depth = median_span_depth,
      lambda          = lambda,
      del_rate_cutoff = del_rate_cutoff,
      del_block_min_snps       = del_block_min_snps,
      del_block_min_bp         = del_block_min_bp,
      del_block_read_coherence = del_block_read_coherence,
      app_version     = APP_VERSION
    )
  )
}


# -----------------------------------------------------------------------------
#  compute_loh_map()
#
#  Classifies per-position allele balance into three haplotype states using a
#  custom EM algorithm (beta-binomial mixture) followed by Viterbi HMM
#  segmentation.  No external mixture-model packages are required.
#
#  States (keyed on ALT allele count k = n_alt):
#    HOM_REF     — binomial near 0 ALT  → REF_fixed (AC = 2)
#    DIP_HET_0.5 — beta-binomial at 0.5 → HET       (AC = 1)
#    HOM_ALT     — binomial near 1 ALT  → ALT_fixed (AC = 0)
#
#  Arguments
#    full_read_loh : data.table from run_chimera_analysis()$full_read_loh
#                   (MAPQ-only filtered; NO base-quality filter so that
#                   allele-balance estimates reflect the full pileup depth)
#    min_depth     : hard minimum reads per position; positions below this are
#                   excluded before fitting (default 5)
#    min_loh       : minimum consecutive same-state SNPs for a run to survive
#                   as its own LOH segment. Shorter runs sandwiched between
#                   two runs of an identical flanking state are absorbed into
#                   that state as flicker (see step 5). Not used by the HMM
#                   itself -- the Viterbi decode is untouched, this gates only
#                   the collapse into segments. 2 (the default) reproduces the
#                   historical hard-coded singleton rule; 1 disables flicker
#                   suppression entirely, letting a single HOM SNP stand as a
#                   fixed tract; higher values also discard 2-SNP tracts.
#
#                   This is the LOH channel's own floor and is deliberately
#                   INDEPENDENT of the chimeric-read min_run: the two channels
#                   have different noise sources and different resolution
#                   limits, and coupling them makes them fail together. A
#                   single-position allele-balance blip from mismapping is no
#                   less likely because the read-level run filter was relaxed.
#    trans_stay    : HMM self-transition probability — higher values produce
#                   fewer state changes / longer segments (default 0.999)
#
#  Returns a named list:
#    $snp_table    : per-SNP data.table
#                   (chrom, pos, n_ref, n_total, balance, AC, loh_state)
#    $loh_segments : collapsed contiguous-run table
#                   (chrom, start, end, length_bp, n_snps, AC, loh_state,
#                    balance_mean, balance_sd)
# -----------------------------------------------------------------------------
compute_loh_map <- function(full_read_loh,
                            min_depth    = 5L,
                            min_loh      = 2L,
                            trans_stay   = 0.999,
                            warn_fn      = function(msg) message("WARNING: ", msg)) {

  # ── Internal model functions ───────────────────────────────────────────────
  # EM fit + Viterbi decoding are implemented in src/loh_hmm.cpp (compiled at
  # source-time, see top of this file) — these are thin wrappers that keep
  # the same call signatures used below.

  loh_labels <- c("HOM_REF", "DIP_HET_0.5", "HOM_ALT")

  fit_ab_mixture <- function(k, N, theta_init = 80, eps_init = 0.02,
                             max_iter = 200, tol = 1e-5) {
    fit <- fit_ab_mixture_cpp(as.double(k), as.double(N),
                              theta_init, eps_init, max_iter, tol)
    list(
      mixing_proportions = setNames(fit$mixing_proportions, loh_labels),
      error_rate         = fit$error_rate,
      theta              = fit$theta
    )
  }

  viterbi_segment <- function(k, N, chrom, fit, trans_stay) {
    viterbi_segment_cpp(as.double(k), as.double(N), as.character(chrom),
                        as.double(fit$mixing_proportions), fit$error_rate, fit$theta,
                        trans_stay)
  }

  # ── 1. Aggregate to per-position allele balance ────────────────────────────
  summary_dt <- full_read_loh[, .(
    n_ref   = sum(IS_REF, na.rm = TRUE),
    n_total = .N,
    n_alt   = .N - sum(IS_REF, na.rm = TRUE),
    balance = sum(IS_REF, na.rm = TRUE) / .N
  ), by = .(chrom, pos)]

  # Adaptive depth floor: median - 3*IQR (data-driven), clipped below at min_depth
  depth_cutoff <- max(min_depth,
                      floor(median(summary_dt$n_total) -
                              3 * IQR(summary_dt$n_total)),
                      na.rm = TRUE)
  summary_dt   <- summary_dt[n_total >= depth_cutoff]

  empty_segs <- data.table(
    chrom = character(), start = integer(), end = integer(),
    length_bp = integer(), n_snps = integer(), AC = integer(),
    loh_state = character(), balance_mean = numeric(), balance_sd = numeric()
  )

  if (nrow(summary_dt) < 10L) {
    warn_fn("Too few SNP positions with sufficient depth for LOH calling; returning NA.")
    summary_dt[, `:=`(AC = NA_integer_, loh_state = NA_character_)]
    return(list(
      snp_table    = summary_dt[, .(chrom, pos, n_ref, n_total, balance, AC, loh_state)],
      loh_segments = empty_segs
    ))
  }

  # ── 2. Fit 3-state EM mixture ──────────────────────────────────────────────
  fit <- tryCatch(
    fit_ab_mixture(k = summary_dt$n_alt, N = summary_dt$n_total),
    error = function(e) {
      warn_fn(paste0("EM fit error: ", e$message))
      NULL
    }
  )
  if (is.null(fit)) {
    warn_fn("EM fit failed; LOH map will contain no called regions.")
    summary_dt[, `:=`(AC = NA_integer_, loh_state = NA_character_)]
    return(list(
      snp_table    = summary_dt[, .(chrom, pos, n_ref, n_total, balance, AC, loh_state)],
      loh_segments = empty_segs
    ))
  }

  # ── 3. Viterbi HMM segmentation ───────────────────────────────────────────
  setorder(summary_dt, chrom, pos)
  hmm_states <- tryCatch(
    viterbi_segment(
      k          = summary_dt$n_alt,
      N          = summary_dt$n_total,
      chrom      = as.character(summary_dt$chrom),
      fit        = fit,
      trans_stay = trans_stay
    ),
    error = function(e) {
      warn_fn(paste0("Viterbi segmentation error: ", e$message))
      NULL
    }
  )
  if (is.null(hmm_states)) {
    summary_dt[, `:=`(AC = NA_integer_, loh_state = NA_character_)]
    return(list(
      snp_table    = summary_dt[, .(chrom, pos, n_ref, n_total, balance, AC, loh_state)],
      loh_segments = empty_segs
    ))
  }

  # ── 4. Map HMM states → AC and loh_state ──────────────────────────────────
  summary_dt[, hmm_state := hmm_states]
  summary_dt[, AC := fcase(
    hmm_state == "HOM_REF",     2L,
    hmm_state == "DIP_HET_0.5", 1L,
    hmm_state == "HOM_ALT",     0L,
    default = NA_integer_
  )]
  summary_dt[, loh_state := fcase(
    AC == 0L, "ALT_fixed",
    AC == 1L, "HET",
    AC == 2L, "REF_fixed",
    default  = NA_character_
  )]
  summary_dt[, hmm_state := NULL]

  snp_table <- summary_dt[, .(chrom, pos, n_ref, n_total, balance, AC, loh_state)]

  # ── 5. Collapse into contiguous LOH segments ──────────────────────────────
  # A run shorter than `min_loh`, sandwiched between two runs of the
  # identical flanking state (on both sides), is treated as flicker rather than
  # a real transition: at the default of 2 a true recombination/gene-conversion
  # tract is expected to be supported by >= 2 consecutive SNPs. Such runs are
  # absorbed into their flanking state before segments are built, mirroring the
  # run-collapse already applied to chimeric-read patterns in
  # classify_peak_haplotype() / classify_fused_peak_haplotype().
  #
  # This is the gate that decides whether an H-F-H structure exists at all, and
  # it is the LOH channel's floor alone -- see the min_loh notes in the
  # header. Setting it to 1 disables absorption entirely: a lone HOM SNP then
  # stands as its own fixed segment, which is what makes single-SNP gene
  # conversions reachable by the chain rules instead of only by a peak.
  #
  # snp_table above is built from the pre-collapse AC/loh_state, so per-SNP
  # displays still show the raw, uncollapsed observed pattern (including the
  # flicker position itself).
  seg_dt <- copy(summary_dt)
  setorder(seg_dt, chrom, pos)
  min_seg_snps <- max(1L, as.integer(min_loh))
  repeat {
    seg_dt[, run_id := rleid(AC), by = chrom]
    run_ac <- seg_dt[, .(n = .N, ac = AC[1]), by = .(chrom, run_id)]
    setorder(run_ac, chrom, run_id)
    run_ac[, ac_prev := shift(ac, 1L),  by = chrom]
    run_ac[, ac_next := shift(ac, -1L), by = chrom]
    to_absorb <- run_ac[
      n < min_seg_snps & !is.na(ac_prev) & !is.na(ac_next) &
        ac_prev == ac_next & ac_prev != ac
    ]
    if (nrow(to_absorb) == 0L) break

    merge_map <- to_absorb[, .(chrom, run_id, new_ac = ac_prev)]
    seg_dt <- merge(seg_dt, merge_map, by = c("chrom", "run_id"), all.x = TRUE)
    seg_dt[!is.na(new_ac), AC := new_ac]
    seg_dt[, new_ac := NULL]
    seg_dt[, loh_state := fcase(
      AC == 0L, "ALT_fixed",
      AC == 1L, "HET",
      AC == 2L, "REF_fixed",
      default  = NA_character_
    )]
  }
  seg_dt[, run_id := rleid(AC), by = chrom]

  loh_segments <- seg_dt[, .(
    start        = min(pos),
    end          = max(pos),
    length_bp    = max(pos) - min(pos) + 1L,
    n_snps       = .N,
    AC           = unique(AC),
    loh_state    = unique(loh_state),
    balance_mean = mean(balance, na.rm = TRUE),
    balance_sd   = sd(balance,   na.rm = TRUE)
  ), by = .(chrom, run_id)]
  loh_segments[, run_id := NULL]

  list(
    snp_table    = snp_table,
    loh_segments = loh_segments
  )
}


# -----------------------------------------------------------------------------
#  compute_coverage_map()
#
#  Models per-position total read depth (NOT allele balance) to tell a
#  genuine sequencing-depth drop (e.g. a hemizygous terminal/arm deletion,
#  where one parental homolog's reads are simply absent) apart from depth
#  that is merely consistent with the rest of the chromosome.
#
#  This is deliberately a separate model from compute_loh_map(): n_total at
#  a SNP position carries no REF/ALT signal, so there's nothing to gain from
#  a balance-aware mixture here.  Architecture mirrors compute_loh_map() —
#  EM mixture fit genome-wide, then per-chromosome Viterbi segmentation —
#  but with a 2-state Gaussian mixture on log(depth) in place of the
#  3-state beta-binomial mixture on allele counts. LOW runs whose mean
#  lies above the NORMAL component are relabelled HIGH_DEPTH afterwards,
#  so depth_state is one of LOW_DEPTH / NORMAL_DEPTH / HIGH_DEPTH.
#
#  Arguments
#    full_read_loh : data.table from run_chimera_analysis()$full_read_loh
#                    (MAPQ-only filtered; NO base-quality filter — the same
#                    read population compute_loh_map() uses, so the two
#                    depth signals come from the same pileup)
#    min_depth     : hard minimum reads per position; positions below this
#                    are excluded before fitting (default 5)
#    trans_stay    : HMM self-transition probability (default 0.995; a true
#                    deletion boundary is a single sharp step, not a
#                    recombination tract, so this is less sticky than
#                    compute_loh_map()'s 0.999)
#
#  Returns a named list:
#    $coverage_table    : per-position data.table
#                         (chrom, pos, n_total, depth_state, depth_ratio)
#    $coverage_segments : collapsed contiguous-run table
#                         (chrom, start, end, length_bp, n_snps, depth_state,
#                          depth_mean, depth_ratio)
#    $baseline_depth    : median depth among NORMAL_DEPTH-called positions,
#                         genome-wide — the denominator for depth_ratio
# -----------------------------------------------------------------------------
compute_coverage_map <- function(full_read_loh,
                                 min_depth  = 5L,
                                 trans_stay = 0.995,
                                 warn_fn    = function(msg) message("WARNING: ", msg)) {

  # ── Internal model functions ───────────────────────────────────────────────

  fit_depth_mixture <- function(x, max_iter = 200, tol = 1e-6) {
    qs    <- quantile(x, c(0.10, 0.90), na.rm = TRUE)
    mu    <- c(qs[1], qs[2])
    sigma <- rep(max(sd(x) / 2, 0.05), 2)
    pi    <- c(0.5, 0.5)
    r     <- matrix(0, length(x), 2)
    for (iter in seq_len(max_iter)) {
      old    <- c(mu, sigma, pi)
      r[, 1] <- pi[1] * dnorm(x, mu[1], sigma[1])
      r[, 2] <- pi[2] * dnorm(x, mu[2], sigma[2])
      rs     <- rowSums(r); rs[rs == 0] <- 1e-300
      r      <- r / rs
      pi     <- colMeans(r)
      for (j in 1:2) {
        w  <- r[, j]
        sw <- sum(w)
        if (sw > 0) {
          mu[j]    <- sum(w * x) / sw
          sigma[j] <- sqrt(pmax(sum(w * (x - mu[j])^2) / sw, 1e-6))
        }
      }
      if (mu[1] > mu[2]) {     # keep state 1 = LOW, state 2 = NORMAL
        mu <- rev(mu); sigma <- rev(sigma); pi <- rev(pi); r <- r[, 2:1]
      }
      if (max(abs(c(mu, sigma, pi) - old) / (abs(old) + 1)) < tol) break
    }
    list(mu = mu, sigma = sigma, pi = pi,
        labels = c("LOW_DEPTH", "NORMAL_DEPTH"))
  }

  viterbi_segment_depth <- function(x, chrom, fit, trans_stay) {
    n_states  <- 2L
    trans_off <- (1 - trans_stay) / (n_states - 1)
    A_log     <- matrix(log(trans_off), n_states, n_states)
    diag(A_log) <- log(trans_stay)
    log_emit  <- cbind(
      dnorm(x, fit$mu[1], fit$sigma[1], log = TRUE),
      dnorm(x, fit$mu[2], fit$sigma[2], log = TRUE)
    )
    log_pi      <- log(fit$pi)
    labels      <- fit$labels
    assignments <- character(length(x))
    for (chr in unique(chrom)) {
      idx <- which(chrom == chr)
      T_  <- length(idx)
      E   <- log_emit[idx, , drop = FALSE]
      delta      <- matrix(-Inf, T_, n_states)
      psi        <- matrix(0L,   T_, n_states)
      delta[1, ] <- log_pi + E[1, ]
      if (T_ > 1L) {
        for (t in 2L:T_) {
          scores     <- matrix(delta[t - 1L, ], n_states, n_states) + A_log
          psi[t, ]   <- apply(scores, 2, which.max)
          delta[t, ] <- apply(scores, 2, max) + E[t, ]
        }
        path     <- integer(T_)
        path[T_] <- which.max(delta[T_, ])
        for (t in (T_ - 1L):1L)
          path[t] <- psi[t + 1L, path[t + 1L]]
        assignments[idx] <- labels[path]
      } else {
        assignments[idx] <- labels[which.max(delta[1L, ])]
      }
    }
    assignments
  }

  # ── 1. Aggregate to per-position total read depth ──────────────────────────
  cov_dt <- full_read_loh[, .(n_total = .N), by = .(chrom, pos)]
  setorder(cov_dt, chrom, pos)

  # Adaptive depth floor, same approach as compute_loh_map()'s depth_cutoff.
  depth_cutoff <- max(min_depth,
                      floor(median(cov_dt$n_total) - 3 * IQR(cov_dt$n_total)),
                      na.rm = TRUE)
  cov_dt <- cov_dt[n_total >= depth_cutoff]

  empty_segs <- data.table(
    chrom = character(), start = integer(), end = integer(),
    length_bp = integer(), n_snps = integer(),
    depth_state = character(), depth_mean = numeric(), depth_ratio = numeric()
  )

  if (nrow(cov_dt) < 10L) {
    warn_fn("Too few positions with sufficient depth for coverage modeling; returning NA.")
    cov_dt[, `:=`(depth_state = NA_character_, depth_ratio = NA_real_)]
    return(list(coverage_table = cov_dt, coverage_segments = empty_segs,
               baseline_depth = NA_real_))
  }

  # ── 2. Fit 2-state EM mixture on log(depth) ─────────────────────────────────
  fit <- tryCatch(
    fit_depth_mixture(log(cov_dt$n_total)),
    error = function(e) {
      warn_fn(paste0("Depth EM fit error: ", e$message))
      NULL
    }
  )
  if (is.null(fit)) {
    warn_fn("Depth EM fit failed; coverage map will contain no called regions.")
    cov_dt[, `:=`(depth_state = NA_character_, depth_ratio = NA_real_)]
    return(list(coverage_table = cov_dt, coverage_segments = empty_segs,
               baseline_depth = NA_real_))
  }

  # ── 3. Viterbi HMM segmentation (per chromosome) ────────────────────────────
  hmm_states <- tryCatch(
    viterbi_segment_depth(log(cov_dt$n_total), as.character(cov_dt$chrom),
                          fit, trans_stay),
    error = function(e) {
      warn_fn(paste0("Depth Viterbi segmentation error: ", e$message))
      NULL
    }
  )
  if (is.null(hmm_states)) {
    cov_dt[, `:=`(depth_state = NA_character_, depth_ratio = NA_real_)]
    return(list(coverage_table = cov_dt, coverage_segments = empty_segs,
               baseline_depth = NA_real_))
  }
  cov_dt[, depth_state := hmm_states]

  # Baseline = median depth among NORMAL_DEPTH-called positions, genome-wide.
  # Computed BEFORE the HIGH_DEPTH relabel below, which only renames LOW runs
  # and so cannot change it.
  baseline <- cov_dt[depth_state == "NORMAL_DEPTH", median(n_total)]
  if (length(baseline) == 0 || is.na(baseline)) baseline <- median(cov_dt$n_total)
  cov_dt[, depth_ratio := round(n_total / baseline, 3)]

  # ── 4. Collapse into contiguous coverage segments ───────────────────────────
  setorder(cov_dt, chrom, pos)
  cov_dt[, COV_factor := rleid(depth_state), by = chrom]

  # HIGH_DEPTH relabel. The 2-state mixture has no high state: its LOW
  # component is the broader of the two, so it out-scores NORMAL in BOTH
  # tails, and Viterbi hands high-depth runs (subtelomeric pileups,
  # duplications) to LOW_DEPTH (YPD_S09 chrXVI 14,322-23,440: ratio 1.46,
  # labelled LOW). Rename any LOW run whose mean log-depth sits above the
  # NORMAL component's mean. Only the label changes: run boundaries,
  # depth_mean, depth_ratio and the baseline are untouched, so event calls
  # (which read the numeric ratios and boundaries) cannot change. A full
  # 3-state EM was rejected: on unimodal real data it splits the normal mode
  # (S09: 90/98/113x) and would move the segment boundaries the deletion
  # rules use as local flank baselines (.abutting_flank_depth).
  high_runs <- cov_dt[depth_state == "LOW_DEPTH",
                      .(lmean = mean(log(n_total))), by = .(chrom, COV_factor)
                     ][lmean > fit$mu[2]]
  if (nrow(high_runs) > 0)
    cov_dt[high_runs, on = .(chrom, COV_factor), depth_state := "HIGH_DEPTH"]

  coverage_segments <- cov_dt[, .(
    start       = min(pos),
    end         = max(pos),
    length_bp   = max(pos) - min(pos) + 1L,
    n_snps      = .N,
    depth_state = unique(depth_state),
    depth_mean  = round(mean(n_total), 1),
    depth_ratio = round(mean(n_total) / baseline, 3)
  ), by = .(chrom, COV_factor)]
  coverage_segments[, COV_factor := NULL]

  list(
    coverage_table     = cov_dt[, .(chrom, pos, n_total, depth_state, depth_ratio)],
    coverage_segments  = coverage_segments,
    baseline_depth     = baseline
  )
}


# -----------------------------------------------------------------------------
#  get_chromosome_ploidy()
#
#  Estimates copy number per chromosome from per-position read depth.  Uses
#  the same full_read_loh input as compute_coverage_map() — MAPQ-only filtered
#  reads, no base-quality cutoff — so both functions sample the same pileup.
#
#  Algorithm: aggregate to per-position depth, take the genome-wide median as
#  the reference baseline for reference_ploidy copies, divide each
#  chromosome's median depth by that baseline, and round to the nearest
#  integer.  Median is used at both levels for robustness to local depth
#  variation and positional outliers.
#
#  Arguments
#    full_read_loh    : data.table from run_chimera_analysis()$full_read_loh
#    reference_ploidy : expected copy number of a normal chromosome (default 2)
#    min_depth        : hard minimum reads per position; positions below this
#                       are excluded before computing the baseline (default 5)
#
#  Returns a data.table with one row per chromosome:
#    chrom, n_positions, median_depth, depth_ratio, estimated_ploidy
# -----------------------------------------------------------------------------
get_chromosome_ploidy <- function(full_read_loh,
                                   reference_ploidy = 2L,
                                   min_depth        = 5L) {
  cov_dt <- full_read_loh[, .(n_total = .N), by = .(chrom, pos)]
  setorder(cov_dt, chrom, pos)

  depth_cutoff <- max(min_depth,
                      floor(median(cov_dt$n_total) - 3 * IQR(cov_dt$n_total)))
  cov_dt <- cov_dt[n_total >= depth_cutoff]

  baseline <- median(cov_dt$n_total)

  chr_ploidy <- cov_dt[, .(
    n_positions  = .N,
    median_depth = round(median(n_total), 1),
    depth_ratio  = round(median(n_total) / baseline, 3)
  ), by = chrom]

  chr_ploidy[, estimated_ploidy := as.integer(round(depth_ratio * reference_ploidy))]
  chr_ploidy[]
}


# -----------------------------------------------------------------------------
#  Shared plot palette. The overview map, the per-chromosome coverage tab and
#  the read-level haplotype views all draw from here so REF stays one colour
#  and ALT another across every figure the app and the CLI produce.
# -----------------------------------------------------------------------------
# Hues are kept opaque here; the geoms that use them set their own alpha, and
# baking a second alpha into the hex compounds the two (a "#RRGGBB3F" fit line
# drawn at alpha = 0.7 renders at ~17% opacity, which vanished into the pale
# 1N panel background). Amber and mid-green were both rejected for the fit
# line: amber sits ~9 ΔE from the ALT red even for normal colour vision, and
# mid-green lands within ~14 ΔE of the HET gray.
#
# Every colour any plot draws lives in this vector — the app, the CLI and the
# helper plot functions all index into it rather than naming a colour inline,
# so a re-hue is a one-line edit here. Entries are grouped by role: the data
# hues first, then annotation lines, then plot chrome.
CHIMERA_COLOURS <- c(
  # ── Genotype / data hues ─────────────────────────────────────────────────
  ref        = "#3AA2FC",  # REF-fixed LOH, REF SNPs/segments, fused-peak marker
  alt        = "#A51301",  # ALT-fixed LOH, ALT SNPs/segments
  het        = "gray60",   # heterozygous haplotype segments
  # Pale green, legible only because these points carry a black shape-21 ring;
  # do not reuse it for an unstroked fill.
  snp_peak   = "#a8ddb5",  # detected SNP-density peak highlight
  fit_line   = "grey70",   # uniform-coverage fit line

  # ── Aneuploid panel backgrounds (drawn behind everything, alpha 0.5) ─────
  ploidy_low  = "#FCFCDA", # <2N chromosome panel wash
  ploidy_high = "#F6E3FC", # >2N chromosome panel wash
  ploidy_edge = "black",   # border on the ploidy background rectangle

  # ── Annotation / reference lines ─────────────────────────────────────────
  peak_bound = "grey60",       # fused-peak span and selected-region bounds
  subpeak    = "mediumpurple", # individual sub-peak SNPs inside a fused group
  hap_window = "darkorange",   # expanded haplotype-window bounds

  # ── Plot chrome ──────────────────────────────────────────────────────────
  snp_point  = "black",   # SNP coverage point outline (shape 21) and hap label
  grid_minor = "black",   # minor x gridline
  grid_major = "red",     # major x gridline
  caption    = "grey40",  # figure caption text
  na_call    = "grey50",  # SNPs with no REF/ALT call
  na_state   = "black"    # haplotype segments with no SNP_call
)

# -----------------------------------------------------------------------------
#  Recombination event symbols, overlaid on the LOH band at the bp midpoint
#  of each event's recorded start/end span. One symbol per event_class
#  recognised in EVENT_SYMBOL_MAP; event classes not listed are skipped.
# -----------------------------------------------------------------------------
EVENT_SYMBOL_MAP <- c(
  CO_GC                    = "✖", # HEAVY MULTIPLICATION X
  CO_GC_subres             = "✖", # HEAVY MULTIPLICATION X
  NCO_GC                   = "Ο", # GREEK CAPITAL LETTER OMICRON
  NCO_GC_subres            = "Ο", # GREEK CAPITAL LETTER OMICRON (no flanking LOH tract)
  NCO_GC_in_terminal       = "Ο", # GREEK CAPITAL LETTER OMICRON
  GC_UNRESOLVED            = "Ο°", # confirmed GC-type tract (LOH flanked by two binary peaks); NCO/CO undetermined
  GC_ONE_SIDED             = "Ο¹", # one confirmed binary junction peak; other boundary has no peak at all
  CROSSOVER_NO_TRACT       = "✖", # HEAVY MULTIPLICATION X (crossover, tract below LOH resolution)
  DOUBLE_GC                = "ΟΟ", # two NCO gene conversions in one token
  CO_TERM                  = "TCO",
  CO_TERM_PROBABLE         = "TCO*",   # provisional terminal CO; sole junction gap-masked (no peak)
  CO_TERM_GAPPED           = "TCO*",   # fused terminal COs across a SNP-gap; enumerated ("N X TCO*") at plot time
  TCO_CAPTURED_TCO         = "2 X TCO",
  TCO_CAPTURED_TCO_PROBABLE = "2 X TCO*", # inner TCO's proximal junction gap-masked (no peak)
  TERMINAL_DELETION        = "Δ",  # GREEK CAPITAL LETTER DELTA
  DELETION                 = "Δ",  # interstitial hemizygous deletion (HET-bounded, ~half depth)
  `AMBIGUOUS(low_coverage)` = "*"  # low spanning reads; shown as review marker
)

#' add_event_symbols()
#'   Adds a bold symbol layer for recombination events to an existing
#'   chromosome-coverage plot. Symbols are centered horizontally on the event's
#'   bp midpoint (start/end from event_tbl, converted to Kb). Vertical
#'   placement is controlled by `place`:
#'
#'     "center" — symbol centred inside the LOH band, on the same line as the
#'                LOH region rectangles.
#'     "below"  — symbol hangs just outside the far edge of the band, clear of
#'                the coloured rectangles. Used by the overview plot, where a
#'                symbol drawn on top of a short LOH region is unreadable.
#'
#' @param p            ggplot to add the layer to
#' @param event_tbl    data.table with columns event_class, chrom, start, end
#'                      (e.g. results$event_table); NULL/empty is a no-op
#' @param band_ymin    numeric ymin of the LOH band (data units)
#' @param band_ymax    numeric ymax of the LOH band (data units); may be less
#'                      than band_ymin — the band hangs below the axis
#' @param chrom_filter optional chromosome to restrict to (character); NULL
#'                      keeps all rows, relying on facetting (overview plot)
#' @param size         text size passed to geom_text
#' @param place        "center" (default, previous behaviour) or "below"
#' @param gap          for place = "below": clearance between the band edge and
#'                      the near edge of the text, in data units. Defaults to
#'                      15% of the band height.
add_event_symbols <- function(p, event_tbl, band_ymin, band_ymax,
                               chrom_filter = NULL, size = 5,
                               place = c("center", "below"), gap = NULL) {
  place <- match.arg(place)
  if (is.null(event_tbl) || nrow(event_tbl) == 0) return(p)

  ev <- copy(event_tbl)
  ev[, chrom := as.character(chrom)]
  if (!is.null(chrom_filter)) ev <- ev[chrom == chrom_filter]
  ev <- ev[event_class %in% names(EVENT_SYMBOL_MAP)]
  if (nrow(ev) == 0) return(p)

  ev[, x     := (start + end) / 2 / 1000]
  ev[, label := EVENT_SYMBOL_MAP[event_class]]

  # Direction the band grows in: -1 when it hangs below the axis baseline
  # (the usual case), +1 if a caller ever draws it upward. "below" means
  # "further along that direction", so the text always ends up on the far
  # side of the band from the coverage points.
  band_dir <- if (band_ymax >= band_ymin) 1 else -1
  if (place == "below") {
    if (is.null(gap)) gap <- abs(band_ymax - band_ymin) * 0.15
    ev[, y := band_ymax + band_dir * gap]
    # vjust anchors the *near* edge of the text at y, so the label grows away
    # from the band instead of overlapping it.
    text_vjust <- if (band_dir < 0) 1 else 0
  } else {
    ev[, y := (band_ymin + band_ymax) / 2]
    text_vjust <- 0.5
  }
  # Fused gapped terminal crossovers enumerate their component count in the
  # label (e.g. "2 X TCO*"): the asterisk marks the gap-inferred internal
  # junction(s); the number counts the fused terminal crossovers, read from the
  # "N fused terminal crossovers" note (or the n_fused column of older tables).
  # Falls back to the static "TCO*" when no count is available.
  n_tco <- if ("n_fused" %in% names(ev)) as.integer(ev$n_fused) else
    suppressWarnings(as.integer(sub("^.*?(\\d+) fused terminal crossovers.*$", "\\1",
                                    ev$notes, perl = TRUE)))
  ev[, n_tco := n_tco]
  ev[event_class == "CO_TERM_GAPPED" & !is.na(n_tco),
     label := paste0(n_tco, " X TCO*")]

  p + geom_text(
    data        = ev,
    aes(x = x, y = y, label = label),
    fontface    = "bold",
    size        = size,
    vjust       = text_vjust,
    inherit.aes = FALSE
  )
}

# -----------------------------------------------------------------------------
#  Read (facet row) ordering for the read-level plots
#
#  The read-level plots (peak and fused-peak views in app.R, and the evidence
#  and chimeric groups of the Selected Region view) draw one row per read_id. Ordering those rows alphabetically scatters REF->ALT and ALT->REF
#  reads up and down the panel.
#
#  order_reads_by_haplotype() groups reads by their haplotype pattern read
#  left to right -- the run-length sequence of calls, e.g. REF->ALT, ALT->REF,
#  REF->ALT->REF -- and then sorts each group by read length (span of its
#  called SNPs in the plotted window):
#
#    * REF-leading reads sit above ALT-leading reads, so the two reciprocal
#      products of a crossover form two solid colour blocks.
#    * REF-leading reads sort by length ASCENDING and ALT-leading reads
#      DESCENDING, so the longest reads of both orientations meet at the
#      boundary between the blocks, where the switch is easiest to compare.
#    * Within each block the single-switch pattern sits next to that boundary
#      and multi-switch patterns (gene-conversion shaped reads) sit further out
#      (top for REF-leading, bottom for ALT-leading).
#    * Junction position breaks length ties, so reads switching at different
#      SNPs still step in order.
#
#  An earlier version sorted on the junction midpoint alone. That gave a clean
#  staircase on simulated data, but in real peaks most reads switch between
#  the same two SNPs, so the key was nearly all ties and the two orientations
#  and all read lengths came out interleaved (e.g. RAD5_05 chrII 783 kb).
#
#  Reads with a single call throughout have no junction: they are parked below
#  every junction-bearing read, longest first. Reads that are entirely NA never
#  enter the aggregation and are parked last, in their existing order.
#
#  Returns a character vector of read_ids in plot order, suitable for
#  factor(read_id, levels = .).
# -----------------------------------------------------------------------------
order_reads_by_haplotype <- function(dt) {
  # Sort within the group: rt_df arrives in whatever order the filter left it,
  # so "leading allele" has to mean the call at the lowest position, not the
  # call in the first row. as.numeric() keeps the column type identical across
  # groups -- data.table rejects an integer group result once an earlier group
  # returned the double from the /2 midpoint.
  o <- dt[!is.na(IS_REF), {
    ord  <- order(pos)
    p    <- pos[ord]
    ir   <- IS_REF[ord]
    n_sw <- sum(ir[-1L] != ir[-length(ir)])
    t    <- if (n_sw > 0L) {
              k <- which(ir[-1L] != ir[-length(ir)])[1L]
              as.numeric(p[k] + p[k + 1L]) / 2
            } else NA_real_
    .(no_j = n_sw == 0L,
      lead_alt = !ir[1L],
      n_sw = n_sw,
      span = as.numeric(p[length(p)] - p[1L]),
      t    = t)
  }, by = read_id]
  # dir flips the length and pattern keys for the ALT-leading block so both
  # blocks put their longest single-switch reads against the shared boundary.
  # Junction-less reads all take dir -1: longest first.
  o[, dir := ifelse(no_j | lead_alt, -1, 1)]
  o[, `:=`(k_sw = -dir * n_sw, k_span = dir * span)]
  setorder(o, no_j, lead_alt, k_sw, k_span, t, na.last = TRUE)
  # as.character() keeps the return type stable whether or not read_id already
  # arrived as a factor, so callers can re-level an already-ordered table.
  c(as.character(o$read_id),
    setdiff(unique(as.character(dt$read_id)), as.character(o$read_id)))
}

# -----------------------------------------------------------------------------
#  order_reads_by_composition()
#
#  Row ordering for the background group ("Other reads in window") of the
#  Selected Region view, where order_reads_by_haplotype() is the wrong metric.
#  That function anchors on how a read SWITCHES allele, which is the right
#  thing for reads that are chimeric (the peak views, and the evidence and
#  chimeric groups of the region view) but says nothing about the great
#  majority of reads in a window, which never switch: they all collapse into
#  the junction-less bucket and stack by length alone, so the pile reads as
#  noise.
#
#  Sorting on composition instead -- ALT fraction over the plotted window, then
#  start position, then extent (longest first) -- groups the two homologs into
#  contiguous bands. A flank zone in which
#  every read carries the same allele then shows up as a solid block rather
#  than as speckle distributed down the panel, which is the thing the view
#  exists to make visible.
#
#  Returns a character vector of read_ids in plot order, suitable for
#  factor(read_id, levels = .).
# -----------------------------------------------------------------------------
order_reads_by_composition <- function(dt) {
  o <- dt[, {
    ir <- IS_REF[!is.na(IS_REF)]
    list(alt_frac = if (length(ir) > 0L) mean(!ir) else NA_real_,
         start    = min(pos, na.rm = TRUE),
         len      = max(pos, na.rm = TRUE) - min(pos, na.rm = TRUE))
  }, by = read_id]
  # na.last keeps all-NA reads (no callable allele anywhere in the window) at
  # the end rather than sorting them to one homolog's band.
  setorder(o, alt_frac, start, -len, na.last = TRUE)
  as.character(o$read_id)
}

# -----------------------------------------------------------------------------
#  event_evidence_reads()
#
#  Recovers the reads that a chain event was actually called from, together
#  with the flanking zones their homolog identity was voted in.
#
#  Needed because the two detection channels leave different traces. A peak
#  event's reads are recoverable from transition_pos: the peak IS a pile of
#  read junctions. A tract event called by R11c/R11d has no peak by
#  construction -- the tract carries fewer than min_run SNPs in a row, or the
#  reads that cross it failed the base-quality filter that the LOH read set
#  deliberately omits -- so nothing about which reads spoke survives into
#  transition_pos or rt_df. count_tract_junction_reads() knows; this pulls
#  that back off the tokens .make_event() carried onto the event.
#
#  Precedence when a read appears under more than one token of a multi-tract
#  event: switch > return > uninformative. A read that switched homolog
#  anywhere in the event is a switch read for the event.
#
#  Returns list(switch, return, uninformative, zones) where zones is a
#  data.table(side, start, end) of the flank intervals used.
# -----------------------------------------------------------------------------
event_evidence_reads <- function(event) {
  out <- list(switch = character(0), return = character(0),
              uninformative = character(0),
              zones = data.table(side = character(0),
                                 start = integer(0), end = integer(0)))
  if (is.null(event) || is.null(event$tokens)) return(out)

  zl <- list()
  for (tk in event$tokens) {
    if (is.null(tk) || !is.list(tk)) next
    for (pfx in c("tract", "block")) {
      ids <- tk[[paste0(pfx, "_read_ids")]]
      if (!is.null(ids)) {
        # No %||% here: chimera_functions.R is sourced standalone by scripts
        # that do not define it, and base R only gained it in 4.4.
        .g <- function(x) if (is.null(x)) character(0) else as.character(x)
        out$switch        <- c(out$switch,        .g(ids$switch))
        out$return        <- c(out$return,        .g(ids$return))
        out$uninformative <- c(out$uninformative, .g(ids$uninformative))
      }
      for (side in c("L", "R")) {
        z <- tk[[paste0(pfx, "_zone_", side)]]
        if (!is.null(z) && length(z) == 2L && !anyNA(z))
          zl[[length(zl) + 1L]] <- data.table(
            side  = if (side == "L") "left" else "right",
            start = as.integer(z[1]), end = as.integer(z[2]))
      }
    }
  }

  out$switch        <- unique(out$switch)
  out$return        <- unique(setdiff(out$return, out$switch))
  out$uninformative <- unique(setdiff(out$uninformative,
                                      c(out$switch, out$return)))
  if (length(zl) > 0) out$zones <- unique(rbindlist(zl))
  out
}

# -----------------------------------------------------------------------------
#  overview_rds_payload()
#
#  The overview plot's "R Object (.rds)" download (app) and --overview-rds
#  output (CLI). Holds every field build_overview_plot() reads, under the same
#  names, so build_overview_plot(readRDS(f)) redraws the plot as exported:
#  chr_span sets the x-axis length, ploidy_map the aneuploid panel washes,
#  loh_segments the LOH band and event_table the event symbols. ploidy_map is
#  stored resolved (one row per chromosome) rather than as full_read_loh,
#  which it is computed from and which is far larger. Fields not computed yet
#  (LOH / events before the chain analysis has run) are saved as NULL, and the
#  plot omits those layers, as it does in the app.
#
#  results     : results list / reactiveValues from run_chimera_analysis()
#  sample_name : sample label recorded in the file
# -----------------------------------------------------------------------------
overview_rds_payload <- function(results, sample_name) {
  ploidy_map <- if (!is.null(results$ploidy_map)) {
    results$ploidy_map
  } else if (!is.null(results$full_read_loh) && nrow(results$full_read_loh) > 0) {
    get_chromosome_ploidy(results$full_read_loh)
  } else NULL

  list(
    snp_coverage    = copy(results$snp_coverage),
    chromosome_fits = copy(results$chromosome_fits),
    peaks_genomic   = results$peaks_genomic,
    snp_peaks       = results$snp_peaks,
    chr_span        = results$chr_span,
    ploidy_map      = ploidy_map,
    loh_segments    = results$loh_segments,
    event_table     = results$event_table,
    strain_ref      = results$strain_ref,
    strain_alt      = results$strain_alt,
    sample_name     = sample_name,
    app_version     = APP_VERSION
  )
}

# -----------------------------------------------------------------------------
#  Overview plot builder
#
#  Expressed as a plain function that returns a single ggplot object.
#
#  results : the list returned by run_chimera_analysis()
#
#  Strip labels sit on the left of each panel (switch = "y") and read
#  horizontally, wrapped by wrap_chrom_label() so long names are not clipped.
#  Panels run in order_chromosomes() order.
#
#  The X axis upper limit is data-driven: the maximum chromosome length from
#  results$chr_span (in bp, converted to Kb) so the scale is always sized to
#  the longest chromosome in the dataset.
#
#  When results$loh_map is present and contains REF_fixed / ALT_fixed regions,
#  a thin LOH band (4% of the y-axis height) is drawn at the bottom of each
#  chromosome facet panel via geom_rect(), ensuring perfect per-chromosome
#  alignment regardless of the number of chromosomes.  When no loh_map is
#  available the function returns the plain overview plot unchanged.
#
#  When results$event_table is present (set after the chain event caller has
#  run), recombination events are overlaid as bold symbols centered on the
#  LOH band — see add_event_symbols() / EVENT_SYMBOL_MAP above.
# -----------------------------------------------------------------------------
build_overview_plot <- function(results) {

  snp_cov   <- copy(results$snp_coverage)
  fits      <- copy(results$chromosome_fits)
  peaks     <- results$peaks_genomic
  snp_peaks <- results$snp_peaks
  loh_segs_all <- results$loh_segments   # pre-built segment table; NULL if not yet run
  event_tbl    <- results$event_table    # from run_chain_analysis(); NULL if not yet run

  # Strain display names (set by UI inputs; fall back to generic labels)
  strain_ref <- if (!is.null(results$strain_ref) && nzchar(results$strain_ref))
    results$strain_ref else "REF"
  strain_alt <- if (!is.null(results$strain_alt) && nzchar(results$strain_alt))
    results$strain_alt else "ALT"

  # ── Data-driven X axis upper limit ────────────────────────────────────────
  # Use the longest chromosome length from chr_span (bp → Kb).
  # Falls back to the observed maximum SNP position if chr_span is absent.
  if (!is.null(results$chr_span) && nrow(results$chr_span) > 0) {
    x_max_kb <- ceiling(max(results$chr_span$length, na.rm = TRUE) / 1000)
  } else {
    x_max_kb <- ceiling(max(snp_cov$pos_kb, na.rm = TRUE))
  }
  # Round up to the nearest 100 Kb for clean minor-break grid lines
  x_max_kb <- ceiling(x_max_kb / 25) * 25

  # Convert chrom to character so factors don't cause facet alignment issues.
  # Facet order is set once from chrom_levels in facet_grid() below, which
  # applies it to every layer's data alike.
  chrom_levels <- order_chromosomes(
    if (is.factor(snp_cov$chrom)) levels(droplevels(snp_cov$chrom))
    else unique(as.character(snp_cov$chrom)))
  snp_cov[, chrom := as.character(chrom)]
  fits[,    chrom := as.character(chrom)]
  # Strip labels wrap to about three lines for the longest name, 10 chars min
  label_width <- max(10L, ceiling(max(nchar(chrom_levels)) / 3))

  # ── Per-chromosome ploidy panel backgrounds ───────────────────────────────
  # 1N → #FAFBAC, 3N → #FEDBFF, 2N → white (no layer added).
  # fill is mapped through aes() (keyed on the display label) so these
  # backgrounds join the same fill legend as the LOH band colours below.
  PLOIDY_BG     <- c("1" = CHIMERA_COLOURS[["ploidy_low"]],
                     "3" = CHIMERA_COLOURS[["ploidy_high"]])
  PLOIDY_LABELS <- c("1" = "<2N", "3" = ">2N")
  ploidy_dt <- if (!is.null(results$ploidy_map)) {
    #warning("non-null ploidy_map")
    results$ploidy_map
  } else if (!is.null(results$full_read_loh) && nrow(results$full_read_loh) > 0) {
    #warning("There is a full_read_loh value so use this to call get_chromosome_ploidy")
    get_chromosome_ploidy(results$full_read_loh)
  } else {
    #warning("complete fallback")
    data.table()
  }
  aneuploid <- if (nrow(ploidy_dt) > 0)
    ploidy_dt[estimated_ploidy %in% c(1L, 3L)] else data.table()
  has_ploidy_bg <- nrow(aneuploid) > 0
  # alpha < 1 so the panel grid lines (drawn beneath all geom layers by
  # ggplot2 regardless of code order) remain visible through the background
  ploidy_bg_layers <- lapply(seq_len(nrow(aneuploid)), function(i) {
    ploidy_key <- as.character(aneuploid$estimated_ploidy[i])
    geom_rect(
      data        = data.table(chrom       = as.character(aneuploid$chrom[i]),
                                ploidy_call = PLOIDY_LABELS[[ploidy_key]]),
      aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, fill = ploidy_call),
      color       = CHIMERA_COLOURS[["ploidy_edge"]],
      alpha       = 0.5,
      inherit.aes = FALSE
    )
  })

  #browser()

  # ── LOH band / event label geometry ───────────────────────────────────────
  # The band hangs below the x-axis baseline (negative height, ymin = 0) so it
  # sits flush under the number line in every facet. Event symbols used to be
  # drawn centred *inside* the band, where a symbol sitting on a short LOH
  # rectangle was unreadable; they now hang beneath it. To keep the total
  # vertical footprint close to what it was, the band itself is 20% shorter
  # than before (0.15 → 0.12 of the y ceiling).
  y_ceiling       <- max(30, max(snp_cov$n))
  loh_band_h      <- y_ceiling * -0.12  # negative to put it below number line
  event_label_gap <- y_ceiling * 0.02   # band edge → near edge of the text

  # The label lane below the band has to be reserved explicitly: geom_text
  # extents are physical, not data units, so they neither grow the scale nor
  # shrink with it, and an unreserved label is simply clipped at the panel
  # edge. How much of the y range that costs depends on how tall a facet panel
  # ends up, so estimate that from the facet count — both the app and the CLI
  # size the overview at ~1.2 in per chromosome (floor 3 in, cap 16 in), of
  # which ~1.9 in is x-axis, legend and caption chrome. ggplot text size is in
  # mm; ~0.85 of the em is the usable cap height for these glyphs.
  n_facets   <- length(unique(snp_cov$chrom))
  event_size <- if (n_facets <= 2) 5 else 4
  panel_h_in <- max(0.5, (max(3, min(16, n_facets * 1.2)) - 1.9) / n_facets)
  glyph_h_in <- event_size / 25.4 * 0.85
  # lane = f * (band top → lane bottom); solved for lane, with f capped so a
  # very short panel cannot demand an unbounded lane.
  f          <- min(0.4, glyph_h_in / panel_h_in)
  event_lane <- (y_ceiling - loh_band_h + event_label_gap) * f / (1 - f)
  y_floor    <- loh_band_h - event_label_gap - event_lane

  # ── Main coverage panel ────────────────────────────────────────────────────
  p_main <- ggplot(snp_cov, aes(x = pos_kb, y = n)) +
    ploidy_bg_layers +
    geom_line(
      data  = fits,
      aes(x = uniform_pos / 1000, y = uniform_fit),
      color = CHIMERA_COLOURS[["fit_line"]], linewidth = 0.8, alpha = 1.0
    ) +
    geom_point(color = CHIMERA_COLOURS[["snp_point"]], alpha = 0.5, size = 0.5,
               shape = 21) +
    scale_x_continuous(
      limits       = c(0, x_max_kb),
      minor_breaks = seq(0, x_max_kb, 100)
    ) +
    xlab("Position (Kbp)") +
    ylab("Number of Reads") +
    ylim(y_floor, y_ceiling) +
    facet_grid(rows = vars(chrom = factor(chrom, levels = chrom_levels)),
               switch = "y",
               labeller = as_labeller(function(x) wrap_chrom_label(x, label_width))) +
    theme_bw() +
    theme(
      panel.grid.minor.x = element_line(linewidth = 0.05,
                                        color = CHIMERA_COLOURS[["grid_minor"]]),
      panel.grid.major.x = element_line(linewidth = 0.05,
                                        color = CHIMERA_COLOURS[["grid_major"]]),
      strip.background   = element_blank(),
      strip.placement    = "outside",
      axis.text          = element_text(size = rel(1.2)),
      axis.title         = element_text(size = rel(1.5)),
      # Left-hand strips (switch = "y") take strip.text.y.left, which
      # theme_bw() sets to 90 degrees; setting strip.text.y alone left names
      # vertical and clipped to the panel height.
      strip.text.y.left  = element_text(size = rel(1.1), angle = 0, hjust = 1,
                                        lineheight = 0.9, face = "bold")
    )

  # Highlight peak SNP points in blue
  if (!is.null(snp_peaks) && nrow(snp_peaks) > 0) {
    snp_cov_char   <- copy(snp_cov)   # already character from above
    snp_peaks_char <- copy(snp_peaks)
    snp_peaks_char[, chrom := as.character(chrom)]

    peak_highlight <- merge(
      snp_peaks_char[!is.na(snp_pos), .(chrom, pos = snp_pos)],
      snp_cov_char[, .(chrom, pos, pos_kb, n)],
      by = c("chrom", "pos")
    )
    if (nrow(peak_highlight) > 0) {
      p_main <- p_main +
        geom_point(
          data        = peak_highlight,
          aes(x = pos_kb, y = n),
          color       = CHIMERA_COLOURS[["snp_point"]],
          fill        = CHIMERA_COLOURS[["snp_peak"]],
          size        = 2.5,
          shape       = 21,
          alpha       = 0.9,
          inherit.aes = FALSE
        )
    }
  }

  # ── LOH overlay ──────────────────────────────────────────────────────────────────────
  # Rendered as a geom_rect band at the base of each facet panel so that
  # LOH regions are always aligned with their chromosome row without relying
  # on patchwork to synchronize two separate faceted plots.
  #
  # loh_segments is a pre-collapsed segment table from compute_loh_map():
  # one row per contiguous run of the same loh_state.  No inline RLE needed.
  has_loh <- !is.null(loh_segs_all) && nrow(loh_segs_all) > 0 &&
             any(loh_segs_all$loh_state %in% c("REF_fixed", "ALT_fixed"), na.rm = TRUE)

  loh_fixed <- if (has_loh) copy(loh_segs_all[loh_state %in% c("REF_fixed", "ALT_fixed")]) else data.table()
  if (has_loh && nrow(loh_fixed) > 0) {
    # Convert bp coordinates to Kb and ensure chrom matches the coverage plot
    loh_fixed[, xmin  := start / 1000]
    loh_fixed[, xmax  := end   / 1000]
    loh_fixed[, chrom := as.character(chrom)]
    loh_fixed <- loh_fixed[chrom %in% unique(snp_cov$chrom)]
  } else {
    has_loh <- FALSE
  }
  loh_colours <- c(REF_fixed = CHIMERA_COLOURS[["ref"]],
                   ALT_fixed = CHIMERA_COLOURS[["alt"]])

  loh_labels <- c(
    REF_fixed = paste0(strain_ref), # will fix later
    ALT_fixed = paste0(strain_alt)
  )
  loh_caption <- paste0(
    "LOH band (bottom of each panel): blue\u202f=\u202f", strain_ref,
    ", red\u202f=\u202f", strain_alt
  )

  # -- Combined fill legend: ploidy backgrounds + LOH band colours --
  # Both sets of colours are mapped onto the same "fill" aesthetic (ploidy
  # backgrounds via aes(fill = ploidy_call) above) so they share one legend.
  fill_values <- character(0)
  fill_labels <- character(0)

  if (has_ploidy_bg) {
    ploidy_keys  <- unique(as.character(aneuploid$estimated_ploidy))
    ploidy_names <- PLOIDY_LABELS[ploidy_keys]
    fill_values  <- c(fill_values, setNames(PLOIDY_BG[ploidy_keys], ploidy_names))
    fill_labels  <- c(fill_labels, setNames(ploidy_names, ploidy_names))
  }

  if (has_loh) {
    fill_values <- c(fill_values, loh_colours)
    fill_labels <- c(fill_labels, loh_labels)

    p_main <- p_main +
      geom_rect(
        data        = loh_fixed,
        aes(xmin = xmin, xmax = xmax,
            ymin = 0,    ymax = loh_band_h,
            fill = loh_state),
        alpha       = 0.85,
        inherit.aes = FALSE
      )
  }

  if (length(fill_values) > 0) {
    p_main <- p_main +
      scale_fill_manual(
        values = fill_values,
        labels = fill_labels,
        name   = "Panel key",
        drop   = FALSE
      ) +
      theme(
        legend.position  = "bottom",
        legend.title     = element_text(size = rel(1), face = "bold"),
        legend.text      = element_text(size = rel(1))
      )
  }

  if (has_loh) {
    p_main <- p_main +
      labs(caption = loh_caption) +
      theme(plot.caption = element_text(size = rel(1),
                                        colour = CHIMERA_COLOURS[["caption"]]))
  }

  # Event symbols are independent of the LOH band. Sub-resolution classes
  # (CO_GC_subres, CROSSOVER_NO_TRACT, GC_ONE_SIDED, ...) are called from peak
  # evidence alone and by definition leave no fixed tract, so a chromosome can
  # carry events while compute_loh_map() reports nothing but HET. Gating this
  # layer on has_loh silently dropped every symbol on such samples.
  #
  # place = "below": symbols hang under the LOH band instead of sitting on top
  # of the coloured rectangles, which they used to obscure.
  p_main <- add_event_symbols(p_main, event_tbl, band_ymin = 0, band_ymax = loh_band_h,
                              size = event_size, place = "below",
                              gap = event_label_gap)

  p_main
}

# ---------------------------------------------------------------------------
# classify_peak_haplotype()
#   Classifies the haplotype structure under a single detected peak by
#   examining the run-length pattern of SNP_call (REF / ALT / HET) within
#   the peak window.  The window is expanded outward (by SNP-position
#   counting, up to the median read length of reads in the peak) when
#   fewer than zone_min_snps + 1 positions exist on either side of snp_pos.
#
#   Arguments:
#     pk          : single-row data.table from snp_peaks
#     chr_name    : chromosome name (character)
#     rt_df       : full RLE-smoothed read data (data.table with chrom, pos,
#                   read_id, IS_REF columns)
#     touching_ids: read IDs that overlap the peak window (character vector)
#     zone_min_snps: minimum SNPs per side required (integer, default 2L)
#
#   Returns a named list:
#     label      : character label for the peak
#     seg_data   : data.table used for the segment bar (or NULL)
#     win_start  : actual window start used (bp, possibly expanded)
#     win_end    : actual window end used (bp, possibly expanded)
#     expanded   : logical — was the window expanded beyond peak_start/end?
# ---------------------------------------------------------------------------
# ---------------------------------------------------------------------------
# classify_run_pattern()
#   Maps a collapsed run-length sequence of SNP_call values ("REF"/"ALT"/
#   "HET") to a haplotype label. Shared by classify_peak_haplotype() and
#   classify_fused_peak_haplotype() so the two stay in lockstep.
#
#   n_runs == 4, alternating REF/ALT only (REF-ALT-REF-ALT or
#   ALT-REF-ALT-REF), is patchy mismatch-repair conversion -- the middle two
#   runs flip back before the switch settles -- but the overall junction
#   direction is still readable from the first and last run (e.g.
#   REF-ALT-REF-ALT is ultimately a REF->ALT switch), so it's labelled
#   "compound_binary" rather than "undefined" and treated as a binary-type
#   junction downstream (see FUSION_HEURISTICS$eligible_peak_classes and
#   normalize_edge_type_label()). Any other >3-run pattern (mixed with HET,
#   or a different length/order) keeps "undefined" -- its overall direction
#   can't be read off cleanly.
# ---------------------------------------------------------------------------
classify_run_pattern <- function(runs) {
  n_runs <- length(runs)

  if (n_runs == 1L) {
    if      (runs[1] == "HET")                           "internal_crossover"
    else                                                  "undefined"          # single REF or ALT

  } else if (n_runs == 2L) {
    if (runs[1] %in% c("REF","ALT") && runs[2] %in% c("REF","ALT") &&
        runs[1] != runs[2])                               "binary"
    else                                                  "undefined"

  } else if (n_runs == 3L) {
    pat <- paste(runs, collapse = "-")
    if      (pat %in% c("ALT-REF-ALT", "REF-ALT-REF")) "gene_conversion"
    else if (pat %in% c("HET-ALT-HET", "HET-REF-HET")) "internal_crossover"
    else                                                  "undefined"

  } else if (n_runs == 4L) {
    pat <- paste(runs, collapse = "-")
    if (pat %in% c("REF-ALT-REF-ALT", "ALT-REF-ALT-REF")) "compound_binary"
    else                                                  "undefined"

  } else {
    "undefined"
  }
}

# ---------------------------------------------------------------------------
# resolve_undefined_by_phase()
#   Rescue an "undefined" peak whose consensus run pattern contains a FIX
#   (REF- or ALT-fixed) island bounded by HET on both sides -- e.g. the
#   REF-HET-ALT-HET signature produced when a broad smoothed peak straddles a
#   het-flanked LOH island plus a neighbouring tract. Population consensus
#   reads HET on both flanks (the two reciprocal crossover orientations
#   average to ~0.5 at every flank SNP), so classify_run_pattern() can never
#   type it. Individual reads can: phase every read spanning the island by its
#   left- and right-flank majority allele and read the event off the L/R
#   cross-tab.
#
#     switch fraction >= switch_hi, both directions -> reciprocal crossover
#     switch fraction >= switch_hi, one direction   -> one-sided crossover
#     switch fraction <= switch_lo (flanks agree) and
#       >= min_return reads returning across it,
#       >= min_return_frac of the non-switching    -> gene conversion (NCO)
#     otherwise                                     -> stays undefined
#
#   Requires full_read_loh (ALL reads, not just the already-chimeric rt_df) so
#   non-switching reads land in the denominator -- that ratio is exactly what
#   separates a crossover from a fixed conversion patch on a het background.
#   The crossover verdict maps to the existing "internal_crossover" label and
#   the NCO verdict to "gene_conversion", so downstream fusion / event calling
#   handle them with no new label vocabulary.
#
#   The island is detected from the FULL-read consensus (all reads, not the
#   chimeric subset), so it corresponds to a genuine population-level fixed
#   LOH tract rather than a chimeric-read artifact -- the same signal the LOH
#   HMM sees. Its bounds (isl_start, isl_end) are the FIX run's own first/last
#   SNP positions, i.e. the excised LOH tract itself, and are returned so
#   callers can report the rescued event over that tract rather than the broad
#   smoothed peak window or a neighbouring LOH tract the motif scanner anchored
#   to. A peak with no het-bounded fixed island in the full-read consensus
#   (e.g. a fixed tract merely abutting a HET region) is NOT rescued.
#
#   Returns NULL when no rescue applies (caller keeps the undefined label),
#   otherwise list(label, n_support, support_kind, phase_call, phase_frac,
#   phase_n, phase_n_return, phase_n_parental,
#   island_state, island_start, island_end).
# ---------------------------------------------------------------------------
resolve_undefined_by_phase <- function(chr_name, full_read_loh, win_start, win_end,
                                       zone_min_snps, min_span, switch_hi, switch_lo,
                                       min_return = 2L, min_return_frac = 0.20,
                                       match_frac = 0.80) {
  if (is.null(full_read_loh)) return(NULL)

  fr <- full_read_loh[as.character(chrom) == chr_name &
                        pos >= win_start & pos <= win_end]
  if (nrow(fr) == 0L) return(NULL)

  # ── Locate a HET-bounded FIX island in the full-read consensus ───────────
  # Per-position allele balance -> REF/ALT/HET (same thresholds as
  # classify_peak_haplotype), run-length encoded; island bounds are the FIX
  # run's own first/last SNP positions.
  cons <- fr[, .(bal = mean(IS_REF)), by = pos][order(pos)]
  cons[, SNP_call := data.table::fcase(bal < 0.2, "ALT", bal > 0.8, "REF",
                                       default = "HET")]
  cons[, run := data.table::rleid(SNP_call)]
  runs <- cons[, .(SNP_call = SNP_call[1], pmin = min(pos), pmax = max(pos)),
               by = run][order(run)]
  if (nrow(runs) < 3L) return(NULL)
  sv   <- runs$SNP_call
  cand <- which(sv %in% c("REF", "ALT") &
                data.table::shift(sv,  1L) == "HET" &
                data.table::shift(sv, -1L) == "HET")
  if (length(cand) == 0L) return(NULL)
  k         <- cand[which.max(runs$pmax[cand] - runs$pmin[cand])]  # widest island
  isl_start <- runs$pmin[k]
  isl_end   <- runs$pmax[k]
  isl_state <- sv[k]

  # ── Phase every spanning read: left-flank vs right-flank majority allele ──
  # n_in / n_isl: the read's SNPs inside the island, and how many of them carry
  # the island's allele -- the positive in-tract test count_tract_junction_reads()
  # applies to a return.
  isl_is_ref <- identical(isl_state, "REF")
  ph <- fr[, .(
    L = classify_zone_state(pos, IS_REF, win_start,    isl_start - 1L, zone_min_snps),
    R = classify_zone_state(pos, IS_REF, isl_end + 1L, win_end,        zone_min_snps),
    n_in  = sum(pos >= isl_start & pos <= isl_end),
    n_isl = sum(pos >= isl_start & pos <= isl_end & as.logical(IS_REF) == isl_is_ref)
  ), by = read_id][!is.na(L) & !is.na(R)]

  n_span <- nrow(ph)
  if (n_span < min_span) return(NULL)

  n_switch <- sum(ph$L != ph$R)
  frac     <- n_switch / n_span
  n_RtoA   <- sum(ph$L == "REF" & ph$R == "ALT")
  n_AtoR   <- sum(ph$L == "ALT" & ph$R == "REF")

  # Non-switching reads split by which homolog they are. A conversion leaves
  # the converted homolog's reads RETURNING: the other allele on both flanks,
  # the island's allele across it. The donor homolog's reads are PARENTAL: the
  # island's allele throughout. In a diploid the two should be roughly equal.
  #
  # A low switch fraction alone only rules out a crossover. At min-run 1 a
  # single SNP fixed in the consensus raises a peak of its own (every read
  # covering it flips), and the rescue called these NCO by the hundred on
  # SRR_5006 and Qi Spo11, each with every spanning read as its support. Of
  # the 328 such islands across those runs, 156 had no returning read at all
  # and 15 had under 10% returning; the
  # rest sat at 20-60%, as do the SYNv3 ground-truth tracts (0.45, 0.46). So
  # an NCO needs min_return returning reads making up min_return_frac of the
  # non-switching ones.
  #
  # This does NOT separate a one-SNP conversion from a SNP that is not
  # actually heterozygous in the cross: both put the island allele on both
  # homologs, and both read as half returning, half parental.
  in_ok      <- ph$n_in > 0L & ph$n_isl >= match_frac * ph$n_in
  same       <- ph$L == ph$R
  n_return   <- sum(same & ph$L != isl_state & in_ok)
  n_parental <- sum(same & ph$L == isl_state & in_ok)

  mk <- function(label, support, kind, call)
    list(label = label, n_support = support, support_kind = kind, phase_call = call,
         phase_frac = frac, phase_n = n_span, phase_n_return = as.integer(n_return),
         phase_n_parental = as.integer(n_parental), island_state = isl_state,
         island_start = as.integer(isl_start), island_end = as.integer(isl_end))

  if (frac >= switch_hi) {
    mk("internal_crossover", n_switch, "phase_switch",
       if (n_RtoA > 0L && n_AtoR > 0L) "crossover (reciprocal)"
       else                            "crossover (one-sided)")
  } else if (frac <= switch_lo && n_return >= min_return &&
             n_return >= min_return_frac * (n_return + n_parental)) {
    # Support is the reads that show the conversion, not every spanning read.
    mk("gene_conversion", n_return, "phase_return", "gene_conversion (NCO)")
  } else {
    NULL   # ambiguous switch fraction -- leave undefined
  }
}

# ---------------------------------------------------------------------------
# count_gc_pattern_reads()
#   Read support for a "gene_conversion" peak: the number of reads that
#   themselves carry the conversion, i.e. the tract allele across the tract
#   and the flank allele on both sides of it (ALT-REF-ALT or REF-ALT-REF).
#
#   The tract is the middle collapsed run of the consensus (clean_ps$run2 == 2)
#   and its bounds are that run's first/last SNP, so the count is anchored on
#   the fixed SNP(s) rather than on the peak SNP, which often sits one SNP
#   beside the tract. Each flank is called from the read's own SNPs between
#   the window edge and the tract and needs >= zone_min_snps of them (the
#   CLI's --min-run), not ZONE_CALL_HEURISTICS$min_evidence_snps: a read with
#   one flank SNP either side still shows a one-SNP tract at --min-run 1.
#   The tract itself needs one read SNP. Majority votes use the usual
#   ZONE_CALL_HEURISTICS$min_margin, so a single discordant flank SNP is
#   tolerated on a long flank.
# ---------------------------------------------------------------------------
count_gc_pattern_reads <- function(read_win_df, clean_ps, win_start, win_end,
                                   zone_min_snps) {
  run_calls <- clean_ps[, .(SNP_call = as.character(SNP_call[1L]),
                            pmin = min(pos), pmax = max(pos)), by = run2][order(run2)]
  if (nrow(run_calls) != 3L) return(NA_integer_)
  flank_allele <- run_calls$SNP_call[1L]
  tract_allele <- run_calls$SNP_call[2L]
  t_start      <- run_calls$pmin[2L]
  t_end        <- run_calls$pmax[2L]

  pattern <- read_win_df[, {
    sT <- classify_zone_state(pos, IS_REF, t_start, t_end, 1L, min_evidence = 1L)
    sL <- classify_zone_state(pos, IS_REF, win_start, t_start - 1L,
                              zone_min_snps, min_evidence = zone_min_snps)
    sR <- classify_zone_state(pos, IS_REF, t_end + 1L, win_end,
                              zone_min_snps, min_evidence = zone_min_snps)
    .(ok = isTRUE(sT == tract_allele) && isTRUE(sL == flank_allele) &&
           isTRUE(sR == flank_allele))
  }, by = read_id]
  sum(pattern$ok)
}

classify_peak_haplotype <- function(pk, chr_name, rt_df, touching_ids,
                                    zone_min_snps   = 2L,
                                    full_read_loh   = NULL,
                                    phase_min_span  = 5L,
                                    phase_switch_hi = 0.80,
                                    phase_switch_lo = 0.20,
                                    fallback_min_run = 2L,
                                    fallback_min_support = 5L) {
  res <- .classify_peak_haplotype_once(pk, chr_name, rt_df, touching_ids,
                                       zone_min_snps, full_read_loh,
                                       phase_min_span, phase_switch_hi,
                                       phase_switch_lo)
  res$label_min_run <- as.integer(zone_min_snps)

  # ── Coarser-resolution fallback for an undefined peak ───────────────────
  # Below fallback_min_run every single-SNP allele run is kept. A single SNP
  # whose allele differs on BOTH homologs (fixed opposite inside a tract, a
  # miscalled site) then makes every read touching it chimeric, the smoothed
  # transition peak lands on it, and the pooled window reads
  # HET-REF-ALT-REF: the real edge's switching reads are mixed with the other
  # homolog's two flips and the peak is "undefined". At fallback_min_run the
  # flip is filtered out of each read, as it is in the main pipeline at that
  # setting, and the same peak is a clean binary edge. RAD5_05_new_seq chrXVI:
  # the left edge of REF 499,673-509,682 is undefined at min_run 1 (53 reads
  # at the ALT SNP 499,915) and binary at min_run 2 (23 reads).
  #
  # The peak's reads are re-smoothed at fallback_min_run and re-classified;
  # the result is adopted only if it resolves. label_min_run records which
  # resolution typed the peak. The flip itself is NOT discarded: the LOH map
  # still reports it, and the chain rules see it as before.
  if (identical(res$label, "undefined") && !is.null(fallback_min_run) &&
      !is.na(fallback_min_run) && zone_min_snps < fallback_min_run) {
    rs <- .resmooth_peak_reads(rt_df, chr_name, touching_ids, fallback_min_run,
                               pk$peak_start, pk$peak_end)
    if (!is.null(rs)) {
      res2 <- .classify_peak_haplotype_once(pk, chr_name, rs$rt_df, rs$touching_ids,
                                            as.integer(fallback_min_run), full_read_loh,
                                            phase_min_span, phase_switch_hi,
                                            phase_switch_lo)
      # Only a binary edge is taken. That is the case the flip hides; any other
      # label at the coarser resolution is a different claim, and on noisy
      # reads (Qi Spo11, SRR_5006 at min_run 1) re-typing undefined peaks as
      # gene_conversion / internal_crossover turned hundreds of 1-read noise
      # peaks into NCO_GC_subres / CROSSOVER_NO_TRACT calls. "undefined" is
      # what keeps them out at min_run 1.
      #
      # It must also have the support a peak needs to exist at all
      # (fallback_min_support, the run's --min-peak-height): a binary edge seen
      # by one to three reads at the coarser resolution would never have been
      # a peak there, and adopting it demoted CO_TERM_PROBABLE / tract-read
      # calls on Qi Spo11 and SRR_5006 to 0-1-read peak calls.
      if (res2$label %in% c("binary", "compound_binary") &&
          isTRUE(res2$n_support >= fallback_min_support)) {
        res2$label_min_run <- as.integer(fallback_min_run)
        return(res2)
      }
    }
  }
  res
}

# Re-apply the chimeric-read run-length filter at min_run to the reads touching
# a peak (see run_chimera_analysis step 3): drop allele runs shorter than
# min_run, keep reads that are still chimeric, and keep those with a run
# boundary inside the peak window. rt_df holds every SNP call of each chimeric
# read at the pipeline's own min_run, so a coarser min_run can be rebuilt from
# it. Returns list(rt_df, touching_ids), or NULL when no read qualifies.
.resmooth_peak_reads <- function(rt_df, chr_name, touching_ids, min_run,
                                 win_start, win_end) {
  if (is.null(rt_df) || !"ALLELE" %in% names(rt_df)) return(NULL)
  rd <- rt_df[read_id %in% touching_ids & as.character(chrom) == chr_name]
  if (nrow(rd) == 0L) return(NULL)
  rd <- rd[order(read_id, pos)]
  rd[, .runs := rle_helper(ALLELE), by = read_id]
  rd <- rd[.runs >= min_run]
  if (nrow(rd) == 0L) return(NULL)
  rd[, .runs := rle_helper(ALLELE), by = read_id]
  rd <- rd[rd[, .I[.N > min_run & .runs[1] != .N], by = read_id]$V1]
  if (nrow(rd) == 0L) return(NULL)
  sw <- rd[, {
    chg <- which(ALLELE[-1L] != ALLELE[-.N]) + 1L
    .(hit = any(pos[chg] >= win_start & pos[chg - 1L] <= win_end))
  }, by = read_id]
  ids <- sw[hit == TRUE, read_id]
  if (length(ids) == 0L) return(NULL)
  rd[, .runs := NULL]
  list(rt_df = rd, touching_ids = ids)
}

.classify_peak_haplotype_once <- function(pk, chr_name, rt_df, touching_ids,
                                          zone_min_snps   = 2L,
                                          full_read_loh   = NULL,
                                          phase_min_span  = 5L,
                                          phase_switch_hi = 0.80,
                                          phase_switch_lo = 0.20) {

  snp_p    <- pk$snp_pos
  pk_start <- pk$peak_start
  pk_end   <- pk$peak_end
  min_each <- zone_min_snps + 1L        # SNPs required on each side

  # snp_n (from the earlier "detecting chimeric reads" pass, chimera_functions.R
  # transition_pos/pos_count) is the count of already-known-chimeric reads whose
  # own allele-run boundary sits exactly at this SNP -- real read support that
  # exists independently of whether the run-pattern logic below can classify a
  # clean switch type. Used as the n_support fallback whenever this function
  # can't resolve a label (e.g. a nearby second island widens the window into
  # an unrecognised >3-run pattern), so real evidence isn't discarded just
  # because the *type* of switch is ambiguous.
  snp_n_fallback <- suppressWarnings(as.integer(pk$snp_n %||% NA_integer_))

  # All positions available from reads touching this peak on this chromosome
  avail_pos <- sort(unique(
    rt_df[read_id %in% touching_ids & as.character(chrom) == chr_name, pos]
  ))

  if (length(avail_pos) == 0)
    return(list(label = "undefined", seg_data = NULL,
                win_start = pk_start, win_end = pk_end, expanded = FALSE,
                n_support = snp_n_fallback, support_kind = "snp_boundary"))

  # Median read length for the expansion upper limit
  read_lengths <- rt_df[read_id %in% touching_ids & as.character(chrom) == chr_name,
                        .(len = max(pos) - min(pos)), by = read_id]$len
  max_expand   <- median(read_lengths, na.rm = TRUE)
  if (is.na(max_expand) || max_expand <= 0) max_expand <- 0

  # ── Helper: count positions strictly on each side of snp_pos ────────────
  count_left  <- function(s) sum(avail_pos >= s & avail_pos <  snp_p)
  count_right <- function(e) sum(avail_pos >  snp_p & avail_pos <= e)

  win_start <- pk_start
  win_end   <- pk_end
  expanded  <- FALSE

  # ── Expand left if needed ────────────────────────────────────────────────
  if (count_left(win_start) < min_each) {
    cands <- avail_pos[avail_pos < snp_p]
    limit <- snp_p - max_expand          # hard lower bound
    cands <- cands[cands >= limit]
    if (length(cands) >= min_each) {
      new_start <- cands[length(cands) - min_each + 1L]
      if (new_start < win_start) {
        win_start <- new_start
        expanded  <- TRUE
      }
    }
    # If still insufficient after expansion, we proceed; label will be "undefined"
  }

  # ── Expand right if needed ───────────────────────────────────────────────
  if (count_right(win_end) < min_each) {
    cands <- avail_pos[avail_pos > snp_p]
    limit <- snp_p + max_expand
    cands <- cands[cands <= limit]
    if (length(cands) >= min_each) {
      new_end <- cands[min_each]
      if (new_end > win_end) {
        win_end  <- new_end
        expanded <- TRUE
      }
    }
  }

  # ── Build seg_data from the (possibly expanded) window ──────────────────
  win_pos <- avail_pos[avail_pos >= win_start & avail_pos <= win_end]

  # Check we have at least zone_min_snps + 1 on each side now
  n_left  <- sum(win_pos <  snp_p)
  n_right <- sum(win_pos >  snp_p)
  if (n_left < min_each || n_right < min_each) {
    return(list(label = "undefined", seg_data = NULL,
                win_start = win_start, win_end = win_end, expanded = expanded,
                n_support = snp_n_fallback, support_kind = "snp_boundary"))
  }

  # Aggregate IS_REF by position within the window to get SNP_call
  read_win_df <- rt_df[
    read_id %in% touching_ids &
      as.character(chrom) == chr_name &
      pos >= win_start & pos <= win_end
  ]
  if (nrow(read_win_df) == 0)
    return(list(label = "undefined", seg_data = NULL,
                win_start = win_start, win_end = win_end, expanded = expanded,
                n_support = snp_n_fallback, support_kind = "snp_boundary"))

  peak_summary <- read_win_df[, .(
    REF = sum(IS_REF),
    num = .N
  ), by = pos][, allele_balance := REF / num][
    , SNP_call := data.table::fcase(
        allele_balance < 0.2, "ALT",
        allele_balance > 0.8, "REF",
        default = "HET"
    )
  ]
  setorder(peak_summary, pos)
  peak_summary[, run := data.table::rleid(SNP_call)]

  seg_data <- peak_summary[, .(
    xmin     = min(pos) / 1000,
    SNP_call = SNP_call[1]
  ), by = run][order(xmin)][
    , xmax := data.table::shift(xmin, type = "lead", fill = win_end / 1000)
  ][, SNP_call := factor(SNP_call, levels = c("ALT", "HET", "REF"))]

  # ── Classify by run pattern, collapsing sub-min_run noise runs ──────────
  # A run shorter than zone_min_snps (the CLI's --min-run) is treated as a
  # spurious near-fixed site rather than a real recombination signal. Remove
  # such runs and re-derive the run sequence before pattern matching; seg_data
  # is returned unchanged so the plot still shows the full observed pattern.
  # A single-SNP HET run is always dropped: it is an allele-balance blip on
  # noisy reads (e.g. 0.2-0.25), never a tract. At the default min_run of 2
  # this drops every single-SNP run; at min_run 1 a fully fixed single-SNP run
  # is kept, so a one-SNP conversion tract (ALT-REF-ALT) is typed.
  noise_runs <- peak_summary[, .(N = .N, call = SNP_call[1L]), by = run][
    N < zone_min_snps | (N == 1L & call == "HET"), run]
  # clean_ps: the per-position consensus the run pattern is read from, with
  # run2 indexing its collapsed runs (used below to locate a GC tract).
  clean_ps <- peak_summary[!run %in% noise_runs]
  if (nrow(clean_ps) == 0L) clean_ps <- copy(peak_summary)
  clean_ps[, run2 := data.table::rleid(SNP_call)]
  runs <- as.character(clean_ps[, .(SNP_call = SNP_call[1L]), by = run2][order(run2), SNP_call])
  n_runs <- length(runs)
  label  <- classify_run_pattern(runs)

  # ── Count reads individually showing the switch pattern ─────────────────
  # The run pattern above pools all touching reads by position and derives
  # one consensus sequence — it never checks whether any single read itself
  # crosses the junction. For "binary" (one real boundary), "compound_binary"
  # (a binary switch with a patchy, repair-flipped middle -- its flanks still
  # differ, same as plain binary), and "internal_crossover" (a narrow
  # consensus run inside an otherwise heterozygous, unphased flank) labels,
  # count touching reads whose own zone_L (win_start..snp_p) and zone_R
  # (snp_p..win_end) allele calls differ — i.e. reads that are themselves
  # chimeric across this peak, rather than just population-level noise.
  #
  # "gene_conversion" (REF-ALT-REF / ALT-REF-ALT, three runs) can't use the
  # same differ-test: its flanks share the same allele by construction, so
  # state_L == state_R for a genuine GC read and the switch count would
  # always be zero. It also can't split at snp_p: the peak is often anchored
  # one SNP beside the tract, not on it. Support for a GC call is instead the
  # number of reads that themselves show the conversion: the tract allele
  # across the consensus middle run, and the flank allele on BOTH sides of it,
  # each flank called from >= zone_min_snps of the read's own SNPs (see
  # count_gc_pattern_reads).
  # "undefined" (n_runs not in 1..4, or a run pattern that doesn't match any
  # recognised switch type -- e.g. a second nearby island widening the window
  # into a compound multi-run signal) keeps the snp_n fallback set above; it's
  # real per-position read evidence even when the switch type can't be typed.
  n_support    <- snp_n_fallback
  support_kind <- "snp_boundary"
  if (label %in% c("binary", "compound_binary", "internal_crossover", "gene_conversion")) {
    support_kind <- if (label == "gene_conversion") "gc_pattern" else "junction_switch"
    read_states <- read_win_df[, {
      sL <- classify_zone_state(pos, IS_REF, win_start, snp_p, zone_min_snps)
      sR <- classify_zone_state(pos, IS_REF, snp_p, win_end, zone_min_snps)
      .(state_L = sL, state_R = sR)
    }, by = read_id]
    n_support <- if (label == "gene_conversion") {
      count_gc_pattern_reads(read_win_df, clean_ps, win_start, win_end,
                             zone_min_snps)
    } else {
      sum(!is.na(read_states$state_L) & !is.na(read_states$state_R) &
          read_states$state_L != read_states$state_R)
    }
  }

  # ── Phase-based rescue for undefined het-bounded FIX islands ─────────────
  # A REF-HET-ALT-HET-type consensus can't be typed from the pooled run
  # pattern, but the reads spanning the FIX island can be phased individually
  # (see resolve_undefined_by_phase). Only fires when full_read_loh is
  # supplied; otherwise the undefined label stands, preserving prior behaviour.
  phase_call   <- NA_character_
  phase_frac   <- NA_real_
  phase_n      <- NA_integer_
  phase_n_return   <- NA_integer_
  phase_n_parental <- NA_integer_
  island_state <- NA_character_
  island_start <- NA_integer_
  island_end   <- NA_integer_
  if (label == "undefined" && !is.null(full_read_loh)) {
    rescue <- resolve_undefined_by_phase(
      chr_name, full_read_loh, win_start, win_end,
      zone_min_snps, phase_min_span, phase_switch_hi, phase_switch_lo)
    if (!is.null(rescue)) {
      label        <- rescue$label
      n_support    <- rescue$n_support
      support_kind <- rescue$support_kind
      phase_call   <- rescue$phase_call
      phase_frac   <- rescue$phase_frac
      phase_n      <- rescue$phase_n
      phase_n_return   <- rescue$phase_n_return
      phase_n_parental <- rescue$phase_n_parental
      island_state <- rescue$island_state
      island_start <- rescue$island_start
      island_end   <- rescue$island_end
    }
  }

  list(
    label        = label,
    seg_data     = seg_data,
    win_start    = win_start,
    win_end      = win_end,
    expanded     = expanded,
    n_support    = n_support,
    support_kind = support_kind,
    phase_call   = phase_call,
    phase_frac   = phase_frac,
    phase_n      = phase_n,
    phase_n_return   = phase_n_return,
    phase_n_parental = phase_n_parental,
    island_state = island_state,
    island_start = island_start,
    island_end   = island_end
  )
}

# ---------------------------------------------------------------------------
# classify_fused_peak_haplotype()
#   Variant of classify_peak_haplotype() for a fused peak group.
#   The "peak" is represented by fused_pos_bp (anchor), fused_start_bp, and
#   fused_end_bp (window).  touching_ids is the union of all reads from all
#   constituent sub-peaks.  Classification and window-expansion logic is
#   identical to the original; the only differences are which columns are read
#   from the fused group row and that the snp_pos anchor is the group mean.
#
#   Arguments:
#     fg           : single-row data.table from fused_peaks (one row per group,
#                    as produced by the group_rep summary — must contain
#                    fused_pos_bp, fused_start_bp, fused_end_bp)
#     chr_name     : chromosome name (character)
#     rt_df        : full RLE-smoothed read data (data.table)
#     touching_ids : union of reads from all constituent sub-peaks
#     zone_min_snps: minimum SNPs per side required (integer, default 2L)
#
#   Returns the same named list as classify_peak_haplotype():
#     label, seg_data, win_start, win_end, expanded
# ---------------------------------------------------------------------------
classify_fused_peak_haplotype <- function(fg, chr_name, rt_df, touching_ids,
                                          zone_min_snps = 2L) {

  snp_p    <- fg$fused_pos_bp
  pk_start <- fg$fused_start_bp
  pk_end   <- fg$fused_end_bp
  min_each <- zone_min_snps + 1L

  avail_pos <- sort(unique(
    rt_df[read_id %in% touching_ids & as.character(chrom) == chr_name, pos]
  ))

  if (length(avail_pos) == 0)
    return(list(label = "undefined", seg_data = NULL,
                win_start = pk_start, win_end = pk_end, expanded = FALSE))

  read_lengths <- rt_df[read_id %in% touching_ids & as.character(chrom) == chr_name,
                        .(len = max(pos) - min(pos)), by = read_id]$len
  max_expand   <- median(read_lengths, na.rm = TRUE)
  if (is.na(max_expand) || max_expand <= 0) max_expand <- 0

  count_left  <- function(s) sum(avail_pos >= s & avail_pos <  snp_p)
  count_right <- function(e) sum(avail_pos >  snp_p & avail_pos <= e)

  win_start <- pk_start
  win_end   <- pk_end
  expanded  <- FALSE

  if (count_left(win_start) < min_each) {
    cands <- avail_pos[avail_pos < snp_p]
    limit <- snp_p - max_expand
    cands <- cands[cands >= limit]
    if (length(cands) >= min_each) {
      new_start <- cands[length(cands) - min_each + 1L]
      if (new_start < win_start) { win_start <- new_start; expanded <- TRUE }
    }
  }

  if (count_right(win_end) < min_each) {
    cands <- avail_pos[avail_pos > snp_p]
    limit <- snp_p + max_expand
    cands <- cands[cands <= limit]
    if (length(cands) >= min_each) {
      new_end <- cands[min_each]
      if (new_end > win_end) { win_end <- new_end; expanded <- TRUE }
    }
  }

  win_pos <- avail_pos[avail_pos >= win_start & avail_pos <= win_end]
  n_left  <- sum(win_pos <  snp_p)
  n_right <- sum(win_pos >  snp_p)
  if (n_left < min_each || n_right < min_each)
    return(list(label = "undefined", seg_data = NULL,
                win_start = win_start, win_end = win_end, expanded = expanded))

  read_win_df <- rt_df[
    read_id %in% touching_ids &
      as.character(chrom) == chr_name &
      pos >= win_start & pos <= win_end
  ]
  if (nrow(read_win_df) == 0)
    return(list(label = "undefined", seg_data = NULL,
                win_start = win_start, win_end = win_end, expanded = expanded))

  peak_summary <- read_win_df[, .(
    REF = sum(IS_REF),
    num = .N
  ), by = pos][, allele_balance := REF / num][
    , SNP_call := data.table::fcase(
        allele_balance < 0.2, "ALT",
        allele_balance > 0.8, "REF",
        default = "HET"
    )
  ]
  setorder(peak_summary, pos)
  peak_summary[, run := data.table::rleid(SNP_call)]

  seg_data <- peak_summary[, .(
    xmin     = min(pos) / 1000,
    SNP_call = SNP_call[1]
  ), by = run][order(xmin)][
    , xmax := data.table::shift(xmin, type = "lead", fill = win_end / 1000)
  ][, SNP_call := factor(SNP_call, levels = c("ALT", "HET", "REF"))]

  noise_runs <- peak_summary[, .(N = .N, call = SNP_call[1L]), by = run][
    N < zone_min_snps | (N == 1L & call == "HET"), run]
  if (length(noise_runs) > 0L) {
    clean_ps <- peak_summary[!run %in% noise_runs]
    if (nrow(clean_ps) > 0L) {
      clean_ps[, run2 := data.table::rleid(SNP_call)]
      runs <- as.character(clean_ps[, .(SNP_call = SNP_call[1L]), by = run2][order(run2), SNP_call])
    } else {
      runs <- as.character(seg_data$SNP_call)
    }
  } else {
    runs <- as.character(seg_data$SNP_call)
  }
  n_runs <- length(runs)
  label  <- classify_run_pattern(runs)

  list(label = label, seg_data = seg_data,
       win_start = win_start, win_end = win_end, expanded = expanded)
}

# =============================================================================
#  PEAK FUSION FUNCTIONS
#  Moved from app.R so chimera_cli.R can call compute_peak_pairs() without
#  loading Shiny.
# =============================================================================

# ---------------------------------------------------------------------------
#  ZONE-CALL EVIDENCE THRESHOLDS
#
#  A per-read zone call is a majority vote over the read's SNPs inside the
#  zone. With very few SNPs that vote is not informative, and a dead tie
#  (equal REF and ALT counts) used to resolve to REF purely because the
#  comparison was `majority >= 0.5` -- a directional artefact that
#  manufactures spurious REF zone calls and never spurious ALT ones.
#
#  Such calls are indistinguishable from real evidence downstream, where they
#  enter classify_edge_type() as extra distinct L-M-R patterns and push an
#  otherwise-clean gene conversion to "ambiguous". Returning NA instead lets
#  the existing `classifiable` filters drop the read, which is the mechanism
#  already relied on when a read simply has no SNPs in a zone.
#
#    min_evidence_snps : SNPs the read must contribute to the zone before a
#                        call is attempted at all
#    min_margin        : required |REF fraction - 0.5|; below this the zone is
#                        too close to call and returns NA (0.15 keeps 3-SNP
#                        2:1 splits, which sit at 0.167, while rejecting ties)
# ---------------------------------------------------------------------------
ZONE_CALL_HEURISTICS <- list(
  min_evidence_snps = 3L,
  min_margin        = 0.15
)

# ---------------------------------------------------------------------------
# classify_zone_state()
#   For a single read's RLE-smoothed IS_REF vector and positions, return the
#   majority-vote haplotype ("REF" / "ALT") for a defined genomic interval.
#   Returns NA if fewer than min_snps positions fall in the interval, if the
#   read contributes fewer than min_evidence SNPs to the zone, or if the vote
#   is too close to call (see ZONE_CALL_HEURISTICS).
# ---------------------------------------------------------------------------
classify_zone_state <- function(pos_vec, is_ref_vec, zone_start, zone_end, min_snps,
                                min_evidence = ZONE_CALL_HEURISTICS$min_evidence_snps,
                                min_margin   = ZONE_CALL_HEURISTICS$min_margin) {
  idx <- pos_vec >= zone_start & pos_vec <= zone_end
  n_zone <- sum(idx)
  if (n_zone < min_snps || n_zone < min_evidence) return(NA_character_)
  majority <- mean(is_ref_vec[idx], na.rm = TRUE)
  if (is.na(majority)) return(NA_character_)
  if (abs(majority - 0.5) < min_margin) return(NA_character_)
  if (majority >= 0.5) "REF" else "ALT"
}

# ---------------------------------------------------------------------------
# count_tract_junction_reads()
#   Read-level evidence for the OUTCOME of a fixed (LOH) tract: how many reads
#   cross BOTH of its junctions, and what each of those reads does across it.
#
#   A tract's NCO/CO outcome is only ever observable on a read that carries a
#   homolog across both junctions. Given the flanking zones either side, each
#   such read falls into one of three classes:
#
#     return  — same haplotype on both flanks, the opposite state across the
#               tract (REF-ALT-REF / ALT-REF-ALT). The conversion tract closed
#               and the molecule returned to its own homolog: NCO.
#     switch  — a different haplotype on each flank. The molecule changed
#               homolog and stayed changed: CO.
#     uninformative — both flanks already match the tract state: the
#               unconverted homolog running straight through. It says nothing
#               about the event, and inside a fixed tract it is most of the
#               reads present.
#
#   Two subsets of the uninformative reads are counted on their own:
#
#     parental — the tract's allele on both flanks AND across the tract (at
#               match_frac of its in-tract SNPs). In a diploid this homolog
#               exists only under NCO: a crossover leaves every molecule that
#               spans the tract switched, so parental reads count against a
#               CO call the way returns do.
#     opposite — the other allele on both flanks and across the tract. A real
#               LOH tract has no such molecule; reads like this mean the fixed
#               call is not a fixed tract on every homolog.
#
#   The flanking zones are supplied by the caller (from the adjacent chain
#   tokens) rather than taken as a fixed bp window either side. The flank of
#   one tract can be a restored-het island only a few hundred bp wide with
#   another fixed tract just beyond it; a fixed window would reach past the
#   island into that neighbour and read the wrong state.
#
#   The tract's own state comes from the caller (the LOH map already called it),
#   not from a per-read majority vote over the tract zone: a short tract can
#   hold fewer SNPs than classify_zone_state() needs to call a zone at all, and
#   requiring a callable tract zone would make a return impossible to observe
#   there, silently forcing every such tract to "outcome unknown".
#
#   A return must be POSITIVE, though. The read has to carry the tract's allele
#   at >= match_frac of the in-tract SNPs it covers — its own calls, not an
#   inference from the flanks. Scoring an uncallable tract zone as permissive
#   instead makes every opposite-homolog read that merely overlaps the tract a
#   return, which is about half the spanning reads by construction, and turns
#   an allele-balance dip the LOH HMM called fixed on thin evidence into a
#   confidently supported gene conversion. The threshold is a fraction rather
#   than unanimity because a single miscalled base over a multi-kb tract is
#   expected and should not discard the read.
#
#   `del_reads` names reads that are deletion-consistent across the tract (see
#   .tract_deletion_evidence). They are never returns: an absent homolog has
#   converted nothing.
#
#   Returns a list: n_spanning, n_return, n_switch, n_uninformative,
#   n_parental, n_opposite (the last two are subsets of n_uninformative).
# ---------------------------------------------------------------------------
count_tract_junction_reads <- function(full_read_loh, chr_name,
                                       tract_start, tract_end,
                                       left_start,  left_end,
                                       right_start, right_end,
                                       tract_state = NA_character_,
                                       min_snps = 2L,
                                       match_frac = 0.80,
                                       del_reads = character(0)) {
  # The *_reads vectors name the reads behind each count. They exist so the
  # app can plot the evidence for a call that raised no chimera peak: such a
  # call is invisible in the peak channel, so "which reads said so" cannot be
  # recovered downstream from rt_df. Carried through the token onto the event
  # (see annotate_tract_read_support) and consumed by build_region_plot().
  empty <- list(n_spanning = 0L, n_return = 0L, n_switch = 0L,
                n_uninformative = 0L, n_parental = 0L, n_opposite = 0L,
                switch_reads        = character(0),
                return_reads        = character(0),
                uninformative_reads = character(0),
                parental_reads      = character(0))
  if (is.null(full_read_loh) || nrow(full_read_loh) == 0) return(empty)
  if (anyNA(c(tract_start, tract_end, left_start, left_end,
              right_start, right_end)))                    return(empty)
  if (left_end < left_start || right_end < right_start)    return(empty)

  win <- full_read_loh[as.character(chrom) == chr_name &
                         pos >= left_start & pos <= right_end]
  if (nrow(win) == 0) return(empty)

  tract_is_ref <- if (is.na(tract_state)) NA else identical(tract_state, "REF")

  st <- win[, {
    sL   <- classify_zone_state(pos, IS_REF, left_start,  left_end,  min_snps)
    sR   <- classify_zone_state(pos, IS_REF, right_start, right_end, min_snps)
    inM  <- pos >= tract_start & pos <= tract_end
    .(state_L = sL, state_R = sR,
      n_in       = sum(inM),
      n_in_tract = if (is.na(tract_is_ref)) NA_integer_
                   else sum(inM & IS_REF == tract_is_ref))
  }, by = read_id]

  span <- st[!is.na(state_L) & !is.na(state_R)]
  if (nrow(span) == 0) return(empty)

  # Different homolog each side: the molecule changed and stayed changed (CO).
  is_switch <- span$state_L != span$state_R

  # Same homolog both sides, and it is the one the tract is NOT: the molecule
  # left its homolog across the tract and came back (NCO).
  #
  # The read must POSITIVELY carry the tract's allele at the in-tract SNPs it
  # covers. Testing the read's own calls — rather than a zone-majority vote via
  # classify_zone_state() — matters in both directions:
  #
  #   * A short tract (a handful of bp, 1-2 SNPs) is below the zone caller's
  #     min_evidence_snps, so a majority vote can never confirm a genuine
  #     conversion there. The per-read check can.
  #   * Treating an uncallable tract zone as permissive is far worse: every
  #     read of the opposite homolog that merely OVERLAPS the tract then scores
  #     as a return — roughly half the spanning reads by construction — which
  #     manufactures gene conversions out of allele-balance dips that the LOH
  #     HMM called fixed on thin evidence.
  #
  # So: same homolog both flanks, that homolog is not the tract's, and the read
  # agrees with the tract at >= match_frac of the in-tract SNPs it covers. A
  # read that reads as its flanking homolog straight through converted nothing
  # and is not support. The threshold rather than unanimity is deliberate: over
  # a multi-kb tract a single miscalled base is expected, and demanding a
  # perfect run discards real conversions (RAD5_09 chrII 91,510-98,709 is
  # carried by one read that is ALT at 35 of 36 in-tract SNPs).
  #
  # A read that is DELETED across the tract is excluded outright (`del_reads`,
  # from .tract_deletion_evidence). It is the absent homolog, not a conversion,
  # and it can still slip through everything above: on RAD5_03 S288C_chrII
  # 428,804-430,361 read b24a404c registers a deletion at 11 of the tract's 12
  # positions, and its one surviving base call -- a base_qual 10 call at
  # 428,804, the breakpoint itself -- cleared `n_in > 0` and scored 1/1 against
  # match_frac. Two such reads out of seventy carried an NCO_GC call over a
  # hemizygous deletion.
  is_return <- !is_switch & span$n_in > 0L &
               !is.na(tract_state) & span$state_L != tract_state &
               !is.na(span$n_in_tract) &
               span$n_in_tract >= match_frac * span$n_in &
               !(span$read_id %in% del_reads)

  is_uninf <- !is_switch & !is_return

  # Same positive in-tract test as a return, applied to the reads whose flanks
  # already carry the tract's allele (parental) or the other one (opposite).
  in_frac     <- ifelse(span$n_in > 0L, span$n_in_tract / span$n_in, NA_real_)
  is_parental <- is_uninf & !is.na(tract_state) & span$state_L == tract_state &
                 !is.na(in_frac) & in_frac >= match_frac
  is_opposite <- is_uninf & !is.na(tract_state) & span$state_L != tract_state &
                 !is.na(in_frac) & in_frac <= 1 - match_frac

  list(
    n_spanning      = as.integer(nrow(span)),
    n_return        = as.integer(sum(is_return)),
    n_switch        = as.integer(sum(is_switch)),
    n_uninformative = as.integer(sum(is_uninf)),
    n_parental      = as.integer(sum(is_parental)),
    n_opposite      = as.integer(sum(is_opposite)),
    switch_reads        = as.character(span$read_id[is_switch]),
    return_reads        = as.character(span$read_id[is_return]),
    uninformative_reads = as.character(span$read_id[is_uninf]),
    parental_reads      = as.character(span$read_id[is_parental])
  )
}

# ---------------------------------------------------------------------------
# pos_in_fixed_loh()
#   TRUE for each position falling inside a REF_fixed / ALT_fixed segment of the
#   LOH map, i.e. the positions that carry NO phase information.
#
#   classify_zone_state() answers "which allele does this read carry here", and
#   every caller that compares two zones treats that answer as homolog identity.
#   Those are the same thing only where the sample is heterozygous: inside a
#   fixed tract every molecule reads the tract's allele whichever homolog it
#   came from, so a zone state read off such positions is the LOH map echoed
#   back, not evidence about the read. Zones whose job is to establish homolog
#   identity must therefore vote with these positions excluded.
#
#   Segments are non-overlapping and sorted, so findInterval locates each
#   position's candidate segment in one pass.
# ---------------------------------------------------------------------------
pos_in_fixed_loh <- function(loh_segments, chr_name, pos) {
  out <- rep(FALSE, length(pos))
  if (is.null(loh_segments) || nrow(loh_segments) == 0 || length(pos) == 0)
    return(out)
  segs <- loh_segments[as.character(chrom) == chr_name &
                         loh_state %in% c("REF_fixed", "ALT_fixed")]
  if (nrow(segs) == 0) return(out)
  segs <- segs[order(start)]
  i    <- findInterval(pos, segs$start)
  hit  <- i > 0L & !is.na(pos)
  out[hit] <- pos[hit] <= segs$end[i[hit]]
  out
}

# ---------------------------------------------------------------------------
# count_block_junction_reads()
#   The composite-LOH generalisation of count_tract_junction_reads(): read-level
#   evidence for the outcome of a RUN of fixed tracts that no callable
#   heterozygous zone separates.
#
#   Two fixed tracts butted together (or parted only by a single-SNP het island
#   too thin for classify_zone_state() to call) are not two independently
#   observable events. Nothing inside the run carries phase: within a fixed
#   tract every molecule reads the same allele whichever homolog it came from,
#   so the interior says only what the LOH map already said. The only phase
#   information is at the two ends, in the nearest zones that are genuinely
#   heterozygous — which means a read settles the outcome only if it reaches
#   BOTH of them. A read that begins inside the run has no left-hand homolog
#   identity to compare, however far right it travels.
#
#     return  — same haplotype in both flanks: the molecule left its homolog
#               somewhere in the run and came back (NCO).
#     switch  — a different haplotype in each flank: it changed homolog and
#               stayed changed (CO).
#     uninformative — the flanking homolog matches the run's state throughout,
#               i.e. the unconverted homolog reading straight past.
#
#   `tracts` is a list of list(start, end, state) with state "REF"/"ALT", in
#   coordinate order — the run's fixed tracts, gaps between them omitted.
#
#   The "uninformative" test is where this differs from the single-tract case
#   beyond bookkeeping. There, a return required the flanking homolog to differ
#   from the one tract's state. Here it must differ from AT LEAST ONE tract in
#   the run: on an alternating run (HET-ALT-REF-HET) every read differs from
#   something, so both homologs are informative, while on a run that is all one
#   state it reduces exactly to the single-tract rule and the unconverted
#   homolog still scores as uninformative rather than as a conversion.
#
#   The positive in-run match is carried over unchanged and for the same reason
#   (see count_tract_junction_reads): a read must actually carry the run's
#   per-tract alleles at match_frac of the in-run SNPs it covers. Without it,
#   an allele-balance dip the LOH HMM called fixed on thin evidence turns every
#   opposite-homolog read that merely overlaps the run into a gene conversion.
#
#   Parental and opposite reads are counted as in count_tract_junction_reads,
#   and only for a run that is all one state: on an alternating run every
#   flanking homolog differs from some tract, so neither class exists.
#
#   Returns a list: n_spanning, n_return, n_switch, n_uninformative,
#   n_parental, n_opposite.
# ---------------------------------------------------------------------------
count_block_junction_reads <- function(full_read_loh, chr_name, tracts,
                                       left_start,  left_end,
                                       right_start, right_end,
                                       min_snps = 2L,
                                       match_frac = 0.80,
                                       del_reads = character(0)) {
  empty <- list(n_spanning = 0L, n_return = 0L, n_switch = 0L,
                n_uninformative = 0L, n_parental = 0L, n_opposite = 0L,
                switch_reads        = character(0),
                return_reads        = character(0),
                uninformative_reads = character(0),
                parental_reads      = character(0))
  if (is.null(full_read_loh) || nrow(full_read_loh) == 0) return(empty)
  if (length(tracts) == 0)                                 return(empty)
  if (anyNA(c(left_start, left_end, right_start, right_end))) return(empty)
  if (left_end < left_start || right_end < right_start)    return(empty)

  win <- full_read_loh[as.character(chrom) == chr_name &
                         pos >= left_start & pos <= right_end]
  if (nrow(win) == 0) return(empty)

  # Per-position expectation from the LOH map: TRUE where the run is REF-fixed,
  # FALSE where ALT-fixed, NA outside the tracts (gaps, flanks).
  blk_ref <- rep(NA, nrow(win))
  for (tr in tracts) {
    sel <- win$pos >= tr$start & win$pos <= tr$end
    blk_ref[sel] <- identical(tr$state, "REF")
  }
  data.table::set(win, j = "blk_ref", value = blk_ref)

  st <- win[, .(
    state_L    = classify_zone_state(pos, IS_REF, left_start,  left_end,  min_snps),
    state_R    = classify_zone_state(pos, IS_REF, right_start, right_end, min_snps),
    n_in       = sum(!is.na(blk_ref)),
    n_in_block = sum(!is.na(blk_ref) & IS_REF == blk_ref, na.rm = TRUE)
  ), by = read_id]

  span <- st[!is.na(state_L) & !is.na(state_R)]
  if (nrow(span) == 0) return(empty)

  is_switch <- span$state_L != span$state_R

  # The flanking homolog has to differ from at least one tract in the run;
  # otherwise the read is the unconverted homolog reading straight through.
  run_states   <- unique(vapply(tracts, function(tr) as.character(tr$state),
                                character(1)))
  flank_differs <- vapply(span$state_L,
                          function(s) any(run_states != s), logical(1))

  is_return <- !is_switch & flank_differs & span$n_in > 0L &
               span$n_in_block >= match_frac * span$n_in &
               !(span$read_id %in% del_reads)

  is_uninf <- !is_switch & !is_return

  one_state   <- length(run_states) == 1L
  in_frac     <- ifelse(span$n_in > 0L, span$n_in_block / span$n_in, NA_real_)
  is_parental <- is_uninf & one_state & span$state_L == run_states[1] &
                 !is.na(in_frac) & in_frac >= match_frac
  is_opposite <- is_uninf & one_state & span$state_L != run_states[1] &
                 !is.na(in_frac) & in_frac <= 1 - match_frac

  list(
    n_spanning      = as.integer(nrow(span)),
    n_return        = as.integer(sum(is_return)),
    n_switch        = as.integer(sum(is_switch)),
    n_uninformative = as.integer(sum(is_uninf)),
    n_parental      = as.integer(sum(is_parental)),
    n_opposite      = as.integer(sum(is_opposite)),
    switch_reads        = as.character(span$read_id[is_switch]),
    return_reads        = as.character(span$read_id[is_return]),
    uninformative_reads = as.character(span$read_id[is_uninf]),
    parental_reads      = as.character(span$read_id[is_parental])
  )
}

# ---------------------------------------------------------------------------
# classify_edge_type()
#   Given the set of spanning reads (reads with data in all three zones),
#   determine whether the pair represents a gene_conversion, crossover,
#   independent_events, or ambiguous relationship.
#
#   state_df: data.frame with columns read_id, state_L, state_M, state_R
#             (each is "REF", "ALT", or NA)
#   homog_frac: the surviving (non-noise) patterns must be held by at least
#             this fraction of classifiable reads for a positive call. Reads
#             are the unit of evidence: the pattern SET alone treats one
#             dissenting read the same as ten, so a single stray read used to
#             veto an otherwise unanimous verdict.
#   Returns a character scalar.
# ---------------------------------------------------------------------------

# Drops patterns held by less than (1 - homog_frac) of reads as noise and
# reports what fraction of reads the survivors account for, so the set-based
# motif tests below can run on the supported patterns while still refusing to
# call anything when the survivors do not carry the population.
.supported_patterns <- function(patterns, homog_frac) {
  n <- length(patterns)
  if (n == 0) return(list(pats = character(0), kept_frac = 0))
  tab        <- table(patterns)
  keep       <- names(tab)[(tab / n) >= (1 - homog_frac)]
  list(pats = keep, kept_frac = sum(tab[keep]) / n)
}

classify_edge_type <- function(state_df,
                               homog_frac = FUSION_HEURISTICS$homog_frac) {

  # A NULL/NA homog_frac would make every fraction comparison zero-length and
  # silently collapse each call to "ambiguous" rather than erroring, so fail loudly.
  if (length(homog_frac) != 1L || !is.finite(homog_frac) ||
      homog_frac <= 0 || homog_frac > 1)
    stop("classify_edge_type(): homog_frac must be a single value in (0, 1]; got ",
         paste(format(homog_frac), collapse = ", "))

  classifiable <- state_df[!is.na(state_df$state_L) &
                           !is.na(state_df$state_R), ]

  no_middle <- all(is.na(state_df$state_M))

  if (nrow(classifiable) == 0) return("unresolvable")

  classify_lr <- function(df) {
    sup <- .supported_patterns(paste(df$state_L, df$state_R, sep = "-"), homog_frac)
    if (sup$kept_frac >= homog_frac && length(sup$pats) == 2) {
      sorted <- sort(sup$pats)
      if (sorted[1] == "ALT-REF" && sorted[2] == "REF-ALT")
        return("crossover")
    }
    "ambiguous"
  }

  if (no_middle) return(classify_lr(classifiable))

  classifiable_3 <- classifiable[!is.na(classifiable$state_M), ]

  if (nrow(classifiable_3) == 0) return(classify_lr(classifiable))

  patterns <- paste(classifiable_3$state_L,
                    classifiable_3$state_M,
                    classifiable_3$state_R, sep = "-")

  sup         <- .supported_patterns(patterns, homog_frac)
  unique_pats <- sup$pats
  # Not enough of the reads agree on any supported pattern to call anything.
  if (sup$kept_frac < homog_frac || length(unique_pats) == 0) return("ambiguous")

  is_return <- function(p) {
    parts <- strsplit(p, "-")[[1]]
    parts[1] == parts[3] && parts[1] != parts[2]
  }
  all_return <- all(sapply(unique_pats, is_return))
  if (all_return && length(unique_pats) <= 2) return("gene_conversion")

  if (length(unique_pats) == 2) {
    sorted <- sort(unique_pats)
    if ((sorted[1] == "ALT-REF-REF" && sorted[2] == "REF-ALT-ALT"))
      return("crossover")
  }

  no_return <- all(!sapply(unique_pats, is_return))
  if (no_return) return("independent_events")

  return("ambiguous")
}

# ─────────────────────────────────────────────────────────────────────────────
#   FUSION HEURISTICS
# ─────────────────────────────────────────────────────────────────────────────

FUSION_HEURISTICS <- list(

  excluded_peak_classes  = c("gene_conversion", "internal_crossover"),
  eligible_peak_classes  = c("binary", "compound_binary", "undefined"),
  unfusable_edge_types   = c("independent_events", "unresolvable"),
  auto_edge_types        = c("gene_conversion", "crossover"),
  supervised_edge_types  = c("gene_conversion", "crossover", "ambiguous"),

  edge_priority = c(gene_conversion    = 1,
                    crossover          = 2,
                    ambiguous          = 3,
                    independent_events = 4,
                    unresolvable       = 5),

  loh_min_depth    = 5L,
  loh_alt_max      = 0.15,
  loh_ref_min      = 0.85,
  loh_gap_min_frac = 0.5,

  # Fraction of classifiable reads that must agree before a positive edge call
  # is made. Single source of truth for both classify_edge_type() (standard
  # 3-zone path) and classify_loh_crossover_edge() (LOH-crossover path), which
  # previously carried this only as a function-argument default.
  homog_frac       = 0.80
)

# ---------------------------------------------------------------------------
# gap_has_loh()
#   Returns TRUE when any fixed-haplotype segment in loh_segments overlaps
#   the open interval (pos_start, pos_end) on chr_name.
# ---------------------------------------------------------------------------
gap_has_loh <- function(loh_segments, chr_name, pos_start, pos_end) {
  if (is.null(loh_segments) || nrow(loh_segments) == 0) return(FALSE)
  any(
    as.character(loh_segments$chrom) == chr_name &
    loh_segments$loh_state %in% c("REF_fixed", "ALT_fixed") &
    loh_segments$start < pos_end &
    loh_segments$end   > pos_start
  )
}

# gap_loh_state()
#   Returns the loh_state ("REF_fixed" or "ALT_fixed") of the first fixed
#   segment that overlaps (pos_start, pos_end), or NA if none.
# ---------------------------------------------------------------------------
gap_loh_state <- function(loh_segments, chr_name, pos_start, pos_end) {
  if (is.null(loh_segments) || nrow(loh_segments) == 0) return(NA_character_)
  idx <- which(
    as.character(loh_segments$chrom) == chr_name &
    loh_segments$loh_state %in% c("REF_fixed", "ALT_fixed") &
    loh_segments$start < pos_end &
    loh_segments$end   > pos_start
  )
  if (length(idx) == 0) return(NA_character_)
  loh_segments$loh_state[idx[1]]
}

# ---------------------------------------------------------------------------
# peaks_bridge_independent_tracts()
#   TRUE when pk_a already marks the EXIT boundary of an existing fixed LOH
#   segment lying to its own left (away from pk_b), AND pk_b already marks
#   the ENTRY boundary of an existing fixed LOH segment lying to its own
#   right (away from pk_a) -- i.e. both peaks already belong to their own,
#   separately-bounded tracts before this pair is even considered.
#
#   This matters because classify_edge_type()'s 3-zone classifier can't
#   tell "one continuous excursion away and back" (a single GC tract) apart
#   from "two independent same-direction excursions sitting close together"
#   (two separate GC tracts with a short recovery in between): both produce
#   the same state_L == state_R != state_M pattern (e.g. ALT-REF-ALT) and
#   so both get edge_type = "gene_conversion". When that happens between
#   two peaks that each already terminate their own complete tract, fusing
#   them via jaccard/edge_type alone (decide_fusion_mode()'s "automatic"
#   path) would transitively merge two independent LOH events into one
#   fusion group through igraph::components() -- direct LOH evidence
#   bridging the gap itself (loh_in_gap) is required instead.
#
#   win_start_a/win_end_a: peak A's read window (defaults to pos_a for both,
#     giving an exact-match check). Using the full window avoids false
#     negatives when the LOH segment boundary sits a few hundred bp inside
#     the peak window rather than exactly at the SNP anchor.
#
#   Checked BEFORE the a_exits/b_enters heuristic below: if a single fixed
#   segment spans the whole pos_a-pos_b gap by itself, pos_a and pos_b are
#   simply the entry/exit boundaries of that ONE tract, not two independent
#   ones -- regardless of what flanking segments happen to end/start inside
#   the peak windows (a peak is, by construction, always the transition
#   between a tract and its flanking segment, so a_exits/b_enters alone
#   can't tell this apart from the genuinely-independent case).
# ---------------------------------------------------------------------------
peaks_bridge_independent_tracts <- function(loh_segments, chr_name,
                                            pos_a, pos_b,
                                            win_start_a = pos_a, win_end_a = pos_a,
                                            win_start_b = pos_b, win_end_b = pos_b) {
  if (is.null(loh_segments) || nrow(loh_segments) == 0) return(FALSE)
  if (is.na(pos_a) || is.na(pos_b)) return(FALSE)
  segs <- loh_segments[
    as.character(chrom) == chr_name & loh_state %in% c("REF_fixed", "ALT_fixed")
  ]
  if (nrow(segs) == 0) return(FALSE)
  if (any(segs$start <= pos_a & segs$end >= pos_b)) return(FALSE)
  a_exits  <- any(segs$end   >= win_start_a & segs$end   <= win_end_a & segs$end   < pos_b)
  b_enters <- any(segs$start >= win_start_b & segs$start <= win_end_b & segs$start > pos_a)
  a_exits && b_enters
}

# ---------------------------------------------------------------------------
# flanking_tracts_share_state()
#   TRUE when the fixed segment exiting at pos_a and the fixed segment
#   entering at pos_b -- the same two segments peaks_bridge_independent_tracts()
#   keys its a_exits/b_enters check off -- carry the SAME loh_state.
#
#   peaks_bridge_independent_tracts() only asks "is there SOME fixed segment
#   there", never which allele -- so it can't tell a genuine boundary between
#   two independent tracts (different alleles on each side) apart from a
#   pair that simply returns to the SAME background allele on both sides
#   (e.g. ALT [REF island] ALT -- a plain gene-conversion excursion, just
#   represented as three separate loh_segments rows rather than one).
#
#   Used only to refine compute_peak_pairs()'s is_loh_crossover_mode fusion
#   decision, where loh_in_gap is already guaranteed TRUE (the gap is
#   genuinely filled by resolved LOH, not an unresolved HET stretch) --
#   deliberately NOT folded into peaks_bridge_independent_tracts() itself,
#   whose existing bridges_independent_tracts && !loh_in_gap usage in
#   decide_fusion_mode() targets a different scenario (two same-or-different
#   -allele tracts separated by a genuine HET gap) that this refinement
#   should not risk disturbing.
# ---------------------------------------------------------------------------
flanking_tracts_share_state <- function(loh_segments, chr_name,
                                        pos_a, pos_b,
                                        win_start_a = pos_a, win_end_a = pos_a,
                                        win_start_b = pos_b, win_end_b = pos_b) {
  if (is.null(loh_segments) || nrow(loh_segments) == 0) return(FALSE)
  if (is.na(pos_a) || is.na(pos_b)) return(FALSE)
  segs <- loh_segments[
    as.character(chrom) == chr_name & loh_state %in% c("REF_fixed", "ALT_fixed")
  ]
  if (nrow(segs) == 0) return(FALSE)
  exit_state  <- segs[end   >= win_start_a & end   <= win_end_a & end   < pos_b, loh_state]
  enter_state <- segs[start >= win_start_b & start <= win_end_b & start > pos_a, loh_state]
  if (length(exit_state) == 0 || length(enter_state) == 0) return(FALSE)
  exit_state[1] == enter_state[1]
}

# ---------------------------------------------------------------------------
# classify_loh_crossover_edge()
#   LOH-aware two-zone edge classifier for the LOH-crossover probing path.
#
#   state_list: data.frame with columns state_L and state_R (state_M is NA).
#   loh_state:  "REF_fixed" or "ALT_fixed" — the fixed state of the LOH in gap.
#   homog_frac: fraction of classifiable reads that must agree on a crossing
#               or same-state pattern to call CO / GC (default 0.80, matching
#               default_chain_params()$homog_frac). The "left_crossers" /
#               "right_crossers" read sets only test physical reach past the
#               far peak, not allele state along the way — a minority of
#               reads can have already reverted (e.g. a short, independent
#               conversion tract within the gap) before physically reaching
#               the far side. Requiring unanimous agreement among ALL
#               spanning reads let that minority noise flip real CO/GC
#               evidence to "ambiguous"; a majority-vote threshold tolerates it.
#
#   Key difference from classify_edge_type(): a single consistent L-R direction
#   (e.g., all ALT-REF with a REF_fixed LOH) is accepted as crossover evidence
#   because the LOH state itself is the complementary observation.  When
#   classify_edge_type() requires both ALT-REF and REF-ALT patterns, it misses
#   cases where only one crossing direction is observed due to read-length limits.
# ---------------------------------------------------------------------------
classify_loh_crossover_edge <- function(state_list, loh_state,
                                        homog_frac = FUSION_HEURISTICS$homog_frac) {
  loh_allele <- if (isTRUE(loh_state == "REF_fixed")) "REF" else "ALT"
  het_allele <- if (isTRUE(loh_state == "REF_fixed")) "ALT" else "REF"

  classifiable <- state_list[
    !is.na(state_list$state_L) & !is.na(state_list$state_R), ]
  n <- nrow(classifiable)
  if (n == 0) return("unresolvable")

  lr_patterns <- paste(classifiable$state_L, classifiable$state_R, sep = "-")

  co_l_pat   <- paste(het_allele, loh_allele, sep = "-")  # e.g. ALT-REF
  co_r_pat   <- paste(loh_allele, het_allele, sep = "-")  # e.g. REF-ALT
  same_pats  <- c(paste(loh_allele, loh_allele, sep = "-"),
                  paste(het_allele, het_allele, sep = "-"))

  n_crossing <- sum(lr_patterns %in% c(co_l_pat, co_r_pat))
  n_same     <- sum(lr_patterns %in% same_pats)

  if (n_crossing / n >= homog_frac) return("crossover")
  if (n_same     / n >= homog_frac) return("gene_conversion")

  "ambiguous"
}

# ---------------------------------------------------------------------------
# peak_is_fusion_eligible()
# ---------------------------------------------------------------------------
peak_is_fusion_eligible <- function(lbl) {
  is.na(lbl) ||
    lbl %in% FUSION_HEURISTICS$eligible_peak_classes
}

# ---------------------------------------------------------------------------
# normalize_edge_type_label()
#   "compound_binary" peaks (see classify_run_pattern()) are a version of
#   binary peaks for fusion/chain-analysis purposes -- their haplotype_label
#   stays "compound_binary" for display/filtering in --peak-list output, but
#   anywhere that label is read as an edge_type (best_edge_type, et_col) it
#   should behave exactly like "binary". Apply this at the point haplotype_label
#   is promoted to an edge type, not at the source column.
# ---------------------------------------------------------------------------
normalize_edge_type_label <- function(lbl) {
  ifelse(!is.na(lbl) & lbl == "compound_binary", "binary", lbl)
}

# ---------------------------------------------------------------------------
# decide_fusion_mode()
# ---------------------------------------------------------------------------
decide_fusion_mode <- function(edge_type, jaccard, jaccard_threshold,
                               loh_in_gap = FALSE,
                               bridges_independent_tracts = FALSE) {

  if (edge_type %in% FUSION_HEURISTICS$unfusable_edge_types)
    return("none")

  # Both peaks already terminate their OWN separate fixed tract, and no LOH
  # bridges this particular gap: jaccard/edge_type alone are not enough
  # evidence to fuse them into one group (see peaks_bridge_independent_tracts()).
  # Falls to "supervised" rather than "none" so a human can still review and
  # approve it — it just can't fuse silently/automatically.
  if (bridges_independent_tracts && !loh_in_gap &&
      edge_type %in% FUSION_HEURISTICS$auto_edge_types)
    return(if (jaccard > 0) "supervised" else "none")

  if (jaccard >= jaccard_threshold &&
      edge_type %in% FUSION_HEURISTICS$auto_edge_types)
    return("automatic")

  if (loh_in_gap && edge_type %in% FUSION_HEURISTICS$auto_edge_types)
    return("automatic")

  if (jaccard > 0 &&
      edge_type %in% FUSION_HEURISTICS$supervised_edge_types)
    return("supervised")

  if (loh_in_gap && edge_type %in% FUSION_HEURISTICS$supervised_edge_types)
    return("supervised")

  "none"
}

# ---------------------------------------------------------------------------
# label_snp_peaks_haplotypes()
#   Classifies each peak's haplotype run-pattern (binary / gene_conversion /
#   internal_crossover / undefined) via classify_peak_haplotype() -- the
#   per-peak read evidence alone, before any fusion or event calling. Peaks
#   that already carry a non-NA haplotype_label are left untouched, so this
#   can be called again downstream (e.g. by compute_peak_pairs()) at zero
#   extra cost once the caller has already labeled peaks.
#
#   Returns snp_peaks with haplotype_label and n_read_support columns added
#   (or overwritten for previously-unlabeled rows); all other rows/columns
#   are preserved as-is.
# ---------------------------------------------------------------------------
label_snp_peaks_haplotypes <- function(snp_peaks, rt_df, transition_pos,
                                       zone_min_snps = 2L,
                                       full_read_loh = NULL,
                                       fallback_min_support = 5L) {
  out <- copy(snp_peaks)
  if (!"haplotype_label"    %in% names(out)) out[, haplotype_label    := NA_character_]
  if (!"n_read_support"     %in% names(out)) out[, n_read_support     := NA_integer_]
  if (!"n_read_support_kind" %in% names(out)) out[, n_read_support_kind := NA_character_]
  if (!"phase_call"         %in% names(out)) out[, phase_call         := NA_character_]
  if (!"phase_switch_frac"  %in% names(out)) out[, phase_switch_frac  := NA_real_]
  if (!"phase_n_return"     %in% names(out)) out[, phase_n_return     := NA_integer_]
  if (!"phase_n_parental"   %in% names(out)) out[, phase_n_parental   := NA_integer_]
  if (!"phase_island_start" %in% names(out)) out[, phase_island_start := NA_integer_]
  if (!"phase_island_end"   %in% names(out)) out[, phase_island_end   := NA_integer_]
  if (!"label_min_run"      %in% names(out)) out[, label_min_run      := NA_integer_]
  if (nrow(out) == 0) return(out)

  out[, .row_idx := .I]
  for (.chr in unique(as.character(out$chrom))) {
    .chr_p <- out[as.character(chrom) == .chr & !is.na(snp_pos)][order(snp_pos)]
    for (.pi in seq_len(nrow(.chr_p))) {
      .pk <- .chr_p[.pi]
      if (!is.na(.pk$haplotype_label)) next
      .touching <- transition_pos[
        as.character(chrom) == .chr &
          pos >= .pk$peak_start & pos <= .pk$peak_end,
        unique(read_id)
      ]
      if (length(.touching) == 0) {
        # No reads touch this peak's window at all -- same "no evidence"
        # bucket classify_peak_haplotype() itself returns when it can't
        # resolve a label, so callers filtering on "undefined" catch both.
        out[.row_idx == .pk$.row_idx, haplotype_label := "undefined"]
        next
      }
      .hap <- classify_peak_haplotype(.pk, .chr, rt_df, .touching, zone_min_snps,
                                      full_read_loh = full_read_loh,
                                      fallback_min_support = fallback_min_support)
      out[.row_idx == .pk$.row_idx, `:=`(
        haplotype_label    = .hap$label,
        n_read_support     = .hap$n_support,
        n_read_support_kind = .hap$support_kind %||% NA_character_,
        phase_call         = .hap$phase_call   %||% NA_character_,
        phase_switch_frac  = .hap$phase_frac   %||% NA_real_,
        phase_n_return     = .hap$phase_n_return   %||% NA_integer_,
        phase_n_parental   = .hap$phase_n_parental %||% NA_integer_,
        phase_island_start = .hap$island_start %||% NA_integer_,
        phase_island_end   = .hap$island_end   %||% NA_integer_,
        label_min_run      = .hap$label_min_run %||% NA_integer_
      )]
    }
  }
  out[, .row_idx := NULL]
  out[]
}

# ---------------------------------------------------------------------------
# compute_peak_pairs()
#   Takes snp_peaks + rt_df + transition_pos and returns:
#     list(peak_pairs = data.table, fused_peaks = data.table)
#   Pass loh_segments (from compute_loh_map()$loh_segments) to enable LOH
#   promotion of supervised pairs; pass NULL to skip.
# ---------------------------------------------------------------------------
compute_peak_pairs <- function(snp_peaks,
                               rt_df,
                               transition_pos,
                               loh_segments       = NULL,
                               jaccard_threshold  = 0.20,
                               zone_min_snps      = 2L,
                               supervised_override = NULL,
                               homog_frac          = FUSION_HEURISTICS$homog_frac,
                               full_read_loh       = NULL,
                               fallback_min_support = 5L) {

  if (is.null(snp_peaks) || nrow(snp_peaks) == 0)
    return(list(peak_pairs = NULL, fused_peaks = NULL, snp_peaks = snp_peaks))

  peaks_dt <- copy(snp_peaks)
  peaks_dt <- peaks_dt[!is.na(snp_pos)]
  if (nrow(peaks_dt) == 0)
    return(list(peak_pairs = NULL, fused_peaks = NULL, snp_peaks = snp_peaks))
  peaks_dt[, peak_id := .I]
  peaks_dt[, chrom   := as.character(chrom)]

  # ── 0. Label any unlabeled peaks ─────────────────────────────────────────
  # label_snp_peaks_haplotypes() skips peaks that already carry a
  # haplotype_label (e.g. from the app's plot-building loop or the CLI's
  # prior step), so callers that do their own labeling first don't pay twice.
  peaks_dt <- label_snp_peaks_haplotypes(peaks_dt, rt_df, transition_pos, zone_min_snps,
                                         full_read_loh = full_read_loh,
                                         fallback_min_support = fallback_min_support)

  all_pairs <- list()

  for (chr_name in unique(peaks_dt$chrom)) {

    chr_peaks <- peaks_dt[chrom == chr_name][order(snp_pos)]
    if (nrow(chr_peaks) < 2) next

    # This chromosome's read calls, flagged with whether each position is
    # phase-informative (see pos_in_fixed_loh). The OUTER zones of every pair
    # below vote with HET_OK positions only: their job is to say which homolog
    # the read is, and a zone that has drifted inside a neighbouring fixed
    # tract cannot. RAD5_15 S288C_chrI is the case that forced this — both of
    # its pairs were classified entirely off LOH. The 71,796 <-> 74,978 pair's
    # 23 "supporting" reads all lie between 47,514 and 88,796, wholly inside
    # the 28,705-93,531 LOH block, and their unanimous REF-ALT-REF is the LOH
    # map read back to itself; the 74,978 <-> 93,531 pair's single read is ALT
    # across the 2.7 kb ALT tract because that tract is ALT, which scored as a
    # crossover. The MIDDLE zone is deliberately left unmasked: it is the
    # candidate conversion tract, and being fixed is what it is being asked
    # about, not a disqualification.
    chr_rt <- rt_df[as.character(chrom) == chr_name]
    if (nrow(chr_rt) == 0) next
    set(chr_rt, j = "HET_OK",
        value = !pos_in_fixed_loh(loh_segments, chr_name, chr_rt$pos))

    get_peak_reads <- function(pk) {
      transition_pos[
        as.character(chrom) == chr_name &
          pos >= pk$peak_start & pos <= pk$peak_end,
        unique(read_id)
      ]
    }

    read_sets <- lapply(seq_len(nrow(chr_peaks)), function(i) get_peak_reads(chr_peaks[i]))
    names(read_sets) <- chr_peaks$peak_id

    for (j in seq_len(nrow(chr_peaks) - 1L)) {

      pk_a <- chr_peaks[j]
      pk_b <- chr_peaks[j + 1L]

      # Peaks immediately flanking this pair on either side, if any. Reads can
      # be longer than the HET-FIX-HET (or HET-FIX) span being evaluated and
      # carry on into the NEXT recombination domain (e.g. chrI's adjacent
      # 91.3-96.5kb and 101.6-103.7kb LOH tracts, or an independent crossover
      # further out) — without a bound, classify_zone_state's majority vote
      # over an unbounded zone mixes that unrelated downstream signal into
      # this pair's haplotype call.
      prev_pk <- if (j >= 2L) chr_peaks[j - 1L] else NULL
      next_pk <- if (j + 2L <= nrow(chr_peaks)) chr_peaks[j + 2L] else NULL

      label_a <- pk_a$haplotype_label
      label_b <- pk_b$haplotype_label

      if (!peak_is_fusion_eligible(label_a) || !peak_is_fusion_eligible(label_b)) next

      reads_a <- read_sets[[as.character(pk_a$peak_id)]]
      reads_b <- read_sets[[as.character(pk_b$peak_id)]]

      all_pair_reads <- union(reads_a, reads_b)
      if (length(all_pair_reads) == 0) next

      read_lengths <- rt_df[read_id %in% all_pair_reads,
                            .(len = max(pos) - min(pos)), by = read_id]$len
      median_read_len <- median(read_lengths, na.rm = TRUE)
      if (is.na(median_read_len) || median_read_len <= 0) next

      if (is.na(pk_a$snp_pos) || is.na(pk_b$snp_pos)) next

      gap_bp <- pk_b$snp_pos - pk_a$snp_pos
      # Evaluate LOH in the gap before applying the read-length filter; the
      # LOH-crossover path relaxes the filter and uses a different spanning strategy.
      loh_in_gap <- if (!is.null(loh_segments)) {
        gap_has_loh(loh_segments, chr_name, pk_a$snp_pos, pk_b$snp_pos)
      } else {
        FALSE
      }

      # Do both peaks already terminate their OWN separate fixed tract (one
      # exiting tract A, the other entering tract B), with no LOH bridging
      # THIS gap? See peaks_bridge_independent_tracts() for why that
      # combination blocks automatic fusion further down.
      bridges_independent_tracts <- if (!is.null(loh_segments)) {
        peaks_bridge_independent_tracts(loh_segments, chr_name,
                                        pk_a$snp_pos,    pk_b$snp_pos,
                                        win_start_a = pk_a$peak_start,
                                        win_end_a   = pk_a$peak_end,
                                        win_start_b = pk_b$peak_start,
                                        win_end_b   = pk_b$peak_end)
      } else {
        FALSE
      }

      if (!loh_in_gap && (is.na(gap_bp) || gap_bp > median_read_len)) next

      shared_reads <- intersect(reads_a, reads_b)

      # Pre-compute Jaccard so it is available for both the loh_crossover_mode
      # condition below and the standard-path recording.
      n_union_early <- length(union(reads_a, reads_b))
      pre_jaccard   <- if (n_union_early > 0) length(shared_reads) / n_union_early else 0

      # Activates whenever the LOH bridges the gap AND read overlap between the
      # two peaks is below the Jaccard threshold. A read that crosses the LOH
      # boundary only once (the expected crossover pattern) can never land in
      # both reads_a and reads_b, so the ideal case has zero shared reads and
      # low Jaccard. The original == 0 condition failed for small LOH regions
      # (gap < median read length) where a handful of long reads happen to span
      # both boundaries and enter shared_reads — with just 1–2 spanning reads
      # the 3-zone standard path cannot reliably call CO vs. NCO and returns
      # "independent_events", poisoning best_edge_type on both peaks. Switching
      # to jaccard < threshold extends LOH crossover mode to cover these small
      # LOH cases without disturbing pairs where the two peaks genuinely share a
      # large fraction of reads (high Jaccard = not an LOH crossing pattern).
      is_loh_crossover_mode <- loh_in_gap && pre_jaccard < jaccard_threshold

      # Clip the outer zones to the next peak on either side (exclusive of
      # that peak's own anchor position, which belongs to its own pair's
      # evaluation) so a long read's allele calls beyond this HET-FIX-HET
      # span never leak into this pair's classification.
      zone_l_start <- if (!is.null(prev_pk) && !is.na(prev_pk$snp_pos))
        prev_pk$snp_pos + 1 else -Inf
      zone_l_end   <- pk_a$snp_pos
      zone_m_start <- pk_a$snp_pos
      zone_m_end   <- pk_b$snp_pos
      zone_r_start <- pk_b$snp_pos
      zone_r_end   <- if (!is.null(next_pk) && !is.na(next_pk$snp_pos))
        next_pk$snp_pos - 1 else Inf

      # A peak typed through the label fallback (classify_peak_haplotype's
      # fallback_min_run) was only resolvable at the coarser resolution, so
      # its pair's zones are read at that resolution too. At --min-run 1 a
      # zone could otherwise be called from one SNP, and at Q8-12 a single
      # base error turned reads chimeric at both peaks into X-X-X patterns
      # that pushed a clean gene_conversion pair to "ambiguous" (SYNv1 2 kb
      # q10 sweep: 154 of 165 pair_edge:ambiguous NCO tracts).
      pair_zms <- max(c(as.integer(zone_min_snps),
                        suppressWarnings(as.integer(pk_a$label_min_run %||% NA_integer_)),
                        suppressWarnings(as.integer(pk_b$label_min_run %||% NA_integer_))),
                      na.rm = TRUE)

      n_spanning <- 0L
      edge_type  <- "unresolvable"
      n_shared   <- length(shared_reads)
      jaccard    <- 0

      if (is_loh_crossover_mode) {
        # Reads are chimeric on ONE side of the LOH only (they cross at a
        # boundary) so shared_reads (intersect(reads_a, reads_b)) is empty —
        # that's the condition that put us in this branch.
        # Find reads from each set that physically reach the opposite zone.
        # Reach is a question about coordinates, so it is asked of every
        # position; only the state calls below are restricted to HET_OK.
        left_crossers <- if (length(reads_a) > 0)
          chr_rt[read_id %in% reads_a,
                 .(reaches_right = any(pos >= zone_r_start)), by = read_id
          ][reaches_right == TRUE, read_id]
        else character(0)

        right_crossers <- if (length(reads_b) > 0)
          chr_rt[read_id %in% reads_b,
                 .(reaches_left = any(pos <= zone_l_end)), by = read_id
          ][reaches_left == TRUE, read_id]
        else character(0)

        spanning_ids <- unique(c(left_crossers, right_crossers))
        if (length(spanning_ids) == 0) next

        span_df <- chr_rt[read_id %in% spanning_ids]
        if (nrow(span_df) > 0) {
          state_list <- span_df[, {
            sL <- classify_zone_state(pos[HET_OK], IS_REF[HET_OK],
                                      zone_l_start, zone_l_end, pair_zms)
            sR <- classify_zone_state(pos[HET_OK], IS_REF[HET_OK],
                                      zone_r_start, zone_r_end, pair_zms)
            .(state_L = sL, state_M = NA_character_, state_R = sR)
          }, by = read_id]
          # Only reads the classifier can actually use. Counting every read
          # that merely reached the far zone reported support for a verdict
          # those reads took no part in.
          n_spanning <- sum(!is.na(state_list$state_L) & !is.na(state_list$state_R))
          # Use the LOH-aware classifier: a single consistent crossing direction
          # is accepted as crossover evidence when the LOH allele is the
          # complementary observation (classify_edge_type requires both).
          loh_state_in_gap <- gap_loh_state(
            loh_segments, chr_name, pk_a$snp_pos, pk_b$snp_pos)
          edge_type <- if (!is.na(loh_state_in_gap)) {
            classify_loh_crossover_edge(as.data.frame(state_list), loh_state_in_gap,
                                        homog_frac = homog_frac)
          } else {
            classify_edge_type(as.data.frame(state_list), homog_frac = homog_frac)
          }
        }

      } else {
        # Standard path: reads chimeric at both peaks span the gap naturally.
        jaccard  <- pre_jaccard

        spanning_ids <- shared_reads
        span_src     <- chr_rt

        # A fallback-typed peak: re-smooth the shared reads at that resolution
        # (as .resmooth_peak_reads does for the label) and keep only reads that
        # still switch inside BOTH peak windows. A one-SNP flip at each peak
        # made the unconverted homolog look chimeric at both, and its
        # ALT-ALT-ALT / REF-REF-REF reads then outvoted the returns.
        if (pair_zms > zone_min_snps && length(spanning_ids) > 0) {
          rs_a <- .resmooth_peak_reads(chr_rt, chr_name, spanning_ids, pair_zms,
                                       pk_a$peak_start, pk_a$peak_end)
          rs_b <- .resmooth_peak_reads(chr_rt, chr_name, spanning_ids, pair_zms,
                                       pk_b$peak_start, pk_b$peak_end)
          spanning_ids <- if (is.null(rs_a) || is.null(rs_b)) character(0)
                          else intersect(rs_a$touching_ids, rs_b$touching_ids)
          if (length(spanning_ids) > 0) span_src <- rs_a$rt_df
        }

        if (length(spanning_ids) > 0) {
          span_df <- span_src[read_id %in% spanning_ids]

          if (nrow(span_df) > 0) {
            state_list <- span_df[, {
              sL <- classify_zone_state(pos[HET_OK], IS_REF[HET_OK],
                                        zone_l_start, zone_l_end, pair_zms)
              sM <- classify_zone_state(pos, IS_REF, zone_m_start, zone_m_end, pair_zms)
              sR <- classify_zone_state(pos[HET_OK], IS_REF[HET_OK],
                                        zone_r_start, zone_r_end, pair_zms)
              .(state_L = sL, state_M = sM, state_R = sR)
            }, by = read_id]

            # See the crossover branch: classifiable reads only.
            n_spanning <- sum(!is.na(state_list$state_L) & !is.na(state_list$state_R))
            edge_type  <- classify_edge_type(as.data.frame(state_list),
                                             homog_frac = homog_frac)
          }
        }
      }

      pair_key <- paste0(chr_name, "_", pk_a$peak_id, "_", pk_b$peak_id)

      # How much phase information each outer zone actually held, so a pair
      # that could not be classified for want of heterozygosity is legible in
      # the step CSVs rather than just showing up as "unresolvable".
      zl_het <- length(unique(chr_rt$pos[chr_rt$HET_OK &
                        chr_rt$pos >= zone_l_start & chr_rt$pos <= zone_l_end]))
      zr_het <- length(unique(chr_rt$pos[chr_rt$HET_OK &
                        chr_rt$pos >= zone_r_start & chr_rt$pos <= zone_r_end]))

      # Determine fusion_mode for this pair.
      # is_loh_crossover_mode fires when LOH fills the gap AND no read is
      # chimeric at both peaks (expected: each read crosses the boundary once).
      # That description fits two very different situations:
      #   (a) !bridges_independent_tracts: the two peaks are the entry/exit
      #       boundaries of the SAME LOH tract — fuse them automatically.
      #   (b)  bridges_independent_tracts: each peak already exits its own
      #       independent LOH tract into this gap — these are the two flanks of
      #       a crossover point and must not be merged.
      #
      # bridges_independent_tracts() itself only checks whether SOME fixed
      # segment ends near pos_a and SOME fixed segment starts near pos_b --
      # not which allele. When those two flanking segments carry the SAME
      # loh_state (e.g. ALT [REF island] ALT), the pair isn't bridging two
      # independent tracts at all -- it's returning to the same background
      # allele on both sides, i.e. case (a) in different bookkeeping clothes
      # (the background got split into separate loh_segments rows around the
      # embedded excursion, not because it's actually two unrelated events).
      # flanking_tracts_share_state() catches that and lets it fuse.
      independent_tracts_here <- bridges_independent_tracts &&
        !flanking_tracts_share_state(loh_segments, chr_name, pk_a$snp_pos, pk_b$snp_pos,
                                     win_start_a = pk_a$peak_start, win_end_a = pk_a$peak_end,
                                     win_start_b = pk_b$peak_start, win_end_b = pk_b$peak_end)

      # Case (a) still needs the pair to have actually been classified. The
      # crossover-mode branch reached "automatic" from the geometry alone --
      # LOH fills the gap, no read is chimeric at both peaks -- on the tacit
      # assumption that the reads crossing it produced a verdict. Once the
      # outer zones are restricted to phase-informative positions they may
      # produce none at all, and an edge carrying no verdict is not evidence
      # for a merge. On RAD5_15 S288C_chrI that would have fused the 74,978
      # and 93,531 peaks -- 18.5 kb apart, zero classifiable reads between
      # them -- because its only competitor for peak 2 in the DP below had
      # itself just dropped to zero weight.
      unfusable_here <- edge_type %in% FUSION_HEURISTICS$unfusable_edge_types

      fusion_mode <- if (is_loh_crossover_mode && unfusable_here) {
        "none"
      } else if (is_loh_crossover_mode && !independent_tracts_here) {
        "automatic"
      } else if (is_loh_crossover_mode) {
        "none"
      } else {
        decide_fusion_mode(
          edge_type                  = edge_type,
          jaccard                    = jaccard,
          jaccard_threshold          = jaccard_threshold,
          loh_in_gap                 = loh_in_gap,
          bridges_independent_tracts = bridges_independent_tracts
        )
      }

      if (!is.null(supervised_override) && pair_key %in% supervised_override) {
        if (fusion_mode == "supervised") fusion_mode <- "automatic"
      }

      all_pairs[[length(all_pairs) + 1L]] <- data.table(
        pair_key     = pair_key,
        chrom        = chr_name,
        peak_id_a    = pk_a$peak_id,
        peak_id_b    = pk_b$peak_id,
        snp_pos_a    = pk_a$snp_pos,
        snp_pos_b    = pk_b$snp_pos,
        gap_bp       = gap_bp,
        median_read_len_bp = round(median_read_len),
        n_reads_a    = length(reads_a),
        n_reads_b    = length(reads_b),
        n_shared     = n_shared,
        n_spanning   = n_spanning,
        zone_l_het_snps = zl_het,
        zone_r_het_snps = zr_het,
        jaccard      = round(jaccard, 4),
        loh_in_gap   = loh_in_gap,
        bridges_independent_tracts = bridges_independent_tracts,
        edge_type    = edge_type,
        fusion_mode  = fusion_mode
      )
    }
  }

  pairs_dt <- if (length(all_pairs) > 0) {
    rbindlist(all_pairs)
  } else {
    data.table(
      pair_key           = character(), chrom        = character(),
      peak_id_a          = integer(),   peak_id_b    = integer(),
      snp_pos_a          = numeric(),   snp_pos_b    = numeric(),
      gap_bp             = numeric(),   median_read_len_bp = numeric(),
      n_reads_a          = integer(),   n_reads_b    = integer(),
      n_shared           = integer(),   n_spanning   = integer(),
      zone_l_het_snps    = integer(),   zone_r_het_snps = integer(),
      jaccard            = numeric(),   loh_in_gap   = logical(),
      bridges_independent_tracts = logical(),
      edge_type          = character(), fusion_mode  = character()
    )
  }

  auto_edges <- pairs_dt[fusion_mode == "automatic"]

  # Cap transitive fusion at 2 peaks per group. Pairs are only ever formed
  # between snp-adjacent peaks (see the `for (j in seq_len(nrow(chr_peaks) -
  # 1L))` loop above), so the "automatic" edges on a chromosome form disjoint
  # PATHS, never branches -- a peak can end up on two automatic edges only by
  # sitting at the shared boundary of two adjacent embedded excursions (e.g.
  # peak B in an A-B-C alternating REF/ALT/REF run, where A-B flanks one
  # excursion and B-C flanks the next). decide_fusion_mode()'s loh_in_gap
  # bypass makes *every* adjacent pair along such a run look "automatic" in
  # isolation -- there is always LOH "in the gap" between consecutive peaks
  # by construction -- so igraph::components() would transitively chain the
  # whole run into one multi-peak group with no upper bound on length. That
  # collapses two (or more) independently-evidenced excursions into a single
  # incoherent blob (visible downstream as a spurious multi-peak
  # "compound_binary" classification at fusion-group scale -- a label whose
  # original intent, from classify_run_pattern()'s n_runs==4 case, was a
  # tight noisy flip-back *within one peak's own local window*, not a merge
  # of independently-resolvable kb-scale segments).
  #
  # Since automatic edges only ever form a path, "cap every group at 2
  # peaks" is a maximum-weight independent edge set on a path: pick the
  # non-adjacent subset of edges (no peak used by more than one kept edge)
  # that maximises total evidentiary weight. A local "keep whichever edge is
  # heavier at this peak" greedy is NOT sufficient here -- e.g. a 3-edge
  # chain weighted 22-11-4 greedily keeps only edge 1 (11 loses to 22 at
  # their shared peak, then 4 loses to 11 at *its* shared peak, leaving just
  # one edge kept), when the actual best non-overlapping selection is edges
  # 1 and 3 together (22+4=26 > either edge alone) -- exactly the "outer
  # pair, outer pair, drop the middle" shape a longer alternating run should
  # resolve to. Solved with the standard weighted-interval-scheduling DP.
  #
  # n_spanning (not jaccard) is the weight: it is populated consistently by
  # both routes to "automatic" (the plain jaccard-threshold path and the
  # is_loh_crossover_mode path), whereas jaccard itself is always exactly 0
  # for crossover-mode edges by construction (see above) even when they are
  # well supported by many physically-crossing reads -- comparing on jaccard
  # would make every crossover-mode edge look artificially weakest.
  #
  # Edges that lose the DP's selection are downgraded to "supervised" rather
  # than dropped entirely, so the pairwise evidence is still visible in
  # peak_pairs / --peak-list and a human can approve the wider merge -- it
  # just no longer happens silently.
  if (nrow(auto_edges) > 0) {
    ae <- copy(auto_edges)
    ae[, weight := fifelse(is.na(n_spanning), 0, as.numeric(n_spanning))]
    # ae inherits pairs_dt's generation order (chromosome-by-chromosome,
    # left-to-right by peak position), so consecutive rows are adjacent
    # unless a non-automatic pair broke the run -- start a new chain
    # whenever the previous edge's right peak isn't this edge's left peak.
    ae[, new_chain := c(TRUE, chrom[-1] != chrom[-.N] | peak_id_a[-1] != peak_id_b[-.N])]
    ae[, chain_id := cumsum(new_chain)]

    keep_pair_keys <- character(0)
    for (cid in unique(ae$chain_id)) {
      chain <- ae[chain_id == cid]
      k <- nrow(chain)
      if (k == 1L) {
        keep_pair_keys <- c(keep_pair_keys, chain$pair_key)
        next
      }
      w <- chain$weight
      # dp[i+1] = best total weight achievable using only edges 1..i of this
      # chain; take[i+1] records whether edge i is part of that optimum.
      # Adjacent edges in a path always conflict (they share the peak
      # between them), so taking edge i rules out edge i-1.
      dp   <- numeric(k + 1L)
      take <- logical(k + 1L)
      dp[2] <- w[1]; take[2] <- TRUE
      for (i in 2:k) {
        skip_val <- dp[i]
        take_val <- dp[i - 1L] + w[i]
        if (take_val > skip_val) {
          dp[i + 1L] <- take_val; take[i + 1L] <- TRUE
        } else {
          dp[i + 1L] <- skip_val; take[i + 1L] <- FALSE
        }
      }
      sel <- logical(k)
      i <- k
      while (i >= 1L) {
        if (take[i + 1L]) { sel[i] <- TRUE; i <- i - 2L } else { i <- i - 1L }
      }
      keep_pair_keys <- c(keep_pair_keys, chain$pair_key[sel])
    }

    downgrade_keys <- setdiff(auto_edges$pair_key, keep_pair_keys)
    if (length(downgrade_keys) > 0) {
      pairs_dt[pair_key %in% downgrade_keys, fusion_mode := "supervised"]
      auto_edges <- pairs_dt[fusion_mode == "automatic"]
    }
  }

  peaks_dt[, fusion_group := peak_id]

  if (nrow(auto_edges) > 0) {
    if (!requireNamespace("igraph", quietly = TRUE)) {
      if (nzchar(system.file(package = "igraph")))
        stop("Package 'igraph' is installed but could not be loaded (a system library is probably ",
             "missing; on Debian/Ubuntu: apt-get install libglpk40 libxml2). It is required for peak fusion.")
      stop("Package 'igraph' is required for peak fusion. Install with: install.packages('igraph')")
    }
    g <- igraph::graph_from_data_frame(
      d        = auto_edges[, .(from = peak_id_a, to = peak_id_b)],
      directed = FALSE,
      vertices = data.frame(name = peaks_dt$peak_id)
    )
    comps <- igraph::components(g)
    mem   <- comps$membership
    peaks_dt[, fusion_group := mem[as.character(peak_id)]]
  }

  # n_read_support is intentionally left off this aggregate: it's a per-peak
  # value already present on peaks_dt (set above, or carried in from the
  # caller), and merging it back in from here would just collide with that
  # column. Self-classifying peak classes (gene_conversion / internal_crossover)
  # are excluded from automatic fusion entirely
  # (FUSION_HEURISTICS$excluded_peak_classes), so their fusion_group is always
  # a singleton -- the per-peak value already equals what a group aggregate
  # would produce.
  fused_coords <- peaks_dt[, .(
    fused_pos_bp    = round(mean(snp_pos,    na.rm = TRUE)),
    fused_start_bp  = min(peak_start, na.rm = TRUE),
    fused_end_bp    = max(peak_end,   na.rm = TRUE),
    n_sub_peaks     = .N,
    constituent_ids = paste(peak_id, collapse = ",")
  ), by = fusion_group]

  peaks_dt <- merge(peaks_dt, fused_coords, by = "fusion_group", all.x = TRUE)

  get_peak_edge_info <- function(pid) {
    rel_pairs <- pairs_dt[peak_id_a == pid | peak_id_b == pid]
    lbl       <- peaks_dt[peak_id == pid, haplotype_label]
    own_label <- if (length(lbl) && !is.na(lbl)) lbl else NA_character_
    # compound_binary is a version of binary for edge_type purposes -- see
    # normalize_edge_type_label(); own_label feeds best_edge_type below, which
    # downstream chain-analysis code compares against "binary" directly.
    own_label <- normalize_edge_type_label(own_label)

    if (nrow(rel_pairs) == 0) {
      # Singleton — no pairs evaluated.  Use the peak's own haplotype_label so
      # callers can show something informative (e.g. "internal_crossover") instead
      # of NA.
      return(data.table(peak_id            = pid,
                        best_edge_type     = own_label,
                        best_fusion_mode   = NA_character_,
                        adjacent_pair_keys = NA_character_))
    }
    # Prefer auto-fusion pairs over supervised/none pairs.  Without this, a
    # supervised gene_conversion pair (edge_priority=1) can outrank an automatic
    # crossover pair (edge_priority=2), making the peak appear supervised even
    # though it is already committed to an auto-fusion group.
    auto_rel <- rel_pairs[fusion_mode == "automatic"]
    pool     <- if (nrow(auto_rel) > 0) auto_rel else rel_pairs
    pool[, priority := FUSION_HEURISTICS$edge_priority[edge_type]]
    best <- pool[which.min(priority)]

    # A pair's edge_type only stands in for this peak's OWN self-classification
    # when the pair actually fused it (fusion_mode == "automatic"). An
    # evaluated-but-unconfirmed ("supervised"/"none") pair describes this
    # peak's relationship to its *neighbor*, not this peak's own identity —
    # promoting it here would let the neighbor's verdict masquerade as a
    # self-classifying label (e.g. a genuinely "binary" peak reading as
    # "gene_conversion"), which lets single-peak rules fire on borrowed
    # evidence instead of leaving the peak available to rules that combine
    # both flanking peaks.
    best_edge <- if (nrow(auto_rel) > 0) best$edge_type else own_label

    data.table(
      peak_id            = pid,
      best_edge_type     = best_edge,
      best_fusion_mode   = best$fusion_mode,
      adjacent_pair_keys = paste(rel_pairs$pair_key, collapse = ";")
    )
  }

  edge_info <- rbindlist(lapply(peaks_dt$peak_id, get_peak_edge_info))
  peaks_dt  <- merge(peaks_dt, edge_info, by = "peak_id", all.x = TRUE)

  # Write haplotype labels back to a clean copy of snp_peaks so callers don't
  # need to re-run classify_peak_haplotype and the CLI can drop its standalone
  # labeling step.
  snp_peaks_out <- copy(snp_peaks)
  if (!"haplotype_label" %in% names(snp_peaks_out))
    snp_peaks_out[, haplotype_label := NA_character_]
  if (!"n_read_support" %in% names(snp_peaks_out))
    snp_peaks_out[, n_read_support := NA_integer_]
  if (!"label_min_run" %in% names(snp_peaks_out))
    snp_peaks_out[, label_min_run := NA_integer_]
  if (!"n_read_support_kind" %in% names(snp_peaks_out))
    snp_peaks_out[, n_read_support_kind := NA_character_]
  label_map <- peaks_dt[, .(snp_pos, chrom, haplotype_label, n_read_support,
                            n_read_support_kind, label_min_run)]
  snp_peaks_out[label_map, on = .(snp_pos, chrom),
                `:=`(haplotype_label = i.haplotype_label,
                     n_read_support  = i.n_read_support,
                     n_read_support_kind = i.n_read_support_kind,
                     label_min_run   = i.label_min_run)]

  list(
    peak_pairs  = pairs_dt,
    fused_peaks = peaks_dt,
    snp_peaks   = snp_peaks_out
  )
}
