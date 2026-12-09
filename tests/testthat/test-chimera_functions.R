# =============================================================================
#  Unit tests for the pure helpers in chimera_functions.R.
#
#  Run from the repo root:
#    Rscript -e 'testthat::test_dir("tests/testthat")'
# =============================================================================

library(testthat)
source(testthat::test_path("..", "..", "chimera_functions.R"))

# -----------------------------------------------------------------------------
#  whittaker() / rle_helper()
# -----------------------------------------------------------------------------
test_that("whittaker returns short inputs unchanged", {
  expect_identical(whittaker(c(1, 5, 2)), c(1, 5, 2))
})

test_that("whittaker leaves a straight line untouched and keeps length", {
  y <- seq(0, 10, length.out = 50)
  expect_equal(whittaker(y, lambda = 100), y, tolerance = 1e-8)
  set.seed(1)
  noisy <- sin(seq(0, 6, length.out = 200)) + rnorm(200, sd = 0.2)
  z <- whittaker(noisy, lambda = 50)
  expect_length(z, 200)
  # Smoothing must reduce roughness (sum of squared second differences).
  expect_lt(sum(diff(z, differences = 2)^2), sum(diff(noisy, differences = 2)^2))
})

test_that("rle_helper gives per-position run lengths", {
  expect_identical(rle_helper(c("a", "a", "b", "c", "c", "c")),
                   c(2L, 2L, 1L, 3L, 3L, 3L))
})

# -----------------------------------------------------------------------------
#  File loaders
# -----------------------------------------------------------------------------
test_that("load_chr_size reads a .fai and rejects a FASTA or malformed file", {
  fai <- tempfile(fileext = ".fai")
  writeLines(c("chrI\t230218\t6\t60\t61", "chrII\t813184\t234067\t60\t61"), fai)
  dt <- load_chr_size(fai)
  expect_named(dt, c("CHROM", "length"))
  expect_equal(dt$CHROM, c("chrI", "chrII"))
  expect_equal(dt$length, c(230218, 813184))

  fa <- tempfile(fileext = ".fa")
  writeLines(c(">chrI", "ACGT"), fa)
  expect_error(load_chr_size(fa), "looks like a FASTA")

  bad <- tempfile(fileext = ".txt")
  writeLines(c("chrI\tabc", "chrII\tdef"), bad)
  expect_error(load_chr_size(bad), "not a .fai index")
})

test_that("load_snp_data keeps only biallelic SNPs from a VCF", {
  vcf <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
    "chrI\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1",
    "chrI\t200\t.\tAT\tA\t40\tPASS\t.\tGT\t0/1",
    "chrI\t300\t.\tC\tT,G\t30\tPASS\t.\tGT\t0/1",
    "chrII\t50\t.\tG\tC\t60\tPASS\t.\tGT\t0/1"), vcf)
  dt <- load_snp_data(vcf)
  expect_named(dt, c("CHROM", "POS", "REF", "ALT", "QUAL"))
  expect_equal(dt$POS, c(100L, 50L))
  expect_equal(dt$CHROM, c("chrI", "chrII"))
})

test_that("load_snp_data reads a plain CSV", {
  csv <- tempfile(fileext = ".csv")
  writeLines(c("CHROM,POS,REF,ALT,extra", "chrI,100,A,G,x", "chrI,200,C,T,y"), csv)
  dt <- load_snp_data(csv)
  expect_named(dt, c("CHROM", "POS", "REF", "ALT"))
  expect_equal(nrow(dt), 2L)
})

# -----------------------------------------------------------------------------
#  split_alignment_units()
# -----------------------------------------------------------------------------
test_that("split_alignment_units returns input unchanged without a flag column", {
  rd <- data.table(read_id = "r1", chrom = "chr1", pos = c(100L, 200L))
  expect_identical(split_alignment_units(rd), rd)
})

test_that("split_alignment_units splits a discontinuous seam that skips SNPs", {
  # r2 supplies the site list (six SNPs); r1's supplementary resumes at 500
  # with read_pos restarting near 0, skipping the SNPs at 300 and 400.
  rd <- rbind(
    data.table(read_id = "r2", chrom = "chr1", flag = 0L,
               pos = seq(100L, 600L, 100L), read_pos = seq(10L, 510L, 100L)),
    data.table(read_id = "r1", chrom = "chr1", flag = c(0L, 0L, 2048L, 2048L),
               pos = c(100L, 200L, 500L, 600L), read_pos = c(10L, 110L, 5L, 105L)))
  out <- split_alignment_units(rd)
  expect_equal(nrow(out), nrow(rd))
  expect_equal(out$pos, rd$pos)                       # input order preserved
  expect_equal(out[read_id %like% "^r1"]$read_id, c("r1", "r1", "r1#2", "r1#2"))
  expect_true(all(out[pos %in% 1:600 & flag == 0L & read_id %like% "^r2"]$read_id == "r2"))
  expect_false(any(c(".ord", ".rp", ".rec", ".unit") %in% names(out)))
})

test_that("split_alignment_units rejoins seams that skip no SNP or run in step", {
  sites <- data.table(read_id = "bg", chrom = "chr1", flag = 0L,
                      pos = seq(100L, 600L, 100L), read_pos = seq(10L, 510L, 100L))
  # r3: seam between adjacent SNPs 300 and 400 -> nothing skipped.
  r3 <- data.table(read_id = "r3", chrom = "chr1", flag = c(0L, 0L, 0L, 2048L, 2048L),
                   pos = c(100L, 200L, 300L, 400L, 500L),
                   read_pos = c(10L, 110L, 210L, 5L, 105L))
  # r4: skips 300/400 but read_pos advances in step with the reference.
  r4 <- data.table(read_id = "r4", chrom = "chr1", flag = c(0L, 0L, 2048L, 2048L),
                   pos = c(100L, 200L, 500L, 600L), read_pos = c(10L, 110L, 410L, 510L))
  out <- split_alignment_units(rbind(sites, r3, r4))
  expect_false(any(grepl("#", out$read_id)))
})

test_that("split_alignment_units keeps a strand flip split", {
  rd <- data.table(read_id = "r5", chrom = "chr1", flag = c(0L, 0L, 16L, 16L),
                   pos = c(100L, 200L, 300L, 400L), read_pos = c(10L, 110L, 5L, 105L))
  out <- split_alignment_units(rd)
  expect_equal(out$read_id, c("r5", "r5", "r5#2", "r5#2"))
})

# -----------------------------------------------------------------------------
#  Chromosome ordering and labels
# -----------------------------------------------------------------------------
test_that("order_chromosomes sorts Roman, Arabic and accession names", {
  expect_equal(order_chromosomes(c("chrX", "chrII", "chrM", "chrI")),
               c("chrI", "chrII", "chrX", "chrM"))
  expect_equal(order_chromosomes(c("chr10", "chr2", "chr1")),
               c("chr1", "chr2", "chr10"))
  expect_equal(order_chromosomes(c("NC_001135.5", "NC_001133.9", "NC_001134.8")),
               c("NC_001133.9", "NC_001134.8", "NC_001135.5"))
})

test_that("order_chromosomes groups two-genome references in FASTA order", {
  expect_equal(
    order_chromosomes(c("S288C_chrII", "SK1_chrI", "S288C_chrI", "SK1_chrII")),
    c("S288C_chrI", "S288C_chrII", "SK1_chrI", "SK1_chrII"))
})

test_that("order_chromosomes keeps FASTA order when names are unreadable", {
  expect_equal(order_chromosomes("chrI"), "chrI")
  expect_equal(order_chromosomes(c("contig_b", "contig_a")), c("contig_b", "contig_a"))
})

test_that("wrap_chrom_label breaks long names at separators and chr words", {
  expect_equal(wrap_chrom_label("chrI"), "chrI")
  expect_equal(wrap_chrom_label("S288C_chrXVI"), "S288C_\nchrXVI")
  expect_equal(wrap_chrom_label("NC_001133.9"), "NC_001133.9")
  expect_true(is.na(wrap_chrom_label(NA_character_)))
})

# -----------------------------------------------------------------------------
#  check_peak_cutoffs()
# -----------------------------------------------------------------------------
test_that("check_peak_cutoffs validates height and fraction", {
  ok <- check_peak_cutoffs(3, 0.25)
  expect_length(ok$errors, 0)
  expect_length(ok$warnings, 0)

  expect_length(check_peak_cutoffs(0, 0.25)$errors, 1)
  expect_length(check_peak_cutoffs(2.5, 0.25)$errors, 1)
  expect_length(check_peak_cutoffs(3, 1.5)$errors, 1)
  expect_length(check_peak_cutoffs(3, NA)$errors, 1)

  hi <- check_peak_cutoffs(3, 0.6)
  expect_length(hi$errors, 0)
  expect_match(hi$warnings, "above 0.5")
})

# -----------------------------------------------------------------------------
#  Peak / edge labels
# -----------------------------------------------------------------------------
test_that("classify_run_pattern maps run sequences to haplotype labels", {
  expect_equal(classify_run_pattern("HET"), "internal_crossover")
  expect_equal(classify_run_pattern("REF"), "undefined")
  expect_equal(classify_run_pattern(c("REF", "ALT")), "binary")
  expect_equal(classify_run_pattern(c("REF", "HET")), "undefined")
  expect_equal(classify_run_pattern(c("ALT", "REF", "ALT")), "gene_conversion")
  expect_equal(classify_run_pattern(c("HET", "REF", "HET")), "internal_crossover")
  expect_equal(classify_run_pattern(c("REF", "HET", "ALT")), "undefined")
  expect_equal(classify_run_pattern(c("REF", "ALT", "REF", "ALT")), "compound_binary")
  expect_equal(classify_run_pattern(c("REF", "HET", "ALT", "HET")), "undefined")
  expect_equal(classify_run_pattern(c("REF", "ALT", "REF", "ALT", "REF")), "undefined")
})

test_that("normalize_edge_type_label folds compound_binary into binary", {
  expect_equal(normalize_edge_type_label(c("compound_binary", "binary", "gene_conversion", NA)),
               c("binary", "binary", "gene_conversion", NA))
})

# -----------------------------------------------------------------------------
#  LOH segment lookups
# -----------------------------------------------------------------------------
loh_segs <- data.table(
  chrom     = c("chrI", "chrI", "chrI", "chrII"),
  start     = c(1000L, 5000L, 9000L, 100L),
  end       = c(2000L, 6000L, 9500L, 900L),
  loh_state = c("REF_fixed", "HET", "ALT_fixed", "ALT_fixed"))

test_that("gap_has_loh / gap_loh_state find fixed segments overlapping a gap", {
  expect_true(gap_has_loh(loh_segs, "chrI", 1500, 3000))
  expect_equal(gap_loh_state(loh_segs, "chrI", 1500, 3000), "REF_fixed")
  expect_equal(gap_loh_state(loh_segs, "chrI", 8000, 9200), "ALT_fixed")
  # HET segments and abutting (open-interval) gaps do not count.
  expect_false(gap_has_loh(loh_segs, "chrI", 4000, 7000))
  expect_false(gap_has_loh(loh_segs, "chrI", 2000, 3000))
  expect_true(is.na(gap_loh_state(loh_segs, "chrIII", 0, 1e6)))
  expect_false(gap_has_loh(NULL, "chrI", 0, 1e6))
  expect_true(is.na(gap_loh_state(loh_segs[0], "chrI", 0, 1e6)))
})

test_that("pos_in_fixed_loh flags positions inside fixed segments only", {
  pos <- c(500L, 1000L, 1500L, 2000L, 2001L, 5500L, 9200L, NA)
  expect_equal(pos_in_fixed_loh(loh_segs, "chrI", pos),
               c(FALSE, TRUE, TRUE, TRUE, FALSE, FALSE, TRUE, FALSE))
  expect_equal(pos_in_fixed_loh(loh_segs, "chrII", c(50L, 500L)), c(FALSE, TRUE))
  expect_equal(pos_in_fixed_loh(NULL, "chrI", 1:3), rep(FALSE, 3))
  expect_equal(pos_in_fixed_loh(loh_segs, "chrI", integer(0)), logical(0))
})

# -----------------------------------------------------------------------------
#  compute_coverage_map(): depth states
# -----------------------------------------------------------------------------
# full_read_loh has one row per read per position; compute_coverage_map() only
# counts rows, so a synthetic pileup is each position repeated n_total times.
synthetic_pileup <- function(depths, chrom = "chrS") {
  data.table(chrom = chrom, pos = rep(seq_along(depths) * 100L, times = depths))
}

test_that("compute_coverage_map labels a high-depth block HIGH_DEPTH, not LOW_DEPTH", {
  set.seed(42)
  # 1,000 positions at ~100x, a 120-position block at ~50x (hemizygous) and a
  # 120-position block at ~150x (pileup/duplication).
  depth <- rpois(1000, 100)
  depth[201:320] <- rpois(120, 50)
  depth[601:720] <- rpois(120, 150)
  cm <- compute_coverage_map(synthetic_pileup(depth))
  tab <- cm$coverage_table

  majority <- function(idx) names(which.max(table(tab$depth_state[idx])))
  expect_equal(majority(201:320), "LOW_DEPTH")
  expect_equal(majority(601:720), "HIGH_DEPTH")
  expect_equal(majority(c(1:200, 321:600, 721:1000)), "NORMAL_DEPTH")
  expect_false(any(tab$depth_state[601:720] == "LOW_DEPTH"))
  expect_true(all(tab$depth_state %in% c("LOW_DEPTH", "NORMAL_DEPTH", "HIGH_DEPTH")))

  # Baseline stays the median of NORMAL positions; segment labels are
  # consistent with their depth.
  expect_equal(cm$baseline_depth,
               median(tab[depth_state == "NORMAL_DEPTH", n_total]))
  segs <- cm$coverage_segments
  expect_true(all(segs[depth_state == "HIGH_DEPTH", depth_ratio] > 1))
  expect_true(all(segs[depth_state == "LOW_DEPTH",  depth_ratio] < 1))
})
