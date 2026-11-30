# =============================================================================
#  R03p (rule_tco_captured_tco_gapped): a terminal CO laid over an earlier
#  terminal CO whose proximal HET->LOH junction is hidden in a wide SNP gap.
#
#  Token chains are modelled on CPT_S09 U3483_chrXII (masked_v2 SNPs):
#    TEL | H ..451,730 | G 32.7 kb | ALT 484,455-857,501 | G | REF 859,109-tel | TEL
#  with one binary junction peak at 859,109 and none at the gap.
#
#  Run from the repo root:
#    Rscript -e 'testthat::test_dir("tests/testthat")'
# =============================================================================

library(testthat)
suppressPackageStartupMessages(library(data.table))
source(testthat::test_path("..", "..", "chimera_functions.R"))
source(testthat::test_path("..", "..", "loh_chain_analysis.R"))

params <- default_chain_params()

mk_peak <- function(pos, edge = "binary", n = 53L) {
  list(snp_pos = pos, fused_pos_bp = pos, peak_start = pos - 1000L,
       peak_end = pos + 1000L, best_edge_type = edge, edge_type = edge,
       n_spanning = n, n_spanning_kind = "junction_switch")
}

# Right-arm chain. gap_bp sets the H->F gap; prox_peak adds a peak at the
# H|F junction (the R03 case); depth sets the inner tract's depth ratio.
s09_chain <- function(gap_bp = 32724L, prox_peak = FALSE, depth = 0.75,
                      dist_edge = "binary", dist_n = 53L) {
  chr_len <- 1090500L
  h_end   <- 451730L
  f_start <- h_end + gap_bp + 1L
  pk_d    <- mk_peak(859109L, dist_edge, dist_n)
  pk_p    <- if (prox_peak) mk_peak(f_start) else NULL
  toks <- list(
    make_token("TEL", start = 1L, end = 14362L),
    make_token("H", "HET", 14363L, h_end, n_snps = 2917L, depth_ratio = 0.77,
               peak_right = pk_p),
    make_token("G", start = h_end + 1L, end = f_start - 1L),
    make_token("F", "ALT_fixed", f_start, 857501L, n_snps = 1752L,
               depth_ratio = depth, peak_over = pk_d, peak_left = pk_p),
    make_token("G", start = 857502L, end = 859108L),
    make_token("F", "REF_fixed", 859109L, 1060174L, n_snps = 747L,
               depth_ratio = 0.80, peak_over = pk_d),
    make_token("TEL", start = 1060175L, end = chr_len)
  )
  list(chrom = "U3483_chrXII", chr_len = chr_len, snp_start = 14363L,
       snp_end = 1060174L, tokens = toks)
}

# Left-arm mirror of the same structure.
mirror_chain <- function(ch) {
  L <- ch$chr_len + 1L
  flip_pk <- function(p) if (is.null(p)) NULL else
    modifyList(p, list(snp_pos = L - p$snp_pos, fused_pos_bp = L - p$fused_pos_bp,
                       peak_start = L - p$peak_end, peak_end = L - p$peak_start))
  toks <- lapply(rev(ch$tokens), function(t) {
    nt <- make_token(t$type, t$state, L - t$end, L - t$start, t$n_snps,
                     t$depth_ratio, peak_over = flip_pk(t$peak_over),
                     peak_left = flip_pk(t$peak_right),
                     peak_right = flip_pk(t$peak_left))
    nt
  })
  list(chrom = ch$chrom, chr_len = ch$chr_len, snp_start = L - ch$snp_end,
       snp_end = L - ch$snp_start, tokens = toks)
}

match_at_inner <- function(ch) {
  i <- which(vapply(ch$tokens, function(t) identical(t$state, "ALT_fixed"), logical(1)))
  rule_tco_captured_tco_gapped$match_fn(ch$tokens, i, ch, params)
}

classes <- function(res) vapply(res$events, `[[`, character(1), "event_class")

test_that("R03p is ordered after R03 and before R02", {
  ids <- vapply(MOTIF_RULES, `[[`, character(1), "id")
  p <- match("R03p_tco_captured_tco_gapped", ids)
  expect_false(is.na(p))
  expect_lt(match("R03_tco_captured_tco", ids), p)
  expect_lt(p, match("R02_terminal_loh", ids))
})

test_that("CPT_S09 chrXII shape: inner gap-masked tract is kept as TCO_CAPTURED_TCO_PROBABLE", {
  ch <- s09_chain()
  m  <- match_at_inner(ch)
  expect_false(is.null(m))
  expect_equal(m$pk$snp_pos, 859109L)            # exposed as m$pk for claim tracking
  expect_equal(m$gap_bp, 32724L)

  ev <- rule_tco_captured_tco_gapped$fire_fn(m, ch, params)$event
  expect_equal(ev$event_class, "TCO_CAPTURED_TCO_PROBABLE")
  expect_equal(c(ev$start, ev$end), c(484455L, 1060174L))
  expect_equal(ev$n_support, 53L)
  expect_match(ev$notes, "32.7 kb SNP-gap")
  expect_false("TCO_CAPTURED_TCO_PROBABLE" %in% HIGH_CONF_CLASSES)  # review only
})

test_that("full scan calls one TCO_CAPTURED_TCO_PROBABLE and no CO_TERM", {
  res <- scan_chain(s09_chain(), params)
  expect_equal(classes(res), "TCO_CAPTURED_TCO_PROBABLE")
})

test_that("left-arm orientation is handled", {
  ch <- mirror_chain(s09_chain())
  expect_false(is.null(match_at_inner(ch)))
  expect_equal(classes(scan_chain(ch, params)), "TCO_CAPTURED_TCO_PROBABLE")
})

test_that("a proximal junction peak leaves the call to R03", {
  ch <- s09_chain(prox_peak = TRUE)
  expect_null(match_at_inner(ch))
  expect_equal(classes(scan_chain(ch, params)), "TCO_CAPTURED_TCO")
})

test_that("R03p does not fire on a narrow gap, low depth, or a weak distal peak", {
  expect_null(match_at_inner(s09_chain(gap_bp = params$provisional_tco_min_gap_bp - 1L)))
  expect_null(match_at_inner(s09_chain(depth = params$depth_drop - 0.05)))
  expect_null(match_at_inner(s09_chain(dist_n = params$min_span - 1L)))
  expect_null(match_at_inner(s09_chain(dist_edge = "undefined")))
})
