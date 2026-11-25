## ---------------------------------------------------------------------------
## rna_map_intronic.R
##
## The positional RBP motif analysis, as ONE analysis. It reads the per-position
## match counts that rna_map.R wrote, tests the intronic positions only, corrects
## within each comparison and database, attaches the motif families, and writes
## a single result object. Nothing downstream should ever need a second version
## of this analysis to compare against.
##
## WHY ONLY INTRONIC POSITIONS
##   The exonic arm of every window is a fixed 50 nt whatever the exon's real
##   length. On a shorter exon that arm runs past the exon and into the flanking
##   intron, so the window holds intronic sequence that it is not supposed to
##   hold. This is uneven between the groups: at 8 years 37% of the exons losing
##   inclusion are under 50 nt against 11% of the comparison exons, so a motif
##   that is commoner in introns than in exons can score in that group for no
##   biological reason. There is one exonic position per window, and dropping
##   those four leaves 20 intronic positions per matrix.
##
##   Excluding short exons instead was tried and rejected. It discards 37% of
##   the exons of interest to fix four cells, and it fixes only two of them: W1
##   and W4 reach into the FLANKING exons, whose lengths that filter never
##   touched. Dropping the four positions fixes all four and keeps every exon.
##
## WHAT IT DOES NOT DO
##   It does not re-scan the genome. The per-position counts are measurements and
##   they are correct; what changed is which positions are tested and therefore
##   the multiple-testing correction, and both are done here. rna_map.R remains
##   the upstream step and is unchanged.
##
## Usage, from the project root:  Rscript scripts_public/07_rna_map/rna_map_intronic.R
## run_all.R runs it after rna_map_families.R.
## Writes: sources/rna_map_rbp.rds
##         splicing/rna_map_out/rna_map_intronic_tests.tsv
## ---------------------------------------------------------------------------

## Shared configuration. Finds the project root and defines every folder.
.config <- c("config.R", "../config.R", "../../config.R", "scripts_public/config.R")
.config <- .config[file.exists(.config)][1]
if (is.na(.config)) stop("config.R not found. Run from the project root or from scripts_public/.")
source(.config)

source(file.path(BASE_DIR, "scripts_public", "07_rna_map", "rna_map_common.R"))

cfg <- list(
  ## Which window puts its exonic arm first. For those the exonic position is
  ## the negative one; for the others it is +26. Must match EXON_FIRST in
  ## rna_map.R, and is checked against the data below.
  exon_first = c(W1 = TRUE, W2 = FALSE, W3 = TRUE, W4 = FALSE),

  ## A test needs this many events carrying the motif before it is corrected.
  ## rna_map.R already marks those rows `sparse`; this is only for the report.
  min_events = 10,

  fdr_report = 0.05,

  main_script = RNA_MAP_MAIN_SCRIPT,
  fam_dir     = RNA_MAP_OUT_DIR,
  dest_rds    = RNA_MAP_BUNDLE,
  dest_tsv    = file.path(RNA_MAP_OUT_DIR, "rna_map_intronic_tests.tsv"),

  ## The four comparisons. comparison and subdir must match the configs under
  ## configs/, and the labels here are the ones the panels and Table S10 carry.
  runs = data.frame(
    key        = c("4yo", "8yo", "tg_aging", "wt_aging"),
    comparison = c("wt4yo_vs_tg4yo", "wt8yo_vs_tg8yo",
                   "tg4yo_vs_tg8yo", "wt4yo_vs_wt8yo"),
    label      = c("TgHD vs WT, 4 years", "TgHD vs WT, 8 years",
                   "TgHD, 4 vs 8 years",  "WT, 4 vs 8 years"),
    subdir     = c("rna_map_out_4yo", "rna_map_out",
                   "rna_map_out_tg_aging", "rna_map_out_wt_aging"),
    ## contrast "up" is IncLevel1 - IncLevel2 > 0, so the exons that LOSE
    ## inclusion in the second-named group. Spelled out per run so no sentence
    ## has to reconstruct it.
    lose_lab   = c("exons losing inclusion in TgHD",
                   "exons losing inclusion in TgHD",
                   "exons losing inclusion at 8 years",
                   "exons losing inclusion at 8 years"),
    gain_lab   = c("exons gaining inclusion in TgHD",
                   "exons gaining inclusion in TgHD",
                   "exons gaining inclusion at 8 years",
                   "exons gaining inclusion at 8 years")
  ),
  dbs = c(ATtRACT = "", CisBP = "_cisbp")
)

msg("rna_map_intronic.R")
msg("  project root : %s", BASE_DIR)

## ------------------------------------------------------- the count tables ---
## Every file must be newer than rna_map.R. An older file was written by an
## earlier version of it and its numbers are not the current ones.
MAIN <- cfg$main_script
stopifnot_msg(file.exists(MAIN), paste0("missing ", MAIN))

## fdr_all_positions is the 24-position correction rna_map.R writes as a
## diagnostic. Requiring it here refuses tables from before the column was
## named that way.
NEED <- c("rbp", "matrix_id", "window", "region", "contrast", "pos_bp",
          "p", "sparse", "pct_sig", "pct_bg",
          "n_sig_with", "n_sig_total", "n_bg_with", "n_bg_total",
          "fdr_all_positions")

load_one <- function(subdir, comparison, db_tag) {
  f <- file.path(SPLICING_DIR, subdir,
                 sprintf("rna_map_summary_%s_SE%s.tsv", comparison, db_tag))
  if (!file.exists(f)) return(structure(list(), missing = f))
  stopifnot_msg(file.mtime(f) > file.mtime(MAIN), sprintf(
    "%s is older than rna_map.R.\n  Re-run scripts_public/07_rna_map/run_all.R first; it skips whatever is current.",
    basename(f)))
  d <- utils::read.delim(f)
  miss <- base::setdiff(NEED, names(d))
  stopifnot_msg(length(miss) == 0, sprintf(
    "%s is missing %s. It was written by an older version of rna_map.R and must be re-run.",
    basename(f), paste(miss, collapse = ", ")))
  d$rbp       <- trimws(d$rbp)
  d$matrix_id <- as.character(d$matrix_id)
  d$file      <- basename(f)
  d
}

tests <- list(); absent <- character()
for (i in seq_len(nrow(cfg$runs))) for (k in names(cfg$dbs)) {
  d <- load_one(cfg$runs$subdir[i], cfg$runs$comparison[i], cfg$dbs[[k]])
  if (!length(d)) { absent <- c(absent, attr(d, "missing")); next }
  d$run        <- cfg$runs$key[i]
  d$run_label  <- cfg$runs$label[i]
  d$db         <- k
  d$exon_group <- ifelse(d$contrast == "up", cfg$runs$lose_lab[i],
                                             cfg$runs$gain_lab[i])
  tests[[length(tests) + 1L]] <- d
}
## Missing input is reported, never skipped quietly.
stopifnot_msg(length(absent) == 0, paste0(
  "these count tables are missing, so the analysis would be incomplete:\n  ",
  paste(absent, collapse = "\n  "),
  "\n  Run scripts_public/07_rna_map/run_all.R."))
tests <- do.call(rbind, tests)
msg("  read         : %d rows from %d files", nrow(tests),
    length(unique(tests$file)))

## ------------------------------------------------- which positions are in ---
## One exonic position per window: the arm that sits inside an exon. Derived
## from cfg$exon_first and then checked against the grid actually present, so a
## change to the window layout upstream cannot slip through.
grid <- unique(tests[, c("window", "pos_bp")])
grid <- grid[order(grid$window, grid$pos_bp), ]
stopifnot_msg(setequal(unique(grid$window), names(cfg$exon_first)),
  "the windows in the count tables are not W1 to W4. Update cfg$exon_first.")
tests$exonic <- ifelse(cfg$exon_first[tests$window],
                       tests$pos_bp == -24, tests$pos_bp == 26)
per_window <- tapply(tests$exonic, tests$window, function(x) length(unique(x)))
stopifnot_msg(all(per_window == 2L),
  "a window has no exonic position or nothing but exonic positions. Check the grid.")
n_ex  <- nrow(unique(tests[tests$exonic,  c("window", "pos_bp")]))
n_in  <- nrow(unique(tests[!tests$exonic, c("window", "pos_bp")]))
stopifnot_msg(n_ex == 4L, sprintf("expected 4 exonic positions, found %d", n_ex))
msg("  testing      : intronic positions only, %d of %d per matrix", n_in, n_in + n_ex)
msg("  dropped      : %d exonic positions (%s)", n_ex,
    paste(sprintf("%s %+d", unique(tests$window[tests$exonic]),
                  unique(tests$pos_bp[tests$exonic])), collapse = ", "))
msg("  kept         : %d intronic positions", n_in)

exonic_rows <- sum(tests$exonic)
tests <- tests[!tests$exonic, ]
tests$exonic <- NULL
msg("  removed      : %d rows, %d remain", exonic_rows, nrow(tests))

## ------------------------------------------------------------- correction ---
## BH within each comparison and database, over the non-sparse tests only,
## exactly as rna_map.R did, but over the reduced set. The fdr_all_positions
## column that came out of rna_map.R was corrected over 24 positions and is not
## the reported FDR, so it is dropped rather than kept beside the new one.
tests$fdr_all_positions <- NULL
tests$fdr <- NA_real_
key <- paste(tests$run, tests$db)
for (k in unique(key)) {
  i <- which(key == k & !tests$sparse)
  tests$fdr[i] <- stats::p.adjust(tests$p[i], "BH")
}
## Enrichment ratio from the raw counts, not from the pct columns, which
## rna_map.R rounds to two decimals. The Tests sheet of Table S10 carries this
## value, so it has to be the one a reader gets from the counts beside it.
.frac_sig <- tests$n_sig_with / tests$n_sig_total
.frac_bg  <- tests$n_bg_with  / tests$n_bg_total
tests$ratio <- ifelse(tests$n_bg_with > 0, round(.frac_sig / .frac_bg, 3), NA_real_)
tests$enriched <- !is.na(tests$ratio) & tests$ratio > 1

msg("  corrected    : %d tests, %d dropped as sparse (fewer than %d events carry the motif)",
    sum(!tests$sparse), sum(tests$sparse), cfg$min_events)

## ------------------------------------------------------------- the motifs ---
fam_file <- c(ATtRACT = "rna_map_families_attract.tsv",
              CisBP   = "rna_map_families_cisbp.tsv")
fam <- list()
for (k in names(fam_file)) {
  f <- file.path(cfg$fam_dir, fam_file[[k]])
  stopifnot_msg(file.exists(f), paste0(
    "missing ", fam_file[[k]], ".\n  Run scripts_public/07_rna_map/rna_map_families.R; ",
    "run_all.R does it after the scans."))
  d <- utils::read.delim(f); d$db <- k
  d$matrix_id <- as.character(d$matrix_id)
  fam[[k]] <- d
}
fam <- do.call(rbind, fam)

j <- match(paste(tests$matrix_id, tests$db), paste(fam$matrix_id, fam$db))
unmatched <- unique(tests$matrix_id[is.na(j)])
stopifnot_msg(length(unmatched) == 0, sprintf(
  "%d matrices in the count tables have no family row, e.g. %s.\n  Re-run rna_map_families.R.",
  length(unmatched), paste(utils::head(unmatched, 5), collapse = ", ")))
for (v in c("consensus", "motif", "low_complexity", "family", "family_size"))
  tests[[v]] <- fam[[v]][j]

## --------------------------------------------------------------- the report -
tests <- tests[order(tests$p), ]
rownames(tests) <- NULL

hit <- tests[!tests$sparse & !is.na(tests$fdr) & tests$fdr < cfg$fdr_report, ]
msg("\n== tests reaching FDR < %.2f ==", cfg$fdr_report)
if (!nrow(hit)) msg("  none") else {
  show <- hit[order(hit$run, hit$fdr),
              c("run", "db", "rbp", "motif", "window", "pos_bp", "exon_group",
                "pct_sig", "pct_bg", "ratio", "n_sig_with", "n_sig_total",
                "n_bg_with", "n_bg_total", "p", "fdr")]
  print(show, row.names = FALSE, digits = 3)
}

msg("\n== per comparison ==")
per <- do.call(rbind, lapply(split(seq_len(nrow(tests)),
  paste(tests$run, tests$db)), function(i) {
    x <- tests[i, ]
    data.frame(run = x$run[1], run_label = x$run_label[1], db = x$db[1],
      n_matrix = length(unique(x$matrix_id)),
      n_rbp    = length(unique(unlist(strsplit(x$rbp, "/", fixed = TRUE)))),
      n_test   = nrow(x),
      n_sparse = sum(x$sparse),
      n_corrected = sum(!x$sparse),
      n_hit    = sum(!x$sparse & !is.na(x$fdr) & x$fdr < cfg$fdr_report),
      ## events tested at a position, after the per-window de-duplication that
      ## rna_map.R does, so smaller than the number of rMATS events in a group
      lose_min = min(x$n_sig_total[x$contrast == "up"]),
      lose_max = max(x$n_sig_total[x$contrast == "up"]),
      gain_min = min(x$n_sig_total[x$contrast == "dn"]),
      gain_max = max(x$n_sig_total[x$contrast == "dn"]),
      bg_min   = min(x$n_bg_total), bg_max = max(x$n_bg_total))
  }))
per <- per[order(per$run, per$db), ]
rownames(per) <- NULL
print(per, row.names = FALSE)

## ------------------------------------------------------------------ write ---
rna_map <- list(
  tests      = tests,
  summary    = per,
  families   = fam,
  runs       = cfg$runs,
  positions  = list(tested = "intronic only",
                    n_intronic = n_in, n_exonic_dropped = n_ex,
                    exon_first = cfg$exon_first),
  thresholds = list(fdr_report = cfg$fdr_report, min_events = cfg$min_events),
  built_on   = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  built_by   = "scripts_public/07_rna_map/rna_map_intronic.R",
  note = paste(
    "Positional RBP motif analysis, intronic positions only. The exonic arm of",
    "each window is a fixed 50 nt and runs past a shorter exon into the",
    "flanking intron, unevenly between the groups, so the four exonic positions",
    "are not tested. FDR is BH within each comparison and database over the",
    "non-sparse intronic tests. Contrast 'up' is the set of exons that LOSE",
    "inclusion in the second-named group; exon_group spells this out per row.",
    "The n_sig_total and n_bg_total counts are events tested at a position,",
    "after per-window de-duplication, and are smaller than the rMATS group",
    "sizes. ratio is (n_sig_with / n_sig_total) / (n_bg_with / n_bg_total)."))

dir.create(dirname(cfg$dest_rds), showWarnings = FALSE, recursive = TRUE)
saveRDS(rna_map, cfg$dest_rds)
utils::write.table(tests, cfg$dest_tsv, sep = "\t",
                   row.names = FALSE, quote = FALSE)
msg("\n== written ==")
msg("  %s  (%.1f MB)", cfg$dest_rds, file.size(cfg$dest_rds) / 1024^2)
msg("  %s", cfg$dest_tsv)
msg("  $tests %d rows, $summary %d rows, $families %d rows",
    nrow(tests), nrow(per), nrow(fam))
