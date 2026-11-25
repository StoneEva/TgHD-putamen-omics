## ---------------------------------------------------------------------------
## rna_map_figures.R
##
## Two figures from sources/rna_map_rbp.rds, the single intronic-position
## analysis. Run rna_map_intronic.R first (run_all.R does, in order).
##
##   A  the RNA map for one motif, four windows side by side, three groups of
##      exons, at 1 nt resolution. This is the figure the result actually lives
##      in, because the result is a positional decay and not a single number.
##      Drawn for RBFOX2 (the main-text panel, fig7_rna_map_rbfox1_rbfox2_8yo),
##      SF1 and QKI (supplementary).
##   B  an overview grid of every protein reaching FDR < 0.05 in a comparison,
##      plus the other members of any motif family that did (supplementary,
##      fig7_rna_map_grid_8yo).
##
## The shaded band on A marks where a 50 nt scan window still contains exonic
## sequence. Those positions are drawn, because the curve is continuous and
## cutting it would hide that the peak sits beside them, but they are not
## tested and carry no marker.
##
## Usage, from the project root:  Rscript scripts_public/07_rna_map/rna_map_figures.R
## Writes PDF, PNG and a _cells.csv per panel into manuscript_figures/
## fig5_splicing_DNArepair/ and mirrors the main panel into
## final_figures/figures_main_v1/, where the compile scripts read it.
## ---------------------------------------------------------------------------

## Shared configuration. Finds the project root and defines every folder.
.config <- c("config.R", "../config.R", "../../config.R", "scripts_public/config.R")
.config <- .config[file.exists(.config)][1]
if (is.na(.config)) stop("config.R not found. Run from the project root or from scripts_public/.")
source(.config)

suppressPackageStartupMessages({
  library(ggplot2); library(scales)
})
## House colours (COL_UP, COL_DOWN) and theme_manuscript_compact() come from
## the shared theme, sourced unconditionally so the panels look the same
## whatever else the session has loaded.
source(file.path(BASE_DIR, "scripts_public", "08_figures", "helpers", "_common_theme.R"))
source(file.path(BASE_DIR, "scripts_public", "07_rna_map", "rna_map_common.R"))

## ------------------------------------------------------------- settings -----
RNA_MAP_FIG <- list(
  ## Panel A is drawn for these, one file each. The first is the main figure.
  ## Named by motif, not by the protein the selection rule picked: the entry
  ## here only says which matrix to draw; the title and the file name come
  ## from every protein carrying that motif (see motif_bearers).
  map_proteins = c("RBFOX2", "SF1", "QKI"),
  map_run      = "8yo",
  map_db       = "ATtRACT",

  ## Panel B
  grid_run     = "8yo",
  fdr_rows     = 0.05,   # a family reaching this puts its members on the panel
  fdr_show     = 0.20,   # ... down to this
  fdr_mid      = 0.10,   # middle marker size

  ## geometry, must match rna_map.R
  exon_len   = 50,
  intron_len = 250,
  scan_win   = 50,
  exon_first = c(W1 = TRUE, W2 = FALSE, W3 = TRUE, W4 = FALSE),
  win_label  = c(W1 = "upstream exon 5'SS", W2 = "target exon 3'SS",
                 W3 = "target exon 5'SS",   W4 = "downstream exon 3'SS"),
  win_short  = c(W1 = "upstream 5'SS", W2 = "target 3'SS",
                 W3 = "target 5'SS",   W4 = "downstream 3'SS"),

  out_dir = file.path(FIG_DIR, "fig5_splicing_DNArepair"),

  ## Which panel is a MAIN-text figure, and where compile_manuscript_figures.py
  ## reads its panels from. The RBFOX2 map is the main RNA-map panel, so it has
  ## to reach figures_main_v1 or the compiler uses a stale copy. The grid is a
  ## supplementary figure and the supplementary compiler reads out_dir
  ## directly, so it is deliberately NOT mirrored.
  main_protein = "RBFOX2",
  mirror_dir   = FIG_MANU_MAIN
)

## gain = red and lose = blue, matching the other splicing panels; do not swap
## them here without swapping them there.
COL_BG <- "grey45"

## Write the PDF and the PNG from one place, closing any device left open in
## between. On Windows a device still holding an open page makes the png device
## write a second file with a "-1" suffix. Closing first prevents it, and any
## stray that does appear is removed.
## A failed write must STOP, not warn. A PNG locked by an open viewer makes
## ggsave raise only "agg could not write to the given file", and a stale file
## then survives beside fresh ones. A stale figure that looks current is the
## worst outcome this script has, so every write is checked against the clock
## and a miss is an error.
save_fig <- function(p, dir, stem, width, height) {
  shut <- function() while (!is.null(grDevices::dev.list())) grDevices::dev.off()
  t0 <- Sys.time()
  wrote <- function(f) {
    if (!file.exists(f)) return(FALSE)
    ## one second of slack, because some filesystems round mtime down
    file.mtime(f) >= t0 - 1
  }
  for (spec in list(list(ext = ".pdf", dev = cairo_pdf, dpi = NULL),
                    list(ext = ".png", dev = "png",     dpi = 400))) {
    f <- file.path(dir, paste0(stem, spec$ext))
    shut()
    ok <- tryCatch({
      if (is.null(spec$dpi))
        ggsave(f, p, width = width, height = height, device = spec$dev)
      else
        ggsave(f, p, width = width, height = height, dpi = spec$dpi, device = spec$dev)
      TRUE
    }, error = function(e) { msg("  ! %s", conditionMessage(e)); FALSE },
       warning = function(w) { msg("  ! %s", conditionMessage(w)); FALSE })
    shut()
    stopifnot_msg(ok && wrote(f), sprintf(
      paste0("could not write %s\n",
             "  The old file is still on disk and is now STALE, so nothing downstream\n",
             "  may use it. The usual cause is the file being open in a viewer or in\n",
             "  the Explorer preview pane. Close it and run this script again."),
      f))
  }
  stray <- file.path(dir, paste0(stem, "-1.png"))
  if (file.exists(stray) && unlink(stray) == 0L)
    msg("  removed stray second page %s", basename(stray))
  invisible(NULL)
}

rna_map_theme <- function(base_size = 9) theme_manuscript_compact(base_size = base_size)

## ---------------------------------------------------------------- paths -----
dir.create(file.path(RNA_MAP_FIG$out_dir, "data"), showWarnings = FALSE,
           recursive = TRUE)
dir.create(RNA_MAP_FIG$mirror_dir, showWarnings = FALSE, recursive = TRUE)

X <- read_required(RNA_MAP_BUNDLE, producer = "scripts_public/07_rna_map/rna_map_intronic.R")
stopifnot_msg(identical(X$positions$tested, "intronic only"),
  "this bundle is not the intronic-position analysis. Re-run rna_map_intronic.R.")
msg("rna_map_figures.R")
msg("  bundle built %s by %s", X$built_on, X$built_by)

## ================================================================= PANEL A ===
## The 1 nt profile lives in the positions files that rna_map.R wrote. They are
## large, so only the rows for the motif being drawn are read.
pos_file <- function(run, db) {
  r <- X$runs[X$runs$key == run, ]
  stopifnot_msg(nrow(r) > 0, paste0("unknown run: ", run))
  tag <- if (identical(db, "CisBP")) "_cisbp" else ""
  file.path(SPLICING_DIR, r$subdir,
            sprintf("rna_map_positions_%s_SE%s.tsv", r$comparison, tag))
}

## `label` is the rbp label as rna_map.R wrote it, which is the protein name,
## or "A/B" when identical matrices were collapsed. Both files are required.
read_profile <- function(run, db, label) {
  f <- pos_file(run, db)
  stopifnot_msg(file.exists(f), paste0(
    "positions file not found: ", f,
    "\n  It is written by rna_map.R. Run scripts_public/07_rna_map/run_all.R."))
  ## Read in chunks and keep only this label, so a 45 MB file never lands in
  ## memory whole.
  con <- file(f, "r"); on.exit(close(con))
  hdr <- strsplit(readLines(con, n = 1L), "\t")[[1]]
  keep <- list(); repeat {
    ln <- readLines(con, n = 200000L)
    if (!length(ln)) break
    hit <- grep(paste0("\t", label, "\t"), ln, fixed = TRUE)
    if (length(hit)) keep[[length(keep) + 1L]] <- ln[hit]
  }
  stopifnot_msg(length(keep) > 0, sprintf(
    "no rows labelled %s in %s. The positions file and the bundle disagree; re-run run_all.R.",
    label, basename(f)))
  d <- utils::read.delim(text = c(paste(hdr, collapse = "\t"),
                                  unlist(keep, use.names = FALSE)))
  d <- d[d$rbp == label, ]
  stopifnot_msg(nrow(d) > 0, sprintf("no rows for %s in %s after parsing", label, basename(f)))
  d
}

## Where does a scan window centred at dist still touch the exon?
## A window centred at d covers d-25 to d+24 in splice-site coordinates, where
## the exon is the negative side for an exon-first window. It is clear of the
## exon once d - 25 > 0, so from d = 26. Mirrored for intron-first windows.
exon_edge <- function(window) {
  half <- RNA_MAP_FIG$scan_win %/% 2
  if (RNA_MAP_FIG$exon_first[[window]]) half + 1 else -(half + 1)
}

## Every protein whose selected matrix carries this motif in this database.
## A title naming one protein implies the result belongs to that protein, and
## it does not: ATtRACT gives RBFOX1 and RBFOX2 the same six nucleotides, so a
## panel headed "RBFOX2" would silently credit one paralogue for a result both
## entries produce. The title and the file name carry all of them.
motif_bearers <- function(motif, run, db) {
  d <- X$tests[X$tests$run == run & X$tests$db == db & X$tests$motif == motif, ]
  p <- unlist(strsplit(unique(d$rbp), "/", fixed = TRUE))
  paste(sort(unique(trimws(p))), collapse = "/")
}

## The rows of the bundle whose rbp label names this protein, either alone or
## as one member of a collapsed "A/B" label, so the lookup survives rna_map.R
## merging two identical matrices under one label.
tests_for_protein <- function(protein, run, db) {
  t <- X$tests[X$tests$run == run & X$tests$db == db, ]
  has <- vapply(strsplit(t$rbp, "/", fixed = TRUE),
                function(v) protein %in% trimws(v), TRUE)
  t[has, ]
}

draw_map <- function(protein, run, db) {
  r_lab <- X$runs[X$runs$key == run, ]
  stopifnot_msg(nrow(r_lab) > 0, paste0("unknown run: ", run))

  ## the tested offsets, with significance
  t <- tests_for_protein(protein, run, db)
  stopifnot_msg(nrow(t) > 0, sprintf(
    "%s has no tests in run %s / %s. The panel cannot be drawn; check the bundle.",
    protein, run, db))
  label <- unique(t$rbp)
  stopifnot_msg(length(label) == 1L, sprintf(
    "%s appears under %d different rbp labels in run %s / %s (%s)",
    protein, length(label), run, db, paste(label, collapse = ", ")))

  prof <- read_profile(run, db, label)
  prof$grp <- ifelse(prof$contrast == "up", r_lab$lose_lab, r_lab$gain_lab)

  ## one row per position per group, plus the shared background as its own group
  a <- data.frame(window = prof$window, dist = prof$dist,
                  grp = prof$grp, pct = prof$pct_sig)
  bg <- unique(prof[, c("window", "dist", "pct_bg")])
  b <- data.frame(window = bg$window, dist = bg$dist,
                  grp = "all other tested exons", pct = bg$pct_bg)
  d <- rbind(a, b)
  lv <- c(r_lab$lose_lab, r_lab$gain_lab, "all other tested exons")
  d$grp <- factor(d$grp, levels = lv)
  d$window <- factor(d$window, levels = names(RNA_MAP_FIG$win_label),
                     labels = sprintf("%s\n%s", names(RNA_MAP_FIG$win_label),
                                      RNA_MAP_FIG$win_label))

  t$grp <- ifelse(t$contrast == "up", r_lab$lose_lab, r_lab$gain_lab)
  t$grp <- factor(t$grp, levels = lv)
  t$window <- factor(t$window, levels = names(RNA_MAP_FIG$win_label),
                     labels = levels(d$window))
  t$sig <- !t$sparse & !is.na(t$fdr) & t$fdr < 0.05
  pts <- data.frame(window = t$window, dist = t$pos_bp, grp = t$grp,
                    pct = t$pct_sig, sig = t$sig, fdr = t$fdr)

  ## the shaded band, per facet
  band <- do.call(rbind, lapply(names(RNA_MAP_FIG$win_label), function(w) {
    e <- exon_edge(w); rng <- range(d$dist[as.integer(d$window) == match(w, names(RNA_MAP_FIG$win_label))])
    data.frame(window = levels(d$window)[match(w, names(RNA_MAP_FIG$win_label))],
               xmin = if (e > 0) rng[1] else e,
               xmax = if (e > 0) e      else rng[2])
  }))
  band$window <- factor(band$window, levels = levels(d$window))

  motif <- t$motif[1]
  ## the title and the file name name every protein carrying this motif,
  ## not the one the selection rule happened to pick (see motif_bearers)
  bearers <- motif_bearers(motif, run, db)
  cols <- setNames(c(COL_DOWN, COL_UP, COL_BG), lv)

  p <- ggplot(d, aes(dist, pct, colour = grp)) +
    geom_rect(data = band, inherit.aes = FALSE,
              aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
              fill = "grey92", colour = NA) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey30") +
    geom_line(linewidth = 0.55) +
    geom_point(data = pts[pts$sig, ], aes(fill = grp), shape = 21L,
               size = 2.1, stroke = 0.4, colour = "grey15", show.legend = FALSE) +
    facet_wrap(~ window, nrow = 1L, scales = "free_x") +
    scale_colour_manual(values = cols, name = NULL) +
    scale_fill_manual(values = cols, guide = "none") +
    scale_x_continuous(breaks = pretty_breaks(4)) +
    scale_y_continuous(labels = function(x) paste0(x, "%"),
                       expand = expansion(mult = c(0.02, 0.10))) +
    ## The explanation of the band and the percentage is in the figure legend,
    ## not a subtitle. Type sizes are set explicitly: axis text, strip text and
    ## legend 11 pt, title 12 pt.
    labs(
      title = sprintf("%s (%s), %s", bearers, motif, r_lab$label),
      x = "position relative to the splice site (nt)",
      y = "exons with a match") +
    rna_map_theme(9) +
    theme(legend.position = "bottom",
          panel.spacing.x = unit(0.5, "lines"),
          plot.title   = element_text(size = 12, face = "bold", hjust = 0),
          axis.text    = element_text(size = 11, colour = "black"),
          axis.title   = element_text(size = 11),
          strip.text   = element_text(size = 11),
          legend.text  = element_text(size = 11),
          legend.title = element_text(size = 11))

  list(plot = p, cells = pts, profile = d, bearers = bearers)
}

msg("\n== panel A, the RNA map ==")
map_out <- list()
for (g in RNA_MAP_FIG$map_proteins) {
  r <- draw_map(g, RNA_MAP_FIG$map_run, RNA_MAP_FIG$map_db)
  map_out[[g]] <- r
  ## the file name carries every protein on the title, so a stale figure cannot
  ## be mistaken for the current one after a motif selection changes
  stem <- sprintf("fig7_rna_map_%s_%s",
                  tolower(gsub("/", "_", r$bearers, fixed = TRUE)),
                  RNA_MAP_FIG$map_run)
  save_fig(r$plot, RNA_MAP_FIG$out_dir, stem, width = 11, height = 3.6)
  if (identical(g, RNA_MAP_FIG$main_protein)) {
    save_fig(r$plot, RNA_MAP_FIG$mirror_dir, stem, width = 11, height = 3.6)
    msg("  mirrored %s into figures_main_v1", stem)
  }
  utils::write.csv(r$cells, file.path(RNA_MAP_FIG$out_dir, "data",
                                      paste0(stem, "_cells.csv")), row.names = FALSE)
  msg("  %s: %d tested offsets, %d significant", r$bearers, nrow(r$cells), sum(r$cells$sig))
}

## ---------------------------------------------------------------------------
## PANEL B: the overview grid
##
## Rows are motifs, named after the protein the database annotates them to.
## Rows that hold the same motif sit in one shaded block, because two proteins
## carrying near-identical matrices are one observation and not two.
##
## Every tested position is drawn, so a reader can see that a row was tested
## across the whole window and not only where it produced a marker. Marker size
## is the FDR tier; a flat grey dot means tested and above the display cutoff.
##
## The exonic column of each window is drawn in the cartoon along the top but
## carries no cells, because it is not tested (see rna_map_intronic.R).
## ---------------------------------------------------------------------------

msg("\n== panel B, the overview grid ==")

split_rbp <- function(d) {
  p <- strsplit(d$rbp, "/", fixed = TRUE)
  o <- d[rep(seq_len(nrow(d)), lengths(p)), , drop = FALSE]
  o$rbp <- trimws(unlist(p, use.names = FALSE)); rownames(o) <- NULL; o
}

RUN    <- RNA_MAP_FIG$grid_run
r_lab  <- X$runs[X$runs$key == RUN, ]
stopifnot_msg(nrow(r_lab) > 0, paste0("unknown run: ", RUN))
## Every width in the grid is derived from base_size, so the gutters grow with
## the text, and fig_width below is sized for 11 pt.
base_size <- 11

g <- split_rbp(X$tests[X$tests$run == RUN, ])
g <- g[!g$sparse & !is.na(g$fdr), ]
g$fam_key <- paste(g$db, g$family)

hit_fam <- unique(g$fam_key[g$fdr < RNA_MAP_FIG$fdr_rows])
direct  <- unique(g$rbp[g$fdr < RNA_MAP_FIG$fdr_rows])
byfam   <- unique(g$rbp[g$fam_key %in% hit_fam & g$fdr < RNA_MAP_FIG$fdr_show])
keep    <- sort(unique(c(direct, byfam)))
stopifnot_msg(length(keep) > 0, paste0("no protein qualifies for the panel in run ", RUN))

## every cell of every kept row, so the grid is a grid
g <- g[g$rbp %in% keep, ]

## ---- proteins whose rows are numerically identical -------------------------
## A row must name every protein that produces it, not only the one whose name
## sorts first. RBFOX1 and RBFOX2 read the same six nucleotides and return the
## same counts in every tested cell, so two rows imply two observations and
## credit one paralogue over the other.
##
## The test is the DATA, not the matrix. Two proteins merge only when every
## tested cell carries identical counts in both groups and in both databases.
## Two matrices that merely look alike stay apart, and the merge is LOGGED, so
## a pair that starts or stops matching is visible in the run output.
.row_key <- function(r) {
  x <- g[g$rbp == r, ]
  x <- x[order(x$db, x$window, x$pos_bp, x$contrast), ]
  paste(x$db, x$window, x$pos_bp, x$contrast,
        x$n_sig_with, x$n_bg_with, collapse = "|")
}
.k <- vapply(sort(unique(g$rbp)), .row_key, "")
.dupe <- split(names(.k), .k)
.dupe <- .dupe[lengths(.dupe) > 1L]
if (length(.dupe)) {
  for (.m in .dupe) {
    .lab <- paste(sort(.m), collapse = "/")
    g$rbp[g$rbp %in% .m] <- .lab
    msg("  one row for %s: identical counts in every tested cell", .lab)
  }
  g <- g[!duplicated(g[, c("rbp", "db", "window", "pos_bp", "contrast")]), ]
} else msg("  no two proteins give identical counts in every tested cell")
## direct was counted before the merge, so it has to be recounted from the
## merged names or the row-count message reports more rows than are drawn
direct <- unique(g$rbp[g$fdr < RNA_MAP_FIG$fdr_rows])

## ---- which rows carry the same motif --------------------------------------
## Union-find over proteins joined through a shared motif family. Two proteins
## in one family are one observation. Families are clustered within a database,
## so the same motif can still appear as two groups when no protein bridges the
## two collections; the caption says so.
gq <- g[g$fdr < RNA_MAP_FIG$fdr_show, ]
pr <- unique(gq$rbp)
pp <- stats::setNames(seq_along(pr), pr)
.find <- function(i) { while (pp[[i]] != i) i <- pp[[i]]; i }
for (f in unique(gq$fam_key)) {
  m <- unique(gq$rbp[gq$fam_key == f])
  if (length(m) > 1L) for (k in m[-1]) {
    a <- .find(pp[[m[1]]]); b <- .find(pp[[k]]); pp[[b]] <- a
  }
}
grp_of <- vapply(pr, function(p) pr[.find(pp[[p]])], "")

## ---- row order: best family first, best row inside it ----------------------
best_row <- tapply(gq$fdr, gq$rbp, min)
best_grp <- tapply(best_row[pr], grp_of[pr], min)
ord <- order(best_grp[grp_of[pr]], best_row[pr], pr)
gene_order <- pr[ord]

ri <- gq[order(gq$fdr), ]
ri <- ri[!duplicated(ri$rbp), ]
rows <- data.frame(
  rbp   = gene_order,
  y     = -seq_along(gene_order),
  group = unname(grp_of[gene_order]),
  db    = ri$db[match(gene_order, ri$rbp)],
  motif = ri$motif[match(gene_order, ri$rbp)],
  low_complexity = ri$low_complexity[match(gene_order, ri$rbp)],
  family_size    = ri$family_size[match(gene_order, ri$rbp)],
  stringsAsFactors = FALSE)
## the low-complexity marker is a dagger, as the figure legend says; written
## as an escape so the glyph does not depend on the locale the file is read in
LC <- "\u2020"
rows$side <- sprintf("%s  %s%s", rows$db, rows$motif,
                     ifelse(rows$low_complexity, paste0(" ", LC), ""))
msg("  %d rows in %d motif families, %d rows reach FDR < %.2f themselves",
    nrow(rows), length(unique(rows$group)), length(direct), RNA_MAP_FIG$fdr_rows)

## ---- the column layout -----------------------------------------------------
## All 24 positions, including the four exonic ones, so the cartoon is right.
## The exonic columns carry no cells.
WIN   <- RNA_MAP_FIG$win_label
EF    <- RNA_MAP_FIG$exon_first
lay <- unique(X$tests[, c("window", "pos_bp")])
ex   <- do.call(rbind, lapply(names(EF), function(w)
  data.frame(window = w, pos_bp = if (EF[[w]]) -24L else 26L)))
lay  <- unique(rbind(lay, ex))
lay$exonic <- ifelse(EF[lay$window], lay$pos_bp == -24L, lay$pos_bp == 26L)
lay  <- lay[order(match(lay$window, names(WIN)), lay$pos_bp), ]
gap  <- 1.0
lay$x <- NA_real_; xx <- 0
for (w in names(WIN)) {
  i <- which(lay$window == w)
  lay$x[i] <- xx + seq_along(i); xx <- max(lay$x[i]) + gap
}

g$x <- lay$x[match(paste(g$window, g$pos_bp), paste(lay$window, lay$pos_bp))]
g$y <- rows$y[match(g$rbp, rows$rbp)]
g   <- g[!is.na(g$x) & !is.na(g$y), ]

## ---- a row draws its OWN matrix, and nothing else --------------------------
## A protein that qualifies in both collections would otherwise have all of its
## cells mapped onto one y, so a row labelled "ATtRACT UACUAAC" could carry
## tested-but-not-significant dots computed from the CisBP SF1 matrix, which is
## a different and far commoner 6-mer. The grey dots would make a motif look
## tested at positions where it was too rare to test at all: SF1 is testable
## at 5 of its 40 ATtRACT cells. Restricting to the labelled database leaves a
## GAP at those positions, which is the honest rendering.
.rdb <- rows$db[match(g$rbp, rows$rbp)]
.drop <- sum(g$db != .rdb)
g <- g[g$db == .rdb, ]
if (.drop) msg("  dropped %d cells belonging to the other database; each row now draws only the matrix it names", .drop)

## ---- how each cell is drawn ------------------------------------------------
## `enriched` comes from the bundle (ratio > 1, rna_map_intronic.R)
g$grp      <- ifelse(g$contrast == "up", "lose", "gain")
g$key <- ifelse(g$fdr >= RNA_MAP_FIG$fdr_show, "ns",
         paste0(g$grp, ifelse(g$enriched, "", "_dep")))
g$tier <- ifelse(g$fdr < RNA_MAP_FIG$fdr_rows, "strong",
          ifelse(g$fdr < RNA_MAP_FIG$fdr_mid,  "mid",
          ifelse(g$fdr < RNA_MAP_FIG$fdr_show, "shown", "flat")))
## one marker per cell: the more significant of the two contrasts
g <- g[order(g$fdr), ]
g <- g[!duplicated(paste(g$rbp, g$x)), ]

KEY_LV  <- c("gain", "lose", "gain_dep", "lose_dep", "ns")
KEY_SHP <- c(gain = 24L, lose = 25L, gain_dep = 24L, lose_dep = 25L, ns = 21L)
KEY_COL <- c(gain = COL_UP, lose = COL_DOWN, gain_dep = COL_UP,
             lose_dep = COL_DOWN, ns = "grey70")
KEY_FIL <- c(gain = COL_UP, lose = COL_DOWN, gain_dep = NA, lose_dep = NA,
             ns = "grey70")
g$key  <- factor(g$key,  levels = KEY_LV)
g$tier <- factor(g$tier, levels = c("strong", "mid", "shown", "flat"))

## ---- geometry of the panel -------------------------------------------------
n_row <- nrow(rows)
y_bot <- -n_row - 0.5; y_top <- -0.5
x_lo  <- min(lay$x) - 0.5; x_hi <- max(lay$x) + 0.5
## x tick labels: the non-exonic window centres, every other one labelled
## (1st, 3rd, 5th within a window), see scale_x_continuous() below.
tick <- lay[!lay$exonic, ]
tick$show <- (ave(seq_len(nrow(tick)), tick$window, FUN = seq_along) %% 2) == 1
fig_width <- 16.0
## The legend sits OUTSIDE the panel and takes about 3.8 in at 11 pt ("enriched,
## exons losing inclusion in TgHD" is the widest key). The gutter arithmetic below
## has to work with the panel that is left, or the row labels spill over the axis
## line and the tick labels collide.
legend_in <- 3.8

## a gutter inside the panel for the row labels, sized from the longest string,
## so a label can never fall off the device the way a margin label can.
## The character-width factors are estimates for this sans face and are
## deliberately generous: an estimate that is too small silently overlaps the
## protein name with the motif beside it (bold names are wider than a plain
## estimate assumes), and over-reserving only costs a little white space.
w_name <- max(nchar(rows$rbp))  * 0.80 * (base_size - 0.5) / 72
w_side <- max(nchar(rows$side)) * 0.95 * (base_size - 2.0) / 72
w_in   <- w_name + w_side + 0.55
span   <- x_hi - x_lo
panel_in <- max(fig_width - 0.45 - legend_in, 1)
label_gutter <- w_in * span / max(panel_in - w_in, 0.5)
x_pad <- x_lo - label_gutter
## data units per inch inside the gutter, so the two label columns can be
## placed by measured width instead of by eye. Both are right-aligned: a
## left-aligned name plus a right-aligned side label collide as soon as one
## name is long.
u_per_in <- label_gutter / w_in
x_side   <- x_lo - 0.25
x_name   <- x_side - w_side * u_per_in - 0.45

w_r <- (max(nchar(c("family", format(max(rows$family_size))))) + 1) *
        0.60 * (base_size - 2.5) / 72 + 0.10
right_gutter <- w_r * span / max(panel_in - w_in - w_r, 0.5)
x_rt <- x_hi + right_gutter
x_c2 <- x_hi + right_gutter * 0.45

## ---- the exon and intron cartoon, above the grid ---------------------------
sch <- 0.55
ex_bot <- sch + 0.15; ex_top <- sch + 1.35
in_bot <- sch + 0.45; in_top <- sch + 1.05
lab_y  <- sch + 1.65

win <- do.call(rbind, lapply(names(WIN), function(w) {
  l  <- lay[lay$window == w, ]
  xe <- l$x[l$exonic]
  stopifnot_msg(length(xe) > 0, paste0("window ", w, " has no exonic column"))
  data.frame(window = w, xmin = min(l$x) - 0.5, xmax = max(l$x) + 0.5,
             ex_min = min(xe) - 0.5, ex_max = max(xe) + 0.5,
             site = if (EF[[w]]) max(xe) + 0.5 else min(xe) - 0.5,
             mid = mean(range(l$x)),
             label = sprintf("%s\n%s", w, unname(WIN[w])),
             stringsAsFactors = FALSE)
}))
win$in_min <- ifelse(EF[win$window], win$ex_max, win$xmin)
win$in_max <- ifelse(EF[win$window], win$xmax, win$ex_min)

blocks <- data.frame(xmin = win$xmin,   xmax = win$xmax)
exoncol <- data.frame(xmin = win$ex_min, xmax = win$ex_max)

## alternating shade per motif family, plus a rule at each boundary so the
## grouping survives greyscale print
gseq  <- unique(rows$group)
shade <- do.call(rbind, lapply(gseq[seq_along(gseq) %% 2L == 0L], function(gg) {
  yy <- rows$y[rows$group == gg]
  data.frame(ymin = min(yy) - 0.5, ymax = max(yy) + 0.5)
}))
if (is.null(shade)) shade <- data.frame(ymin = numeric(0), ymax = numeric(0))
seps <- do.call(rbind, lapply(gseq[-length(gseq)], function(gg)
  data.frame(y = min(rows$y[rows$group == gg]) - 0.5)))
if (is.null(seps)) seps <- data.frame(y = numeric(0))

brk <- c("lose", "gain", "lose_dep", "ns")
lbl <- c(paste("enriched,", r_lab$lose_lab),
         paste("enriched,", r_lab$gain_lab),
         "depleted (open marker)",
         sprintf("tested, FDR above %.2f", RNA_MAP_FIG$fdr_show))

pB <- ggplot() +
  geom_rect(data = blocks, aes(xmin = xmin, xmax = xmax,
            ymin = y_bot, ymax = y_top), fill = "grey98", inherit.aes = FALSE) +
  geom_rect(data = exoncol, aes(xmin = xmin, xmax = xmax,
            ymin = y_bot, ymax = y_top), fill = "grey90", inherit.aes = FALSE) +
  geom_rect(data = shade, aes(xmin = x_pad, xmax = x_rt, ymin = ymin, ymax = ymax),
            fill = "black", alpha = 0.04, inherit.aes = FALSE) +
  geom_segment(data = seps, aes(x = x_pad, xend = x_rt, y = y, yend = y),
               colour = "grey80", linewidth = 0.25, inherit.aes = FALSE) +
  geom_segment(data = win, aes(x = site, xend = site, y = y_bot, yend = y_top),
               colour = COL_UP, linewidth = 0.35, alpha = 0.4, inherit.aes = FALSE) +

  ## cartoon
  geom_rect(data = win, aes(xmin = in_min, xmax = in_max, ymin = in_bot, ymax = in_top),
            fill = "grey96", colour = "grey55", linewidth = 0.3, inherit.aes = FALSE) +
  geom_rect(data = win, aes(xmin = ex_min, xmax = ex_max, ymin = ex_bot, ymax = ex_top),
            fill = "grey80", colour = "grey45", linewidth = 0.3, inherit.aes = FALSE) +
  geom_segment(data = win, aes(x = site, xend = site, y = ex_bot - 0.14,
               yend = ex_top + 0.14), colour = COL_UP, linewidth = 0.5,
               inherit.aes = FALSE) +
  geom_text(data = win, aes(x = mid, y = lab_y, label = label), vjust = 0,
            size = (base_size - 1.5) / .pt, fontface = "bold", lineheight = 0.9,
            inherit.aes = FALSE) +

  ## row labels, inside the panel
  geom_text(data = rows, aes(x = x_name, y = y, label = rbp), hjust = 1,
            size = (base_size - 0.5) / .pt, fontface = "bold", inherit.aes = FALSE) +
  geom_text(data = rows, aes(x = x_side, y = y, label = side), hjust = 1,
            size = (base_size - 2.0) / .pt, colour = "grey25", inherit.aes = FALSE) +
  geom_text(data = rows, aes(x = x_c2, y = y, label = family_size), hjust = 0.5,
            size = (base_size - 2.5) / .pt, colour = "grey35", inherit.aes = FALSE) +
  annotate("text", x = x_c2, y = -0.05, label = "family", hjust = 0.5, vjust = 0,
           size = (base_size - 2.5) / .pt, colour = "grey35", fontface = "bold") +

  ## the cells
  geom_point(data = g, aes(x = x, y = y, shape = key, colour = key, fill = key,
             size = tier), stroke = 0.45) +

  scale_shape_manual(values = KEY_SHP, breaks = brk, labels = lbl, name = NULL,
    drop = FALSE, guide = guide_legend(order = 1, ncol = 1,
    override.aes = list(size = 2.2, stroke = 0.5))) +
  ## shape, colour and fill merge into one legend. override.aes is set on the
  ## shape guide only; setting it on all three makes ggplot warn
  ## "Duplicated override.aes is ignored" on every run.
  scale_colour_manual(values = KEY_COL, breaks = brk, labels = lbl, name = NULL,
    drop = FALSE, guide = guide_legend(order = 1, ncol = 1)) +
  scale_fill_manual(values = KEY_FIL, breaks = brk, labels = lbl, name = NULL,
    drop = FALSE, na.value = NA, guide = guide_legend(order = 1, ncol = 1)) +
  scale_size_manual(values = c(strong = 2.6, mid = 1.8, shown = 1.1, flat = 0.55),
    breaks = c("strong", "mid", "shown"),
    labels = c(sprintf("FDR < %.2f", RNA_MAP_FIG$fdr_rows),
               sprintf("FDR %.2f to %.2f", RNA_MAP_FIG$fdr_rows, RNA_MAP_FIG$fdr_mid),
               sprintf("FDR %.2f to %.2f", RNA_MAP_FIG$fdr_mid, RNA_MAP_FIG$fdr_show)),
    name = NULL, drop = FALSE,
    guide = guide_legend(order = 2, ncol = 1,
    override.aes = list(shape = 25L, colour = COL_DOWN, fill = COL_DOWN))) +

  ## five labels per window touch at 8 pt, so every other window centre is
  ## labelled; all ticks stay
  scale_x_continuous(breaks = tick$x,
    labels = ifelse(tick$show, sprintf("%+d", tick$pos_bp), ""),
    limits = c(x_pad, x_rt), expand = c(0, 0)) +
  scale_y_continuous(breaks = rows$y, labels = NULL,
    limits = c(y_bot, lab_y + 0.75), expand = c(0, 0)) +
  ## the explanation of rows, blocks, the family column, the dagger and the
  ## grey columns is in the figure legend, not a caption under the panel
  labs(title = sprintf("Positional motif enrichment, %s", r_lab$label),
       y = NULL,
       x = "Centre of the tested 50 nt window (nt from the splice site)",
       caption = NULL) +
  rna_map_theme(base_size) +
  theme(legend.position = "right", legend.box = "vertical",
        legend.key.height = unit(0.85, "lines"),
        axis.ticks.y = element_blank(),
        axis.text.x  = element_text(size = base_size - 3, colour = "black"),   # 8 pt, five labels per window
        axis.title.x = element_text(size = base_size),
        legend.text  = element_text(size = base_size),
        plot.title   = element_text(size = base_size + 1, face = "bold"),
        panel.grid = element_blank())

stem <- sprintf("fig7_rna_map_grid_%s", RUN)
h <- max(3.0, 0.30 * n_row + 2.4)   # row height for 11 pt names, no caption below
save_fig(pB, RNA_MAP_FIG$out_dir, stem, width = fig_width, height = h)
utils::write.csv(g[, c("rbp", "db", "motif", "low_complexity", "family",
                       "family_size", "window", "pos_bp", "contrast",
                       "exon_group", "ratio", "n_sig_with", "n_sig_total",
                       "n_bg_with", "n_bg_total", "p", "fdr", "tier")],
                 file.path(RNA_MAP_FIG$out_dir, "data", paste0(stem, "_cells.csv")),
                 row.names = FALSE)
msg("  %d cells drawn, %d of them at FDR < %.2f",
    nrow(g), sum(g$tier == "strong"), RNA_MAP_FIG$fdr_rows)

msg("\n== written to %s ==", sub(paste0(BASE_DIR, "/"), "", RNA_MAP_FIG$out_dir))
for (f in list.files(RNA_MAP_FIG$out_dir, pattern = "^fig7_rna_map.*\\.(pdf|png)$"))
  msg("  %s", f)
