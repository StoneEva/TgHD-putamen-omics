# dot_heatmap_aesthetics.R
# Shared aesthetics for every GSEA dot heatmap, both the ones drawn by
# create_gsea_dot_heatmap() (gsea_dot_heatmap_utils.R) and the hand-built panels
# (fig1 panel D, fig2 marker GSEA, fig3 OXPHOS complexes, fig5 ORA). Source this
# once, after _common_theme.R and before gsea_dot_heatmap_utils.R, and call the
# helpers so the NES colour scale, the FDR size scale and the theme are identical
# across every figure.
#
#   ... + dothm_nes_scale() + dothm_size_scale() + dothm_theme()
#
# Do not hard-code scale_color_gradient2 or scale_size_continuous inside a figure
# chunk. To restyle every dot heatmap, change the constants here once and re-knit.
#
# Packages. ggplot2 and scales are attached by the figure scripts. Every call in
# this file is namespace-qualified, so it also works when they are not.

if (!exists("BASE_DIR")) stop("Source config.R before this helper.")
if (!exists("TEXT_PT")) stop("Source _common_theme.R before dot_heatmap_aesthetics.R.")

# ---- 1. NES and FDR constants ----
# NES limits are +-2.5, not +-4. Marker and pathway NES rarely exceed about 2.5,
# so +-4 washed strong RNA enrichment out to pale pink. +-2.5 saturates the RNA
# signal while still showing the smaller protein-scale NES (about 1) as a clear
# mid-tone rather than near-white. oob = squish keeps the rare larger value
# pinned to the end colour instead of dropping it.
DOTHM_NES_LIMITS <- c(-2.5, 2.5)
DOTHM_NES_LOW    <- "#2166AC"   # blue  (down)
DOTHM_NES_MID    <- "white"     # 0
DOTHM_NES_HIGH   <- "#B2182B"   # red   (up)

# Muted diverging palette. Same limits as the standard scale so it is
# representative, just softer hues.
DOTHM_NES_LOW_MUTED  <- "#4575B4"
DOTHM_NES_MID_MUTED  <- "#F5F5F5"
DOTHM_NES_HIGH_MUTED <- "#D4786C"

# FDR -> point size. Size encodes sqrt(-log10 FDR).
# Tuned to the biological range. Significant results span FDR 0.05 down to about
# 1e-6, so -log10 FDR is capped at 6 and that band is mapped across the full
# point range. This keeps the common 0.05-to-0.001 dots spread while still
# separating the strong 1e-5 and 1e-6 hits, and only rarer extremes squish to
# the largest dot. A cap of 4 clamped everything below 1e-4 to one size.
DOTHM_FDR_CAP    <- 6
DOTHM_SIZE_RANGE <- c(1.5, 4.8)

# ---- 2. Type size ----
# Row labels, legend title and legend text are 11 pt in every panel, the value
# defined in _common_theme.R.
DOTHM_TEXT_PT <- TEXT_PT

# ---- 3. Canvas geometry ----
# The classic look of every GSEA dot heatmap, what create_gsea_dot_heatmap() and
# dothm_dims() use. The poster helpers add a second, narrower profile to this
# list. Inches unless named otherwise.
DOTHM_GEOMS <- list(
  classic = list(
    line_h = 0.16, row_pad = 0.02, col_w = 0.50, label_w = 2.4, legend_w = 1.6,
    top = 0.9, bottom = 0.25, min_height = 4.0,
    legend_key_cm = 0.45, nes_barheight = 4,
    plot_margin = c(10, 5, 3, 8)
  )
)
DOTHM_GEOM <- DOTHM_GEOMS$classic

# Legend labels for the database colour strip. The data carries GO_BP / GO_CC,
# the figure should print GO:BP / GO:CC.
DOTHM_DB_LABELS <- c("KEGG" = "KEGG", "GO_BP" = "GO:BP", "GO_CC" = "GO:CC",
                     "Reactome" = "Reactome", "Hallmark" = "Hallmark",
                     "WikiPathways" = "WikiPathways", "MitoCarta" = "MitoCarta")

# ---- 4. Acronyms that str_to_sentence() lowercases ----
# Pathway names are run through stringr::str_to_sentence(), which turns DNA
# into Dna, NADH into Nadh and so on. This puts the agreed spellings back.
# Whole words only, case-insensitive, so "Atp" is fixed and "Atp5" is left alone.
DOTHM_ACRONYMS <- c(
  "dna" = "DNA", "rna" = "RNA", "mrna" = "mRNA", "trna" = "tRNA", "rrna" = "rRNA",
  "atp" = "ATP", "adp" = "ADP", "nadh" = "NADH", "nadph" = "NADPH", "tca" = "TCA",
  "gaba" = "GABA", "gaba-ergic" = "GABA-ergic", "gabaergic" = "GABAergic",
  "mhc" = "MHC", "ii" = "II", "tlr" = "TLR", "tlr3" = "TLR3", "tlr4" = "TLR4",
  "nf-kappab" = "NF-kappaB", "myd88" = "MyD88", "trif" = "TRIF", "cd28" = "CD28",
  "gm-csf" = "GM-CSF", "sars-cov-2" = "SARS-CoV-2", "fceri" = "FcERI",
  "fcgr3a" = "FCGR3A", "fcgr" = "FcGR", "gpcrs" = "GPCRs", "p2y" = "P2Y",
  "pdhc" = "PDHC", "oxphos" = "OXPHOS", "ca1" = "CA1", "ca2+" = "Ca2+",
  "mtdna" = "mtDNA", "cgmp" = "cGMP", "camp" = "cAMP", "pkg" = "PKG",
  "mapk" = "MAPK", "jak-stat" = "JAK-STAT", "pi3k-akt" = "PI3K-Akt",
  "nmd" = "NMD", "tnf" = "TNF", "il-6" = "IL-6", "il-17" = "IL-17",
  "wp" = "WP", "atpase" = "ATPase", "atpases" = "ATPases",
  "hdr" = "HDR", "hrr" = "HRR", "ssa" = "SSA")

dothm_fix_acronyms <- function(x, table = DOTHM_ACRONYMS) {
  x <- as.character(x)
  for (k in names(table)) {
    k_esc <- gsub("+", "\\+", gsub(".", "\\.", k, fixed = TRUE), fixed = TRUE)
    pat   <- paste0("(?<![[:alnum:]])", k_esc, "(?![[:alnum:]])")
    x <- gsub(pat, table[[k]], x, ignore.case = TRUE, perl = TRUE)
  }
  x
}

# ---- 5. NES colour scale ----
dothm_nes_scale <- function(limits   = DOTHM_NES_LIMITS,
                            barwidth = 0.6, barheight = 2.5, order = 1,
                            muted = FALSE) {
  low  <- if (muted) DOTHM_NES_LOW_MUTED  else DOTHM_NES_LOW
  mid  <- if (muted) DOTHM_NES_MID_MUTED  else DOTHM_NES_MID
  high <- if (muted) DOTHM_NES_HIGH_MUTED else DOTHM_NES_HIGH
  ggplot2::scale_color_gradient2(
    low = low, mid = mid, high = high,
    midpoint = 0, limits = limits, oob = scales::squish, name = "NES",
    guide = ggplot2::guide_colorbar(order = order,
                                    barwidth = barwidth, barheight = barheight))
}

# ---- 6. FDR size scale ----
# Legend labelled by FDR value (more readable than -log10 numbers). Breaks and
# limits sit on the biological range, so a dot of a given size means the same FDR
# in every figure and the common 0.05-to-0.001 range spreads across the sizes.
dothm_size_scale <- function(range = DOTHM_SIZE_RANGE, order = 2) {
  fdr_breaks <- c(0.05, 0.01, 1e-4, 1e-6)
  ggplot2::scale_size_continuous(
    range  = range,
    limits = c(sqrt(-log10(0.05)), sqrt(-log10(1e-6))),
    breaks = sqrt(-log10(fdr_breaks)),
    labels = c("0.05", "0.01", "1e-4", "1e-6"),
    name   = "FDR",
    guide  = ggplot2::guide_legend(order = order,
                                   override.aes = list(color = "grey50")))
}

# ---- 7. Size transform (for the size_val column) ----
# sqrt(-log10 FDR), capped at DOTHM_FDR_CAP. Same transform everywhere.
dothm_sqrt_size <- function(p_adjust, cap = DOTHM_FDR_CAP) {
  # pmax(., 0) guards against a tiny negative when p.adjust ~ 1 (filled non-sig
  # rows), which otherwise makes sqrt() return NaN and a noisy warning.
  sqrt(pmax(pmin(-log10(p_adjust + 1e-10), cap), 0))
}

# ---- 8. Theme for the hand-built panels ----
# Tight, space-efficient theme. ytext controls the row label size and defaults
# to DOTHM_TEXT_PT (11 pt), the row labels are black. The theme block inside
# create_gsea_dot_heatmap() restates this theme and differs from it by 1 pt in
# three margins (plot margin, legend margin, row-label margin). Both are kept as
# they are so that no figure moves.
dothm_theme <- function(base_size = 9, ytext = DOTHM_TEXT_PT) {
  ggplot2::theme_minimal(base_size = base_size) +
  ggplot2::theme(
    plot.title   = ggplot2::element_text(face = "bold", size = max(base_size, DOTHM_TEXT_PT + 1),
                                         hjust = 0.5, margin = ggplot2::margin(b = 2)),
    axis.text.x  = ggplot2::element_blank(),
    axis.text.y  = ggplot2::element_text(size = ytext, lineheight = 0.85, color = "black",
                                         margin = ggplot2::margin(r = 2)),
    axis.ticks   = ggplot2::element_blank(),
    panel.grid   = ggplot2::element_blank(),
    panel.border = ggplot2::element_rect(color = "grey60", fill = NA, linewidth = 0.4),
    legend.position = "right",
    legend.box      = "vertical",
    legend.title    = ggplot2::element_text(size = DOTHM_TEXT_PT),
    legend.text     = ggplot2::element_text(size = DOTHM_TEXT_PT),
    legend.key.size = ggplot2::unit(0.45, "cm"),
    legend.margin   = ggplot2::margin(l = 1),
    plot.margin     = ggplot2::margin(t = 10, r = 4, b = 2, l = 4))
}

# ---- 9. Label cleaner for the ORA panel ----
# Strips the leading database tag (KEGG, GO:BP, HALLMARK, ...) and wraps long
# names so they stack onto short lines instead of forcing a wide left margin or
# overlapping. Returns a character vector (NA-safe). create_gsea_dot_heatmap()
# has its own cleaner with different rules (prefix strip, sentence case, acronym
# fix, str_wrap), used by the builder panels. The two serve different panels and
# are both kept.
dothm_clean_labels <- function(x, wrap = 30) {
  x <- as.character(x)
  x <- gsub("_", " ", x)
  # The prefix must be followed by a separator or a space. An optional separator
  # let a case-insensitive "GO" eat the start of "Golgi vesicle transport".
  x <- sub(paste0("^(KEGG|REACTOME|Reactome|HALLMARK|Hallmark|WP|WikiPathways|",
                  "MitoCarta|GO:BP|GO:CC|GO:MF|GOBP|GOCC|GOMF|GO)(\\s*[:_-]\\s*|\\s+)"),
           "", x, ignore.case = TRUE)
  x <- trimws(x)
  vapply(x, function(s) {
    if (is.na(s) || s == "") return(s)
    paste(strwrap(s, width = wrap), collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
}

# ---- 10. Canvas geometry: fit the device to the data ----
# Fix the physical size of each cell and let the canvas grow with n_rows and
# n_cols, so dot spacing, row white space and (fixed-point) fonts read the same
# whether a panel has 8 rows or 40. Returns width and height in inches for
# ggsave().
#   d <- dothm_dims(nrow(plot_data_rows), n_columns)
#   ggsave(f, p, width = d$width, height = d$height)
# The defaults are the values of DOTHM_GEOMS$classic. line_h is the per-text-line
# height. At 11 pt a line needs 0.153 in, so 0.16 keeps wrapped labels apart.
# legend_w is 1.6 in so the 11 pt legend ("WikiPathways", the FDR keys) fits
# beside the panel. min_height covers the three stacked legends (NES bar, FDR
# keys, Database keys), which need about 3.6 in at 11 pt. A short panel would
# clip them, so the canvas never goes below min_height and the rows of a short
# panel simply get a little taller.
#
# max_height caps the canvas so panels meant to sit side by side keep the same
# scale. It is opt-in, because capping a 60-row supplementary panel squashes it.
# Use max_height = 8.5 on the main-figure panels.
# `profile` picks the geometry set from DOTHM_GEOMS. A value passed explicitly
# still wins over the profile, so pass one only for a panel that must differ.
# legend_w = 0 for a panel drawn without legends, then min_height = 0 as well.
dothm_dims <- function(n_rows, n_cols, labels = NULL, profile = "classic",
                       line_h = NULL, row_pad = NULL, col_w = NULL,
                       label_w = NULL, legend_w = NULL,
                       top = NULL, bottom = NULL,
                       ytext_size = DOTHM_TEXT_PT,
                       max_height = NULL, min_height = NULL) {
  g <- DOTHM_GEOMS[[match.arg(profile, names(DOTHM_GEOMS))]]
  if (is.null(line_h))     line_h     <- g$line_h
  if (is.null(row_pad))    row_pad    <- g$row_pad
  if (is.null(col_w))      col_w      <- g$col_w
  if (is.null(label_w))    label_w    <- g$label_w
  if (is.null(legend_w))   legend_w   <- g$legend_w
  if (is.null(top))        top        <- g$top
  if (is.null(bottom))     bottom     <- g$bottom
  if (is.null(min_height)) min_height <- g$min_height
  # Row height accommodates the TALLEST (most-wrapped) label, since ggplot spaces
  # rows evenly, so multi-line pathway names never collide with their neighbours.
  max_lines <- if (is.null(labels)) 1L else
    max(1L, vapply(strsplit(as.character(labels), "\n", fixed = TRUE),
                   length, integer(1)))
  row_h <- max_lines * line_h + row_pad
  h <- top + n_rows * row_h + bottom

  # Label column width, derived rather than assumed. ggplot does not honour a
  # flat label_w + columns + legend split. It gives the y-axis text whatever room
  # the longest label needs and hands the data panel the remainder, so whenever
  # the labels were wider than label_w the panel was squeezed and the "4y" /
  # "8y/7-8y" headers and the RNA/Prot sub-labels collided. label_w is therefore
  # a floor and the real requirement is estimated from the widest single line.
  # 0.55 is an average character-width to font-size ratio for a proportional
  # sans face, which is close enough for canvas sizing. hm_save() in
  # heatmap_save_utils.R uses the same estimate for ComplexHeatmap titles.
  lines <- if (is.null(labels)) character(0) else
    unlist(strsplit(as.character(labels), "\n", fixed = TRUE))
  label_need <- if (!length(lines)) 0 else
    max(nchar(lines)) * ytext_size * 0.55 / 72 + 0.15
  label_w_used <- max(label_w, label_need)

  # A height cap can squash rows below what the labels need, which is the other
  # half of the same problem. Warn rather than silently overlap.
  if (!is.null(max_height)) {
    h_capped <- min(h, max_height)
    if (h_capped < h) {
      row_h_capped <- (h_capped - top - bottom) / max(n_rows, 1)
      need <- max_lines * ytext_size * 1.15 / 72
      if (row_h_capped < need) {
        warning(sprintf(paste0("dothm_dims(): max_height %.2f in squeezes %d rows to ",
                               "%.3f in each, but %d-line labels at %.1f pt need about ",
                               "%.3f in. Labels will overlap. Raise max_height, drop it, ",
                               "or wrap the labels less so fewer rows are multi-line."),
                        max_height, n_rows, row_h_capped, max_lines, ytext_size, need))
      }
    }
    h <- h_capped
  }
  h <- max(h, min_height)

  list(
    width   = label_w_used + n_cols * col_w + legend_w,
    height  = h,
    row_h   = row_h,
    label_w = label_w_used
  )
}
