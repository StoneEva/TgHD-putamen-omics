# _common_theme.R
# Shared colours, type sizes and ggplot2 themes for the TgHD manuscript figures.
# Sourced first by every figure script and by the supplementary tables script,
# after config.R. Target journal, Neurobiology of Disease.
#
# Packages. ggplot2 is attached by the figure scripts before this file is
# sourced (theme_classic, element_text, margin and unit are used unqualified).

if (!exists("BASE_DIR")) stop("Source config.R before this helper.")

# ---- 1. Colour palette ----

# Direction colours, used everywhere
COL_UP     <- "#D73027"   # upregulated or positive NES
COL_DOWN   <- "#4575B4"   # downregulated or negative NES
COL_NONSIG <- "grey70"    # non-significant (FDR >= 0.05)

# ---- 2. Type sizes ----
# Axis text and legend text are 11 pt in every panel, titles 12 pt. ggplot theme
# sizes are in points and match Word, so these go straight into element_text().
# Text drawn INSIDE a panel with geom_text() or geom_text_repel() is in mm, so it
# goes through pt_size(). The two label sizes below are the agreed values for
# gene names at points. Grey text is reserved for subtitles, every other label
# is black.
TEXT_PT  <- 11      # axis text, axis titles, legend title and text, strip text
TITLE_PT <- 12      # panel titles
pt_size  <- function(pt) pt / ggplot2::.pt    # pt -> geom_text size (mm)
LABEL_VOLCANO_SIZE <- pt_size(9)   # gene names on volcano plots (S2, S3, Fig 2B)
LABEL_SCATTER_SIZE <- pt_size(7)   # gene names on the validation scatters (S4)

# ComplexHeatmap gene panels. An 11 pt row name needs a cell about 0.39 cm tall,
# so the cell height is a constant instead of a ladder of values per panel.
HM_CELL_H_CM <- 0.42
HM_COL_W_CM  <- 1.00    # at 0.80 the 11 pt "RNA" and "Prot" column labels touch
HM_STAR_PT   <- 8       # significance stars drawn inside the cells

# Sample-level colours (PCA). Neither red/blue (reserved for down/up) nor orange
# (reserved for FDR-filtered genes on the volcanoes). Okabe-Ito green and purple,
# distinguishable under deuteranopia and protanopia.
GENOTYPE_COLORS <- c("WT" = "#009E73", "TgHD" = "#CC79A7")
PCA_POINT_ALPHA <- 0.75

# Volcano colour for nominal p < 0.05 without FDR (proteomics, S3). Pink, so it
# is neither the orange FDR class nor the red up/down class.
COL_VOLC_NOMINAL <- "#C51B7D"

# ---- 3. ggplot2 themes ----

theme_manuscript <- function(base_size = 10, base_family = "sans") {

  theme_classic(base_size = base_size, base_family = base_family) %+replace%
    theme(
      # Text sizes are fixed at TEXT_PT and TITLE_PT. base_size only sets the
      # line and spacing defaults of theme_classic.
      plot.title = element_text(size = TITLE_PT, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = TEXT_PT, hjust = 0.5, color = "grey40"),
      axis.title = element_text(size = TEXT_PT),
      axis.text = element_text(size = TEXT_PT, color = "black"),
      legend.title = element_text(size = TEXT_PT, face = "bold"),
      legend.text = element_text(size = TEXT_PT),
      strip.text = element_text(size = TEXT_PT, face = "bold"),

      # Panel
      panel.border = element_rect(color = "grey60", fill = NA, linewidth = 0.5),
      panel.grid = element_blank(),
      strip.background = element_rect(fill = "grey95", color = "grey60"),

      # Legend
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.position = "right",

      # Margins
      plot.margin = margin(t = 10, r = 10, b = 10, l = 10)
    )
}

# Minimal theme variant (for multi-panel figures)
theme_manuscript_minimal <- function(base_size = 9, base_family = "sans") {
  theme_manuscript(base_size = base_size, base_family = base_family) %+replace%
    theme(
      plot.title = element_text(face = "bold", size = TITLE_PT, hjust = 0.5,
                                margin = margin(b = 6)),
      plot.subtitle = element_text(size = TEXT_PT, hjust = 0.5, color = "grey40",
                                   margin = margin(t = 2, b = 8)),
      plot.margin = margin(t = 5, r = 5, b = 5, l = 5),
      legend.key.size = unit(0.5, "cm")
    )
}

# Compact theme variant (for publication figures with minimal white space).
# It restates the whole body of theme_manuscript() and changes six values
# (border 0.4, margins 4 pt, key size, legend margin and spacing, title
# margins). It is kept as a full definition rather than layered on
# theme_manuscript() so that no panel moves. The same applies to the two
# dot-heatmap themes, dothm_theme() in dot_heatmap_aesthetics.R and the theme
# block inside create_gsea_dot_heatmap(), which differ by 1 pt in three margins
# and are both kept for the same reason.
theme_manuscript_compact <- function(base_size = 9, base_family = "sans") {
  theme_classic(base_size = base_size, base_family = base_family) %+replace%
    theme(
      # Text sizes are fixed at TEXT_PT and TITLE_PT, see above.
      plot.title = element_text(size = TITLE_PT, face = "bold", hjust = 0.5,
                                margin = margin(b = 6)),
      plot.subtitle = element_text(size = TEXT_PT, hjust = 0.5, color = "grey40",
                                   margin = margin(t = 2, b = 8)),
      axis.title = element_text(size = TEXT_PT),
      axis.text = element_text(size = TEXT_PT, color = "black"),
      legend.title = element_text(size = TEXT_PT, face = "bold"),
      legend.text = element_text(size = TEXT_PT),
      legend.key.size = unit(0.45, "cm"),
      strip.text = element_text(size = TEXT_PT, face = "bold"),
      panel.border = element_rect(color = "grey60", fill = NA, linewidth = 0.4),
      panel.grid = element_blank(),
      strip.background = element_rect(fill = "grey95", color = "grey60"),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.margin = margin(0, 0, 0, 0),
      legend.spacing = unit(0.1, "cm"),
      plot.margin = margin(t = 4, r = 4, b = 4, l = 4)
    )
}
