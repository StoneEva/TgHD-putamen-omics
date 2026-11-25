# gsea_dot_heatmap_utils.R
# create_gsea_dot_heatmap(), the one builder for every GSEA dot heatmap in
# figures 2 to 5 and the supplement (directly, and through
# pr_dot_heatmap_clustered() in pathway_redundancy_utils.R).
#
# Input is a long table with one row per pathway and comparison, columns
# Pathway_Name, Pathway_ID, Database, Plot_Column (RNA_4yo, Prot_4yo, RNA_8yo,
# Prot_8yo), NES, p.adjust and Significant. The builder ranks the pathways,
# cleans and wraps their names, completes the 4-column grid and draws grey
# non-significant dots, NES-coloured FDR-sized significant dots, a database
# colour strip and the 4y / 8y headers. The headers are specific to this
# dataset (two ages, RNA and proteome).
#
# Sourced after _common_theme.R (TEXT_PT, TITLE_PT) and
# dot_heatmap_aesthetics.R (the dothm_* scales, geometry and acronyms).
#
# Packages. ggplot2, dplyr, stringr, tidyr and scales are attached by the
# figure scripts. ggplot2 and dplyr functions are used unqualified here.

if (!exists("BASE_DIR")) stop("Source config.R before this helper.")
if (!exists("TEXT_PT")) stop("Source _common_theme.R before gsea_dot_heatmap_utils.R.")
if (!exists("dothm_nes_scale")) stop("Source dot_heatmap_aesthetics.R before gsea_dot_heatmap_utils.R.")
if (!all(c("package:ggplot2", "package:dplyr") %in% search())) {
  stop("library(ggplot2) and library(dplyr) before sourcing gsea_dot_heatmap_utils.R.")
}

create_gsea_dot_heatmap <- function(
    plot_data,
    title        = "GSEA Pathways",
    subtitle     = NULL,
    max_pathways = 40,
    show_db_strip   = TRUE,
    show_db_legend  = FALSE,   # show a legend for the database colour strip
    # show_nominal is accepted so that existing calls parse. The nominal layer
    # it switched on is gone, the FDR size scale censored it to nothing.
    show_nominal    = FALSE,
    clean_prefix    = NULL,
    size_range      = c(0.6, 3.6),
    wrap_width      = 40,
    # Colour is the only figure-specific aesthetic.
    # color_var:   which column drives dot colour (default NES).
    # color_scale: a ggplot scale object to use for colour. NULL = the shared
    #              muted diverging scale from dot_heatmap_aesthetics.R.
    color_var       = "NES",
    color_scale     = NULL,
    sort_descending = FALSE,
    nonsig_color    = "grey80",
    nonsig_size     = 0.8,
    strip_tile_width = 0.14,
    # Typography. Row labels, legend title and legend text at TEXT_PT (11 pt),
    # titles at TITLE_PT (12 pt). The headers inside the panel ("4y", "RNA") are
    # geom text in mm, they are not axis labels.
    #   ytext_*      : the pathway-name column on the left
    #   header_size  : the "4y" / "8y/7-8y" line
    #   collabel_size: the "RNA" / "Prot" line under it
    ytext_size       = TEXT_PT,
    ytext_lineheight = 0.85,
    ytext_margin_r   = 1,
    header_size      = 3.0,
    collabel_size    = 2.9,
    title_size       = TITLE_PT,
    subtitle_size    = TEXT_PT,
    legend_text_size = TEXT_PT,
    db_color_map    = NULL,
    database_order  = NULL,
    # Biological selection filters.
    # selection_filters: character vector, any of c("protein_sig", "direction_flip", "concordance")
    #   When provided, only pathways passing at least one filter are eligible.
    #   "protein_sig"    = FDR < 0.05 in Prot_4yo or Prot_8yo
    #   "direction_flip" = NES sign changes between 4yo and 8yo
    #   "concordance"    = RNA + Protein both significant with same NES sign at same timepoint
    selection_filters = NULL,
    # protein_boost: numeric added to n_sig for protein-significant pathways (soft ranking boost)
    protein_boost = 0,
    # force_include: character vector of exact Pathway_Name values that must
    # appear in the panel whatever the selection_filters and the top-N cut
    # decide. Use it when the Results text names a pathway by hand, so the
    # figure cannot silently stop showing something the prose cites. A forced
    # pathway still needs at least one row in plot_data; one that is absent is
    # reported, not invented.
    force_include = NULL,
    # legend_position: "right" (default) or "none".
    # db_legend_all: TRUE, or a character vector of database names, to list
    #   those databases in the Database legend whether or not the panel shows
    #   them. For a legend that serves several panels.
    legend_position = "right",
    db_legend_all   = FALSE,
    # title_position: "panel" (default, title centred over the dot columns, the
    #   manuscript look) or "plot" (centred over the whole image, label column
    #   included).
    title_position  = "panel"
) {

  # --- Input validation ---
  if (is.null(plot_data) || nrow(plot_data) == 0) {
    stop("create_gsea_dot_heatmap(): no data for '", title, "'")
  }

  # Remove NA pathway names
  plot_data <- plot_data %>%
    dplyr::filter(!is.na(Pathway_Name), Pathway_Name != "")

  # =========================================================================
  # Top pathway selection (with optional biological filters + protein boost)
  # =========================================================================

  # --- Compute per-pathway summary across all 4 columns ---
  pathway_summary <- plot_data %>%
    dplyr::group_by(Pathway_Name, Database) %>%
    dplyr::summarise(
      n_sig    = sum(Significant, na.rm = TRUE),
      mean_sig = mean(dplyr::if_else(Significant,
                                      -log10(p.adjust + 1e-10), NA_real_),
                      na.rm = TRUE),
      .groups  = "drop"
    )

  # --- Compute biological flags per pathway (needed for filters + boost) ---
  pathway_flags <- plot_data %>%
    dplyr::group_by(Pathway_Name) %>%
    dplyr::summarise(
      # Protein significance: FDR < 0.05 in any protein column
      prot_sig = any(
        Significant & Plot_Column %in% c("Prot_4yo", "Prot_8yo"),
        na.rm = TRUE
      ),
      # Direction flip: mean NES sign differs between 4yo and 8yo
      mean_NES_4yo = mean(
        NES[Plot_Column %in% c("RNA_4yo", "Prot_4yo")], na.rm = TRUE
      ),
      mean_NES_8yo = mean(
        NES[Plot_Column %in% c("RNA_8yo", "Prot_8yo")], na.rm = TRUE
      ),
      # Multi-omics concordance: at some timepoint, both RNA and Prot are
      # significant AND have the same NES sign
      conc_4yo = (
        any(Significant & Plot_Column == "RNA_4yo", na.rm = TRUE) &
        any(Significant & Plot_Column == "Prot_4yo", na.rm = TRUE) &
        (sign(mean(NES[Plot_Column == "RNA_4yo"], na.rm = TRUE)) ==
         sign(mean(NES[Plot_Column == "Prot_4yo"], na.rm = TRUE)))
      ),
      conc_8yo = (
        any(Significant & Plot_Column == "RNA_8yo", na.rm = TRUE) &
        any(Significant & Plot_Column == "Prot_8yo", na.rm = TRUE) &
        (sign(mean(NES[Plot_Column == "RNA_8yo"], na.rm = TRUE)) ==
         sign(mean(NES[Plot_Column == "Prot_8yo"], na.rm = TRUE)))
      ),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      direction_flip = !is.na(mean_NES_4yo) & !is.na(mean_NES_8yo) &
                        sign(mean_NES_4yo) != sign(mean_NES_8yo) &
                        mean_NES_4yo != 0 & mean_NES_8yo != 0,
      concordance    = conc_4yo | conc_8yo
    )

  # Join flags into summary
  pathway_summary <- pathway_summary %>%
    dplyr::left_join(
      pathway_flags %>% dplyr::select(Pathway_Name, prot_sig, direction_flip, concordance),
      by = "Pathway_Name"
    )

  # Snapshot before any filtering, so force_include can reach a pathway that the
  # selection filters or the top-N cut would otherwise remove.
  pathway_summary_all <- pathway_summary
  n_candidates <- nrow(pathway_summary)
  log_parts <- character(0)

  # --- Apply biological filters (OR logic: pass ANY selected filter) ---
  if (!is.null(selection_filters) && length(selection_filters) > 0) {
    pathway_summary <- pathway_summary %>%
      dplyr::mutate(
        passes_filter = FALSE
      )
    if ("protein_sig" %in% selection_filters) {
      pathway_summary$passes_filter <- pathway_summary$passes_filter | pathway_summary$prot_sig
    }
    if ("direction_flip" %in% selection_filters) {
      pathway_summary$passes_filter <- pathway_summary$passes_filter | pathway_summary$direction_flip
    }
    if ("concordance" %in% selection_filters) {
      pathway_summary$passes_filter <- pathway_summary$passes_filter | pathway_summary$concordance
    }

    n_before <- nrow(pathway_summary)
    pathway_summary <- pathway_summary %>% dplyr::filter(passes_filter)
    log_parts <- c(log_parts, sprintf("filters %s kept %d of %d",
                                      paste(selection_filters, collapse = "|"),
                                      nrow(pathway_summary), n_before))
  }

  # --- Apply protein boost to ranking ---
  if (protein_boost > 0) {
    pathway_summary <- pathway_summary %>%
      dplyr::mutate(
        n_sig_boosted = dplyr::if_else(prot_sig, n_sig + protein_boost, as.double(n_sig))
      )
  } else {
    pathway_summary <- pathway_summary %>%
      dplyr::mutate(n_sig_boosted = as.double(n_sig))
  }

  # --- Select top pathways: must have at least 1 significant column ---
  top_pathways <- pathway_summary %>%
    dplyr::filter(n_sig >= 1) %>%
    dplyr::arrange(dplyr::desc(n_sig_boosted), dplyr::desc(mean_sig)) %>%
    dplyr::slice_head(n = max_pathways)

  # --- force_include: put back anything the text names by hand ---------------
  if (!is.null(force_include) && length(force_include) > 0) {
    present <- base::intersect(force_include, unique(plot_data$Pathway_Name))
    missing <- base::setdiff(force_include, present)
    if (length(missing) > 0) {
      warning("force_include: not present in this data, so not drawn: ",
              paste(missing, collapse = ", "))
    }
    already <- base::intersect(present, top_pathways$Pathway_Name)
    to_add  <- base::setdiff(present, already)
    if (length(to_add) > 0) {
      forced <- pathway_summary_all %>%
        dplyr::filter(Pathway_Name %in% to_add)
      top_pathways <- dplyr::bind_rows(top_pathways, forced)
    }
    log_parts <- c(log_parts, sprintf("forced in %d (%d already selected)%s",
                                      length(to_add), length(already),
                                      if (length(to_add) > 0)
                                        paste0(": ", paste(to_add, collapse = " | ")) else ""))
  }

  if (nrow(top_pathways) == 0) {
    stop("create_gsea_dot_heatmap(): no significant pathways for '", title, "'")
  }

  # Report filter flags for selected pathways
  if (!is.null(selection_filters) || protein_boost > 0) {
    log_parts <- c(log_parts, sprintf("prot_sig %d, flip %d, concordance %d",
                                      sum(top_pathways$prot_sig, na.rm = TRUE),
                                      sum(top_pathways$direction_flip, na.rm = TRUE),
                                      sum(top_pathways$concordance, na.rm = TRUE)))
  }

  plot_data <- plot_data %>%
    dplyr::filter(Pathway_Name %in% top_pathways$Pathway_Name)

  # --- Pathway name cleaning ---
  plot_data <- plot_data %>%
    dplyr::mutate(Pathway_Name_Clean = Pathway_Name)

  # Apply custom prefix cleaning if provided (e.g., "^MITOCARTA_" for MitoCarta)
  if (!is.null(clean_prefix)) {
    plot_data <- plot_data %>%
      dplyr::mutate(
        Pathway_Name_Clean = Pathway_Name_Clean %>%
          stringr::str_remove(clean_prefix) %>%
          stringr::str_remove("^HALLMARK_") %>%
          stringr::str_remove("^WP_") %>%
          stringr::str_replace_all("_>_", " > ") %>%
          stringr::str_replace_all("_", " ") %>%
          stringr::str_to_sentence()
      )
  } else {
    plot_data <- plot_data %>%
      dplyr::mutate(
        Pathway_Name_Clean = Pathway_Name_Clean %>%
          stringr::str_remove("^Homo sapiens:\\s*") %>%
          stringr::str_remove("^HALLMARK_") %>%
          stringr::str_remove("^WP_") %>%
          stringr::str_replace_all("_", " ") %>%
          stringr::str_to_sentence()
      )
  }

  # str_to_sentence() lowercases acronyms (Dna repair, Nadh, Atp, Mhc class ii).
  # Put the agreed spellings back.
  plot_data <- plot_data %>%
    dplyr::mutate(Pathway_Name_Clean = dothm_fix_acronyms(Pathway_Name_Clean))

  # Apply str_wrap after cleaning
  plot_data <- plot_data %>%
    dplyr::mutate(Pathway_Name_Clean = stringr::str_wrap(Pathway_Name_Clean, width = wrap_width))

  # --- Database suffix for duplicate pathway names ---
  # Run whenever >1 database is present, regardless of show_db_strip: two pathways
  # that clean to the same name (e.g. a Reactome and a GO term) must be made unique
  # or the row factor below errors with "factor level is duplicated".
  if (length(unique(plot_data$Database)) > 1) {
    dup_names <- plot_data %>%
      dplyr::distinct(Pathway_Name_Clean, Database) %>%
      dplyr::group_by(Pathway_Name_Clean) %>%
      dplyr::filter(dplyr::n() > 1) %>%
      dplyr::pull(Pathway_Name_Clean) %>%
      unique()

    if (length(dup_names) > 0) {
      plot_data <- plot_data %>%
        dplyr::mutate(
          # The two-letter tag only keeps duplicated names apart. The colour
          # strip beside each row already names the database, and the captions
          # decode the letters in one sentence.
          DB_short = dplyr::case_when(
            Database == "KEGG"         ~ "KE",
            Database == "GO_BP"        ~ "BP",
            Database == "GO_CC"        ~ "CC",
            Database == "Reactome"     ~ "Re",
            Database == "Hallmark"     ~ "Ha",
            Database == "WikiPathways" ~ "Wi",
            Database == "MitoCarta"    ~ "Mi",
            TRUE ~ substr(Database, 1, 2)
          ),
          Pathway_Name_Clean = ifelse(
            Pathway_Name_Clean %in% dup_names,
            paste0(Pathway_Name_Clean, " [", DB_short, "]"),
            Pathway_Name_Clean
          )
        )
    }
  }

  # --- Pathway ordering: by database, then by 8yo NES ---
  if (is.null(database_order)) {
    database_order <- c("KEGG", "GO_BP", "GO_CC", "Reactome", "Hallmark", "WikiPathways", "MitoCarta")
  }

  pathway_order <- plot_data %>%
    dplyr::distinct(Pathway_Name_Clean, Database) %>%
    dplyr::mutate(Database = factor(Database, levels = database_order)) %>%
    dplyr::arrange(Database)

  pathway_nes_8yo <- plot_data %>%
    dplyr::filter(Plot_Column == "RNA_8yo") %>%
    dplyr::group_by(Pathway_Name_Clean) %>%
    dplyr::summarise(NES_8yo = mean(NES, na.rm = TRUE), .groups = "drop")

  if (sort_descending) {
    pathway_order <- pathway_order %>%
      dplyr::left_join(pathway_nes_8yo, by = "Pathway_Name_Clean") %>%
      dplyr::arrange(Database, dplyr::desc(NES_8yo)) %>%
      dplyr::mutate(Plot_Order = dplyr::row_number())
  } else {
    pathway_order <- pathway_order %>%
      dplyr::left_join(pathway_nes_8yo, by = "Pathway_Name_Clean") %>%
      dplyr::arrange(Database, NES_8yo) %>%
      dplyr::mutate(Plot_Order = dplyr::row_number())
  }

  # --- Ensure all 4 columns present for every pathway (tidyr::complete) ---
  all_columns  <- c("RNA_4yo", "Prot_4yo", "RNA_8yo", "Prot_8yo")
  all_pathways <- unique(pathway_order$Pathway_Name_Clean)

  plot_data <- plot_data %>%
    tidyr::complete(
      Pathway_Name_Clean = all_pathways,
      Plot_Column = factor(all_columns, levels = all_columns),
      fill = list(NES = NA, p.adjust = 1, Significant = FALSE)
    )

  plot_data <- plot_data %>%
    dplyr::mutate(
      Pathway_Name_Clean = factor(Pathway_Name_Clean,
                                   levels = rev(pathway_order$Pathway_Name_Clean)),
      Plot_Column = factor(Plot_Column, levels = all_columns)
    )

  n_pathways <- length(unique(plot_data$Pathway_Name_Clean))
  message(sprintf("%s: %d pathways in, %d drawn%s", title, n_candidates, n_pathways,
                  if (length(log_parts)) paste0(", ", paste(log_parts, collapse = ", ")) else ""))

  # --- Calculate size: sqrt(-log10(FDR)) ---
  # The shared transform caps at the biological ceiling 1e-6, so size_val stays
  # within dothm_size_scale()'s limits and no significant dot is censored.
  plot_data <- plot_data %>%
    dplyr::mutate(size_val = dothm_sqrt_size(p.adjust))

  # Legend and margin geometry from dot_heatmap_aesthetics.R
  .geom <- DOTHM_GEOM

  # --- Database colors ---
  if (is.null(db_color_map)) {
    db_color_map <- c(
      "KEGG"         = "#E69F00",
      "GO_BP"        = "#56B4E9",
      "GO_CC"        = "#0072B2",
      "Reactome"     = "#009E73",
      "Hallmark"     = "#CC79A7",
      "WikiPathways" = "#D55E00",
      "MitoCarta"    = "#999999"
    )
  }

  # =========================================================================
  # Build the plot
  # =========================================================================

  p <- ggplot(plot_data, aes(x = Plot_Column, y = Pathway_Name_Clean))

  # Horizontal grid lines
  grid_data <- data.frame(
    Pathway_Name_Clean = factor(pathway_order$Pathway_Name_Clean,
                                 levels = rev(pathway_order$Pathway_Name_Clean))
  )
  p <- p + geom_segment(
    data = grid_data,
    aes(x = 0.6, xend = 4.4, y = Pathway_Name_Clean, yend = Pathway_Name_Clean),
    color = "grey85", linewidth = 0.15, inherit.aes = FALSE
  )

  # Layer 1: Non-significant dots (small, grey, fixed size)
  nonsig_data <- plot_data %>% dplyr::filter(!Significant | is.na(Significant))
  if (nrow(nonsig_data) > 0) {
    p <- p + geom_point(
      data = nonsig_data,
      color = nonsig_color, size = nonsig_size, shape = 16, na.rm = TRUE
    )
  }

  # Layer 2: FDR-significant dots (colored by NES, sized by -log10(FDR))
  sig_data <- plot_data %>% dplyr::filter(Significant)
  if (nrow(sig_data) > 0) {
    p <- p + geom_point(
      data = sig_data,
      aes(color = .data[[color_var]], size = size_val),
      shape = 16, na.rm = TRUE
    )
  }

  # --- Colour scale (figure-specific; caller can override) ---
  if (!is.null(color_scale)) {
    p <- p + color_scale
  } else {
    p <- p + dothm_nes_scale(muted = TRUE, barheight = .geom$nes_barheight)
  }

  # --- Size scale (shared, fixed across all figures) ---
  p <- p + dothm_size_scale(range = size_range)

  p <- p + scale_x_discrete(expand = expansion(mult = c(0.02, 0.08)), drop = FALSE)
  p <- p + scale_y_discrete(expand = expansion(mult = c(0.01, 0.02)), drop = FALSE)

  # --- Vertical separator between 4yo and 8yo ---
  p <- p + geom_vline(xintercept = 2.5, linetype = "dashed", color = "grey60", linewidth = 0.5)

  # --- Column headers ---
  # header_y1 (4y / 8y) sits higher, opening a gap above the RNA/Prot row.
  # header_y2 (RNA / Prot) is enlarged and lifted off the top data row.
  header_y1 <- n_pathways + 1.55
  header_y2 <- n_pathways + 0.70

  p <- p +
    annotate("text", x = 1.5, y = header_y1, label = "4y",      size = header_size, fontface = "bold") +
    annotate("text", x = 3.5, y = header_y1, label = "8y/7-8y", size = header_size, fontface = "bold") +
    annotate("text", x = 1,   y = header_y2, label = "RNA",     size = collabel_size) +
    annotate("text", x = 2,   y = header_y2, label = "Prot",    size = collabel_size) +
    annotate("text", x = 3,   y = header_y2, label = "RNA",     size = collabel_size) +
    annotate("text", x = 4,   y = header_y2, label = "Prot",    size = collabel_size)

  # --- Database color strip on right (renders even with a single database) ---
  # show_db_legend only has an effect when show_db_strip is TRUE, the legend
  # belongs to the strip's fill scale.
  if (show_db_strip) {
    strip_data <- pathway_order %>%
      dplyr::mutate(
        Pathway_Name_Clean = factor(Pathway_Name_Clean,
                                     levels = rev(pathway_order$Pathway_Name_Clean))
      )

    # Strip sits in the gap between the grid end (x = 4.4) and the frame (x = 4.7)
    p <- p + geom_tile(
      data = strip_data,
      aes(x = 4.52, y = Pathway_Name_Clean, fill = Database),
      width = strip_tile_width, height = 1.0, inherit.aes = FALSE
    ) +
      scale_fill_manual(
        values = db_color_map, name = "Database",
        # db_legend_all lists databases the panel does not show
        limits = if (isTRUE(db_legend_all)) names(db_color_map)
                 else if (is.character(db_legend_all)) db_legend_all
                 else NULL,
        drop = !(isTRUE(db_legend_all) || is.character(db_legend_all)),
        # print GO:BP / GO:CC in the legend, not the GO_BP / GO_CC keys
        labels = DOTHM_DB_LABELS,
        guide = if (show_db_legend) guide_legend(order = 3, override.aes = list(size = 3))
                else "none")
  }

  # --- Theme ---
  # This block restates dothm_theme() from dot_heatmap_aesthetics.R and differs
  # from it by 1 pt in three margins (plot margin, legend margin, row-label
  # margin). Both are kept as they are so that no figure moves.
  p <- p +
    # a subtitle longer than the panel is wrapped, not cut off
    labs(title = title,
         subtitle = if (is.null(subtitle)) NULL else stringr::str_wrap(subtitle, width = 48),
         x = NULL, y = NULL) +
    theme_minimal(base_size = 8) +
    theme(
      plot.title    = element_text(face = "bold", size = title_size, hjust = 0.5,
                                   margin = margin(b = 2)),
      plot.subtitle = element_text(size = subtitle_size, hjust = 0.5, color = "grey40",
                                    margin = margin(b = 4)),
      axis.text.x   = element_blank(),
      axis.text.y   = element_text(size = ytext_size, lineheight = ytext_lineheight,
                                   color = "black",
                                   margin = margin(r = ytext_margin_r)),
      axis.ticks     = element_blank(),
      panel.grid     = element_blank(),
      panel.border   = element_rect(color = "grey60", fill = NA, linewidth = 0.4),
      legend.position  = legend_position,
      plot.title.position = title_position,
      legend.box       = "vertical",
      legend.title     = element_text(size = legend_text_size),
      legend.text      = element_text(size = legend_text_size),
      legend.key.size  = unit(.geom$legend_key_cm, "cm"),
      legend.margin    = margin(l = 2),
      plot.margin      = margin(t = .geom$plot_margin[1], r = .geom$plot_margin[2],
                                b = .geom$plot_margin[3], l = .geom$plot_margin[4])
    ) +
    # Tighter top (less gap above the 4y/8y headers) and bottom (less gap below
    # the last grid row) while keeping the headers inside the frame.
    coord_cartesian(clip = "off",
                    xlim = c(0.5, 4.7),
                    ylim = c(0.4, n_pathways + 1.85))

  return(p)
}
