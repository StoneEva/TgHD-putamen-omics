# 00_marker_schema.R
#
# Shared pieces of the literature marker database build (scripts_public/03_markers/).
# Every source script (01 to 13), the merge (90) and the omics step (91) source this
# file after config.R. It holds the 44-column table schema, the folders under
# markers_sources/data/, the save helper every source script calls, and the
# specificity-tier helper the supplement imports call.
#
# Gene symbols are matched across species by upper-cased symbol only. Mouse-only
# symbols (H2-D1, H2-K1, SERPINA3N, CHI3L3, SIGLECH and the like) never match a pig
# symbol. That is expected and is noted in the notes column of the affected rows.

if (!exists("BASE_DIR")) stop("Source config.R before this helper.")

# ---- Folders under markers_sources/data/ ----
MARKERS_RAW_DIR       <- file.path(MARKERS_DIR, "data", "raw")
INDIVIDUAL_TABLES_DIR <- file.path(MARKERS_DIR, "data", "individual_tables")
MARKERS_MERGED_DIR    <- file.path(MARKERS_DIR, "data", "merged")

# Producer text for read_required() on a literature supplement or database export.
RAW_INPUT_NOTE <- "no script (a literature supplement or database export, listed in 03_markers/README_markers.md)"

# ---- Table schema ----
# One row per gene per source. The merge binds these tables by column name, so every
# source script fills all 44 columns, with NA where a source gives no value.
# Define empty structure
create_empty_marker_table <- function() {
  tibble(
    gene_symbol = character(),
    gene_id_mouse = character(),
    gene_name = character(),
    gene_function = character(),
    molecular_function_GO = character(),
    description = character(),
    brain_region = character(),
    brain_subregion = character(),
    striatal_compartment = character(),
    cell_ontology_id = character(),
    cell_class = character(),
    cell_type = character(),
    cell_subtype = character(),
    cell_sub_subtype = character(),
    neurotransmitter = character(),
    pathway = character(),
    projection_type = character(),
    database_source = character(),
    source_type = character(),
    source_detail = character(),
    article_source = character(),
    PMID = character(),
    methodology = character(),
    n_sources = integer(),
    source_organism = character(),
    marker_confidence = character(),
    marker_specificity = character(),
    abundance_metric = character(),
    abundance_value = numeric(),
    abundance_context = character(),
    pig_ortholog = character(),
    pig_gene_id = character(),
    ortholog_confidence = character(),
    detected_in_pig_rnaseq = logical(),
    pig_baseMean = numeric(),
    pig_tpm = numeric(),
    notes = character(),
    citation_text = character(),
    date_added = character(),
    date_modified = character(),
    curator = character(),
    is_merged = logical(),
    merge_conflicts = character(),
    original_row_ids = character(),
    source_table_id = character()
  )
}

# ---- Save one source table ----
# Every source script writes its table once, as RDS and CSV with the same stem, into
# data/individual_tables/. 90_merge_marker_tables.R reads the CSVs, so the CSV is the
# load-bearing copy. write.csv() with row.names = FALSE is the writer the database was
# built with and is kept so the files stay comparable.
save_marker_table <- function(df, stem) {
  dir.create(INDIVIDUAL_TABLES_DIR, recursive = TRUE, showWarnings = FALSE)
  saveRDS(df, file.path(INDIVIDUAL_TABLES_DIR, paste0(stem, ".rds")))
  write.csv(df, file.path(INDIVIDUAL_TABLES_DIR, paste0(stem, ".csv")), row.names = FALSE)
  message(stem, ": ", nrow(df), " rows, ", length(unique(df$gene_symbol)),
          " genes -> data/individual_tables/", stem, ".csv")
  invisible(df)
}

# ---- Specificity tier from a within-group rank ----
# rank_specificity(c(1, 7, 30)) gives "Top5", "Top20", "Enriched" with the defaults.
# cuts are the inclusive upper bounds of the named tiers in increasing order, and rest
# labels every rank above the last cut. Gokce S2 uses rest = "Top50" (every row is a
# top-50 marker), the Malaiya imports use cuts Top5, Top10, Top50.
rank_specificity <- function(rank, cuts = c(Top5 = 5, Top20 = 20), rest = "Enriched") {
  stopifnot(is.numeric(rank), !anyNA(rank), !is.unsorted(cuts, strictly = TRUE))
  c(names(cuts), rest)[findInterval(rank, c(-Inf, cuts), left.open = TRUE)]
}
