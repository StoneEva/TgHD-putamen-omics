# rebuild_extended_gsea_master_v21.R
#
# Builds the flat extended-GSEA table the figure scripts, the pathway metadata and the
# supplementary tables read, from the nested object gsea_extended.Rmd writes. Reads
# EXTENDED_GSEA_NESTED_BUILD and writes EXTENDED_GSEA_FLAT_BUILD (both in
# saved_objects/, config.R). The pipeline reads the shipped copies of the manuscript
# run (EXTENDED_GSEA_NESTED and EXTENDED_GSEA_FLAT in scripts_public/data/gsea_extended/),
# which this script never touches.
#
# The nested object is keyed by database (hallmark, mitocarta, wikipathways) and then
# by dataset id (RNA_4yo, Prot_normall_old, Prot_agenorm_8yo, ...), each leaf a
# gseaResult. The flat table has the 13 legacy columns, in this order.
#   Database, Omics, Normalization, Comparison, Dataset, ID, Description,
#   NES, pvalue, p.adjust, setSize, enrichmentScore, leading_edge
# Database is Hallmark, MitoCarta or WikiPathways. Omics is RNA or Prot. Normalization
# is NA for RNA rows, agenorm or normall for proteomics rows. Comparison is the part of
# the dataset id after the prefix (4yo, 8yo, old, wt_aging, tg_progression). Dataset is
# the dataset id itself. The proteomics 7 to 8 year contrast is called "old" here while
# the RNA side says "8yo", that is the historical vocabulary the figure scripts expect.
#
# Run from the project root or from scripts_public/:
#   Rscript scripts_public/04_gsea/rebuild_extended_gsea_master_v21.R [output.rds]
# Without an argument it writes EXTENDED_GSEA_FLAT_BUILD. Compare two flat tables with
# 04_gsea/compare_extended_flat.R.
#
# Identity with the manuscript's flat table is verified. The file the figures were made
# from was reshaped from an annotated master written by a script that is not public.
# This script derives the same 13 columns from the nested gseaResult objects, and run
# on the manuscript's nested object it reproduces the manuscript's flat table with no
# difference (compare_extended_flat.R, 2026-11-24).

## Shared configuration. Finds the project root and defines every folder.
.config <- c("config.R", "../config.R", "../../config.R", "scripts_public/config.R")
.config <- .config[file.exists(.config)][1]
if (is.na(.config)) stop("config.R not found. Run from the project root or from scripts_public/.")
source(.config)

suppressPackageStartupMessages(library(dplyr))

args <- commandArgs(trailingOnly = TRUE)
OUT  <- if (length(args) >= 1) args[1] else EXTENDED_GSEA_FLAT_BUILD

EXTENDED_DBS <- c(hallmark = "Hallmark", mitocarta = "MitoCarta", wikipathways = "WikiPathways")
LEGACY_COLS  <- c("Database", "Omics", "Normalization", "Comparison", "Dataset", "ID", "Description",
                  "NES", "pvalue", "p.adjust", "setSize", "enrichmentScore", "leading_edge")
RESULT_COLS  <- c("ID", "Description", "NES", "pvalue", "p.adjust", "setSize", "enrichmentScore", "leading_edge")

# ---- 1. Read the nested object ----
nested <- read_required(EXTENDED_GSEA_NESTED_BUILD, producer = "04_gsea/gsea_extended.Rmd")

if (!base::setequal(names(nested), names(EXTENDED_DBS))) {
  stop("Expected the databases ", paste(names(EXTENDED_DBS), collapse = ", "),
       " in the nested object but found ", paste(names(nested), collapse = ", "),
       ". Downstream MitoCarta and Hallmark panels would come out empty.")
}

# ---- 2. Dataset id to legacy vocabulary ----
# The extended collections are human gene sets run on the human ranked lists, so
# there is one organism and no per-organism duplication to check.
parse_id <- function(id) {
  if (grepl("^RNA_", id)) {
    return(list(Omics = "RNA", Normalization = NA_character_, Comparison = sub("^RNA_", "", id)))
  }
  if (grepl("^Prot_agenorm_", id)) {
    return(list(Omics = "Prot", Normalization = "agenorm", Comparison = sub("^Prot_agenorm_", "", id)))
  }
  if (grepl("^Prot_normall_", id)) {
    return(list(Omics = "Prot", Normalization = "normall", Comparison = sub("^Prot_normall_", "", id)))
  }
  stop("Unrecognised dataset id in the nested object: ", id,
       ". Expected RNA_<comparison>, Prot_agenorm_<comparison> or Prot_normall_<comparison>.")
}

# ---- 3. Flatten ----
rows <- list()
for (db in names(EXTENDED_DBS)) {
  for (id in names(nested[[db]])) {
    obj <- nested[[db]][[id]]
    if (!methods::is(obj, "gseaResult")) {
      stop("nested$", db, "$", id, " is a ", class(obj)[1], ", not a gseaResult.")
    }
    df <- as.data.frame(obj@result)
    if (nrow(df) == 0) stop("nested$", db, "$", id, " has no rows.")
    missing_cols <- setdiff(RESULT_COLS, names(df))
    if (length(missing_cols) > 0) {
      stop("nested$", db, "$", id, " is missing the columns ", paste(missing_cols, collapse = ", "))
    }
    p <- parse_id(id)
    rows[[length(rows) + 1]] <- data.frame(
      Database        = EXTENDED_DBS[[db]],
      Omics           = p$Omics,
      Normalization   = p$Normalization,
      Comparison      = p$Comparison,
      Dataset         = id,
      ID              = as.character(df$ID),
      Description     = as.character(df$Description),
      NES             = df$NES,
      pvalue          = df$pvalue,
      p.adjust        = df$p.adjust,
      setSize         = df$setSize,
      enrichmentScore = df$enrichmentScore,
      leading_edge    = as.character(df$leading_edge),
      stringsAsFactors = FALSE
    )
  }
}

rebuilt <- do.call(rbind, rows)
rownames(rebuilt) <- NULL
rebuilt <- rebuilt[, LEGACY_COLS]

# ---- 4. Checks ----
if (anyNA(rebuilt$Dataset) || anyNA(rebuilt$Omics) || anyNA(rebuilt$Comparison)) {
  stop("Some rows could not be mapped to the legacy Dataset vocabulary.")
}
key <- paste(rebuilt$Database, rebuilt$Dataset, rebuilt$ID, sep = " | ")
if (anyDuplicated(key) > 0) {
  stop("Duplicated (Database, Dataset, ID) rows: ", paste(head(key[duplicated(key)], 5), collapse = "; "))
}

# ---- 5. Write ----
saveRDS(rebuilt, OUT)
message("Extended rows: ", nrow(rebuilt), " (",
        paste(sprintf("%s %d", names(table(rebuilt$Database)), as.integer(table(rebuilt$Database))),
              collapse = ", "), ")")
message("Datasets: ", paste(unique(rebuilt$Dataset), collapse = ", "))
message("Written: ", OUT)
