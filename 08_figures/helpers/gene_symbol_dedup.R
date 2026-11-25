# gene_symbol_dedup.R
# One Ensembl gene ID per gene symbol for the per-gene figure panels.
#
# THE PROBLEM
# In the annotated DESeq2 tables a number of gene symbols belong to more than
# one Ensembl gene ID (a native pig gene and a BioMart 1:many ortholog can get
# the same name). Every per-gene panel selects rows with
#   filter(gene_symbol %in% genes) %>% distinct(gene_symbol, .keep_all = TRUE)
# which keeps whichever copy comes first in the table, not the right one. For
# CD68 that was the chromosome 8 copy (mean count 158, FDR 0.00096) instead of
# the native chromosome 12 gene (mean count 1,377, FDR 0.034).
#
# THE FIX
# Drop the non-preferred copies from results_4yo and results_8yo right after
# they are read, so every panel downstream sees one row per symbol. Which copy
# is preferred comes from the curated csv DUPLICATE_GENE_SYMBOLS_261003.csv in
# EXTERNAL_DIR (built from the annotation script's duplicate report and manual
# review, see the README). Its `suggested_copy` column decides where it is
# filled. For the other duplicated symbols the rule is the one used by the
# annotation script: native pig name first, then manual curation, BioMart 1:1,
# human ortholog from the description, name from the description, BioMart
# 1:many, many:many, and the higher baseMean breaks any remaining tie. The csv
# is read once per session and the counts (symbols listed, symbols with a
# suggested copy) are printed when it is read.
#
# Nothing is dropped silently. Every call prints how many rows went and lists
# the symbols whose dropped copy was significant somewhere, because those are
# the panels whose stars can change.
#
# Usage, in each figure script after _common_theme.R:
#   results_8yo <- drop_duplicate_symbol_copies(read_required(...), what = "results_8yo")
#
# NOT applied to fig1 (DEG counts and volcanoes count every Ensembl gene) and
# NOT to the supplementary tables (Table S2 lists both copies on purpose).
# The marker gene sets used for GSEA are built elsewhere (03_markers) and are
# a separate item.

if (!exists("BASE_DIR")) stop("Source config.R before this helper.")

SYMBOL_DEDUP_CSV <- file.path(EXTERNAL_DIR, "DUPLICATE_GENE_SYMBOLS_261003.csv")

# Hand-made decisions, applied after the csv and the priority rule. One Ensembl
# ID per symbol. Add a line here whenever a copy is decided by hand.
# GLUL: the csv suggested the chromosome 3 BioMart 1:1 copy with a mean count
# of 447. The chromosome 9 gene (222,948 counts) is the glutamine synthetase the
# panels and the astrocyte marker set mean, so it is kept.
# FTH1: same pattern. The csv suggested the chromosome 6 BioMart 1:1 copy with
# 46 counts, the chromosome 2 gene is ferritin heavy chain 1 itself (240,293
# counts) and is the one drawn in the microglial state panel.
SYMBOL_DEDUP_OVERRIDES <- c(
  GLUL = "ENSSSCG00000015545",
  FTH1 = "ENSSSCG00000014540"
)

SYMBOL_DEDUP_PRIORITY <- c(
  "Native pig"            = 1,
  "Manual curation"       = 2,
  "BioMart 1:1"           = 3,
  "Human ortholog (desc)" = 4,
  "From description"      = 5,
  "BioMart 1:many"        = 6,
  "BioMart many:many"     = 7
)

# The parsed and ranked csv, kept per session so the 15 calls in a full knit
# read it once. Keyed by csv path.
.symbol_dedup_cache <- new.env(parent = emptyenv())

# A csv column that must be numeric. Empty cells and "NA" become NA, anything
# else that is not a number stops, instead of silently becoming NA.
.dedup_numeric <- function(x, col) {
  v <- suppressWarnings(as.numeric(x))
  txt <- trimws(as.character(x))
  bad <- is.na(v) & !is.na(x) & nzchar(txt) & toupper(txt) != "NA"
  if (any(bad)) {
    stop("gene_symbol_dedup: non-numeric value(s) in csv column ", col, ": ",
         paste(utils::head(unique(txt[bad]), 5), collapse = ", "))
  }
  v
}

#' Read the duplicate-symbol csv and mark one copy per symbol as keep_copy.
#' The result is cached, so the csv is parsed once per session.
symbol_dedup_table <- function(csv = SYMBOL_DEDUP_CSV) {
  if (!is.null(.symbol_dedup_cache[[csv]])) return(.symbol_dedup_cache[[csv]])

  d <- read_required(csv, reader = utils::read.csv, stringsAsFactors = FALSE,
                     check.names = FALSE, fileEncoding = "UTF-8-BOM")
  need <- c("gene_symbol", "ensembl_gene_id", "annotation_source", "baseMean",
            "suggested_copy", "padj_4y", "padj_8y")
  miss <- base::setdiff(need, names(d))
  if (length(miss) > 0) {
    stop("gene_symbol_dedup: csv is missing column(s): ", paste(miss, collapse = ", "))
  }
  d$prio <- unname(SYMBOL_DEDUP_PRIORITY[d$annotation_source])
  d$prio[is.na(d$prio)] <- 8
  d$suggested <- !is.na(d$suggested_copy) & d$suggested_copy == "yes"
  d$baseMean  <- .dedup_numeric(d$baseMean, "baseMean")
  d$baseMean[is.na(d$baseMean)] <- 0
  d$padj_4y   <- .dedup_numeric(d$padj_4y, "padj_4y")
  d$padj_8y   <- .dedup_numeric(d$padj_8y, "padj_8y")
  d <- d[order(d$gene_symbol, !d$suggested, d$prio, -d$baseMean), ]
  d$keep_copy <- !duplicated(d$gene_symbol)

  # hand-made decisions win over the csv and the rule, and are reported
  for (s in names(SYMBOL_DEDUP_OVERRIDES)) {
    id <- SYMBOL_DEDUP_OVERRIDES[[s]]
    hit <- d$gene_symbol == s
    if (!any(hit)) { warning("gene_symbol_dedup: override for ", s, " but the symbol is not in the csv"); next }
    if (!id %in% d$ensembl_gene_id[hit]) {
      stop("gene_symbol_dedup: override ", s, " -> ", id, " is not one of its copies in the csv")
    }
    was <- d$ensembl_gene_id[hit & d$keep_copy]
    d$keep_copy[hit] <- d$ensembl_gene_id[hit] == id
    if (!identical(was, id)) {
      message(sprintf("  gene_symbol_dedup: override %s, keeping %s instead of %s", s, id, was))
    }
  }

  # a symbol with two "yes" rows would be a csv error, say so instead of guessing
  n_yes <- tapply(d$suggested, d$gene_symbol, sum)
  if (any(n_yes > 1)) {
    stop("gene_symbol_dedup: more than one suggested_copy for: ",
         paste(names(n_yes)[n_yes > 1], collapse = ", "))
  }
  rownames(d) <- NULL
  message(sprintf("  gene_symbol_dedup: %s read, %d duplicated symbols, %d with a suggested copy",
                  basename(csv), length(unique(d$gene_symbol)), sum(n_yes > 0)))
  .symbol_dedup_cache[[csv]] <- d
  d
}

#' Drop the non-preferred Ensembl copies of duplicated symbols from a results table.
#'
#' @param res a DESeq2 results data frame with Ensembl IDs in a column
#'   (ensembl_gene_id / gene_id) or in the rownames, and a gene_symbol column.
#' @param table output of symbol_dedup_table(), taken from the session cache when NULL.
#' @param what a label for the message, for example "results_8yo".
#' @return res without the dropped rows, with attribute "dedup_dropped" holding them.
drop_duplicate_symbol_copies <- function(res, table = NULL, what = "results") {
  if (is.null(res)) {
    stop("gene_symbol_dedup: ", what, " is NULL, nothing to de-duplicate. ",
         "Read the results table with read_required() first.")
  }
  if (is.null(table)) table <- symbol_dedup_table()

  id_col <- base::intersect(c("ensembl_gene_id", "gene_id", "Ensembl_ID", "ensembl_id"),
                            names(res))[1]
  ids <- if (!is.na(id_col)) as.character(res[[id_col]]) else rownames(res)
  if (is.null(ids) || !any(grepl("^ENSSSCG", ids))) {
    stop("gene_symbol_dedup: no Ensembl IDs found in ", what,
         " (looked in ensembl_gene_id / gene_id and the rownames)")
  }

  drop_ids <- table$ensembl_gene_id[!table$keep_copy]
  hit <- ids %in% drop_ids
  dropped <- res[hit, , drop = FALSE]

  n_sym <- length(unique(table$gene_symbol[table$ensembl_gene_id %in% ids[hit]]))
  message(sprintf("  gene_symbol_dedup: %s, %d of %d rows dropped so %d duplicated symbols are single",
                  what, sum(hit), length(ids), n_sym))

  # name the dropped copies that were themselves significant at either age,
  # those are the rows whose star disappears from a panel
  td <- table[!table$keep_copy & table$ensembl_gene_id %in% ids[hit], ]
  p4 <- td$padj_4y
  p8 <- td$padj_8y
  sig_drop <- td[(!is.na(p4) & p4 < 0.05) | (!is.na(p8) & p8 < 0.05), ]
  if (nrow(sig_drop) > 0) {
    message("    dropped copies that were significant (a star moves or goes): ",
            paste(sprintf("%s (%s)", sig_drop$gene_symbol, sig_drop$ensembl_gene_id),
                  collapse = ", "))
  }

  out <- res[!hit, , drop = FALSE]
  attr(out, "dedup_dropped") <- dropped
  out
}
