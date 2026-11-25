# compare_extended_flat.R
#
# Compares two versions of the flat extended-GSEA table (the file
# rebuild_extended_gsea_master_v21.R writes) and prints every difference. Used once,
# to check the table rebuilt from the nested object against the file the figures were
# made from, before any figure script reads the new one.
#
#   Rscript scripts_public/04_gsea/compare_extended_flat.R <old.rds> <new.rds>
#
# Prints, in this order.
#   1. columns only in one file, column order, and class differences per column,
#   2. per (Database, Dataset) the pathway IDs only in one file,
#   3. all.equal() on the shared rows aligned by (Database, Dataset, ID), column by
#      column, with the largest absolute difference for numeric columns,
#   4. whether the shared rows come in the same order in both files, and whether the
#      row names are the same.
# Exits with status 1 when any difference was found, so it can gate a re-knit.
# Base R only, no config.R needed.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript compare_extended_flat.R <old.rds> <new.rds>")
}
old_path <- args[1]
new_path <- args[2]
if (!file.exists(old_path)) stop("Old file not found: ", old_path)
if (!file.exists(new_path)) stop("New file not found: ", new_path)

old <- as.data.frame(readRDS(old_path), stringsAsFactors = FALSE)
new <- as.data.frame(readRDS(new_path), stringsAsFactors = FALSE)

key_cols <- c("Database", "Dataset", "ID")
n_diff <- 0L
note <- function(...) { n_diff <<- n_diff + 1L; cat("DIFF ", ..., "\n", sep = "") }
same <- function(...) cat("same ", ..., "\n", sep = "")

cat("old: ", old_path, " (", nrow(old), " rows, ", ncol(old), " columns)\n", sep = "")
cat("new: ", new_path, " (", nrow(new), " rows, ", ncol(new), " columns)\n\n", sep = "")

# ---- 1. Columns ----
only_old <- setdiff(names(old), names(new))
only_new <- setdiff(names(new), names(old))
if (length(only_old)) note("columns only in old: ", paste(only_old, collapse = ", "))
if (length(only_new)) note("columns only in new: ", paste(only_new, collapse = ", "))
shared_cols <- intersect(names(old), names(new))
if (identical(names(old), names(new))) {
  same("column names and order")
} else if (setequal(names(old), names(new))) {
  note("same columns, different order. old: ", paste(names(old), collapse = ", "),
       " | new: ", paste(names(new), collapse = ", "))
}
for (col in shared_cols) {
  if (!identical(class(old[[col]]), class(new[[col]]))) {
    note("class of ", col, ": old ", paste(class(old[[col]]), collapse = "/"),
         ", new ", paste(class(new[[col]]), collapse = "/"))
  }
}
missing_key <- setdiff(key_cols, shared_cols)
if (length(missing_key)) {
  stop("Cannot align rows, key column(s) missing from one file: ", paste(missing_key, collapse = ", "))
}

# ---- 2. Pathway IDs per Database and Dataset ----
cat("\n")
old_key <- paste(old$Database, old$Dataset, old$ID, sep = " | ")
new_key <- paste(new$Database, new$Dataset, new$ID, sep = " | ")
if (anyDuplicated(old_key)) note("old has ", sum(duplicated(old_key)), " duplicated (Database, Dataset, ID) rows")
if (anyDuplicated(new_key)) note("new has ", sum(duplicated(new_key)), " duplicated (Database, Dataset, ID) rows")

groups <- unique(rbind(old[, c("Database", "Dataset")], new[, c("Database", "Dataset")]))
groups <- groups[order(groups$Database, groups$Dataset), ]
for (i in seq_len(nrow(groups))) {
  g_db <- groups$Database[i]
  g_ds <- groups$Dataset[i]
  ids_old <- old$ID[old$Database == g_db & old$Dataset == g_ds]
  ids_new <- new$ID[new$Database == g_db & new$Dataset == g_ds]
  o <- setdiff(ids_old, ids_new)
  n <- setdiff(ids_new, ids_old)
  if (length(o) == 0 && length(n) == 0) {
    same(g_db, " / ", g_ds, ": ", length(ids_old), " IDs")
  } else {
    note(g_db, " / ", g_ds, ": ", length(ids_old), " IDs in old, ", length(ids_new), " in new. ",
         "Only in old (", length(o), "): ", paste(head(o, 10), collapse = ", "),
         if (length(o) > 10) " ..." else "",
         ". Only in new (", length(n), "): ", paste(head(n, 10), collapse = ", "),
         if (length(n) > 10) " ..." else "")
  }
}

# ---- 3. Shared rows, column by column ----
cat("\n")
shared_key <- intersect(old_key, new_key)
cat("shared rows: ", length(shared_key), " of ", nrow(old), " old and ", nrow(new), " new\n", sep = "")
if (length(shared_key) > 0) {
  o_idx <- match(shared_key, old_key)
  n_idx <- match(shared_key, new_key)
  for (col in setdiff(shared_cols, key_cols)) {
    a <- old[[col]][o_idx]
    b <- new[[col]][n_idx]
    eq <- all.equal(a, b, check.attributes = FALSE)
    if (isTRUE(eq)) {
      same(col)
    } else {
      extra <- ""
      if (is.numeric(a) && is.numeric(b)) {
        d <- abs(a - b)
        extra <- sprintf(" | max |diff| %.3g, %d rows differ, %d NA mismatches",
                         suppressWarnings(max(d, na.rm = TRUE)),
                         sum(d > 0, na.rm = TRUE), sum(is.na(a) != is.na(b)))
      } else {
        extra <- sprintf(" | %d rows differ", sum(as.character(a) != as.character(b), na.rm = TRUE))
        ex <- which(as.character(a) != as.character(b))[1]
        if (!is.na(ex)) extra <- paste0(extra, ". First: old '", a[ex], "' vs new '", b[ex], "' at ", shared_key[ex])
      }
      note(col, ": ", paste(eq, collapse = "; "), extra)
    }
  }

  # ---- 4. Row order and row names ----
  cat("\n")
  if (identical(old_key[old_key %in% shared_key], new_key[new_key %in% shared_key])) {
    same("row order of the shared rows")
  } else {
    note("row order of the shared rows differs")
  }
  if (identical(rownames(old), rownames(new))) {
    same("row names")
  } else {
    note("row names differ (old ", paste(head(rownames(old), 3), collapse = ","), " ..., new ",
         paste(head(rownames(new), 3), collapse = ","), " ...)")
  }
}

cat("\n", if (n_diff == 0) "No differences found." else paste(n_diff, "difference(s) found."), "\n", sep = "")
quit(status = if (n_diff == 0) 0 else 1)
