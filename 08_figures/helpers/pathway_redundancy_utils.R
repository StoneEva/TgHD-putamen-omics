# pathway_redundancy_utils.R
# -----------------------------------------------------------------------------
# Reducing redundancy in GSEA dot heatmaps, in two independent steps.
#
#   STEP 1  pr_prune_go_ancestors()   removes rows. Within GO, a parent term
#           always contains its child's genes (true-path rule), so when both are
#           significant in the same direction the parent is not independent
#           evidence. Keeps the most specific term, drops its significant
#           ancestors. Runs separately for GO_BP and GO_CC. Leaves KEGG,
#           Reactome, Hallmark and WikiPathways untouched.
#
#   STEP 2  pr_cluster_pathways()     removes nothing. Groups the surviving
#           rows by gene-set overlap using the EnrichmentMap combined
#           coefficient (Merico et al. 2010, PLoS ONE 5:e13984; defaults per
#           Reimand et al. 2019, Nat Protoc 14:482), so redundant terms sit
#           together. The clusters go to the redundancy csv next to each
#           panel, they are not drawn.
#
# Both steps are non-destructive: they add columns rather than deleting rows,
# so nothing disappears silently and the full set can go to the supplement.
#
# Sourced after dot_heatmap_aesthetics.R (dothm_dims) and
# gsea_dot_heatmap_utils.R (create_gsea_dot_heatmap).
#
# Packages. dplyr is attached by the figure scripts (the pipe is used
# unqualified). GO.db and org.Hs.eg.db are needed at run time, both install
# with clusterProfiler, and are called through their namespaces.
# -----------------------------------------------------------------------------

if (!exists("BASE_DIR")) stop("Source config.R before this helper.")
if (!exists("dothm_dims")) stop("Source dot_heatmap_aesthetics.R before pathway_redundancy_utils.R.")
if (!exists("create_gsea_dot_heatmap")) stop("Source gsea_dot_heatmap_utils.R before pathway_redundancy_utils.R.")
if (!"package:dplyr" %in% search()) stop("library(dplyr) before sourcing pathway_redundancy_utils.R.")

# --- gene sets ---------------------------------------------------------------

#' Pull the exact gene sets used by a GSEA run, harmonised to gene symbols.
#'
#' clusterProfiler's gseGO / gseKEGG / gsePathway return gseaResult objects that
#' carry their gene sets in the @geneSets slot. Using those is exact, there is no
#' annotation round-trip and no risk of the clustering seeing a different
#' universe from the enrichment.
#'
#' Two traps this handles.
#'   1. The saved objects are nested lists, not bare gseaResults.
#'   2. gseGO ran on SYMBOL and gseKEGG on ENTREZID in this project, so KEGG and
#'      GO sets live in different identifier spaces. Left alone they would share
#'      zero genes and every KEGG pathway would silently become its own cluster.
#'      Entrez sets are translated to symbols here, and the translation rate is
#'      reported.
#'
#' @param paths character vector of .rds files.
#' @param org_db annotation package used to translate Entrez to symbol.
#' @return named list of character vectors, one per pathway ID, in symbol space.
pr_gene_sets_from_gsea <- function(paths, org_db = NULL) {

  # Helpers are defined inside so they are always in scope, whatever environment
  # this file happens to be sourced into.

  # The GSEA rds files hold list[[dataset]][[comparison]][[ontology]], so a
  # single-level walk finds nothing. Recurse to any depth.
  collect_gsea <- function(x, acc = list()) {
    if (methods::is(x, "gseaResult")) return(c(acc, x))
    if (is.list(x)) for (el in x) acc <- collect_gsea(el, acc)
    acc
  }

  # Entrez IDs are all digits, gene symbols are not.
  is_entrez <- function(v) {
    v <- v[!is.na(v)]
    if (length(v) == 0) return(FALSE)
    mean(grepl("^[0-9]+$", v)) > 0.8
  }

  if (is.null(org_db)) {
    if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
      stop("org.Hs.eg.db is needed to harmonise KEGG Entrez IDs to symbols.")
    }
    org_db <- org.Hs.eg.db::org.Hs.eg.db
  }

  out <- list()
  n_entrez_sets <- 0L
  unmapped_total <- 0L
  mapped_total <- 0L

  for (p in paths) {
    if (!file.exists(p)) {
      stop("Gene-set source not found: ", p, ". It is written by the GSEA script (04_gsea).")
    }
    objs <- collect_gsea(readRDS(p))
    if (length(objs) == 0) {
      stop("No gseaResult objects found anywhere in: ", p)
    }

    n_added <- 0L
    for (o in objs) {
      gs <- o@geneSets
      if (length(gs) == 0) next

      if (is_entrez(unlist(gs[1], use.names = FALSE))) {
        n_entrez_sets <- n_entrez_sets + length(gs)
        keys <- unique(unlist(gs, use.names = FALSE))
        map <- suppressMessages(AnnotationDbi::mapIds(
          org_db, keys = keys, column = "SYMBOL",
          keytype = "ENTREZID", multiVals = "first"))
        mapped_total   <- mapped_total   + sum(!is.na(map))
        unmapped_total <- unmapped_total + sum(is.na(map))
        gs <- lapply(gs, function(v) unname(map[as.character(v)]))
        gs <- lapply(gs, function(v) v[!is.na(v)])
      }

      # the same pathway appears in several runs with slightly different
      # membership, because @geneSets is filtered to each ranked list. Take the
      # union so membership is as complete and as contrast-independent as possible.
      for (nm in names(gs)) {
        out[[nm]] <- if (is.null(out[[nm]])) gs[[nm]] else base::union(out[[nm]], gs[[nm]])
      }
      n_added <- n_added + length(gs)
    }
    message(sprintf("  %-52s %5d gseaResult(s), %6d gene sets seen",
                    basename(p), length(objs), n_added))
  }

  if (length(out) == 0) stop("No gene sets recovered from any of the given paths.")

  if (n_entrez_sets > 0) {
    pct <- 100 * mapped_total / max(1, mapped_total + unmapped_total)
    message(sprintf("  Entrez sets translated to symbols: %d sets, %.1f%% of IDs mapped",
                    n_entrez_sets, pct))
    if (pct < 90) {
      warning(sprintf("Only %.1f%% of Entrez IDs mapped to a symbol. ", pct),
              "Cross-database clustering will be unreliable.")
    }
  }
  message(sprintf("  total unique gene sets: %d", length(out)))
  out
}

#' Build the symbol-space gene-set list once and cache it.
#'
#' Reading and harmonising the GSEA objects takes a while and every figure script
#' needs the same result, so build it once and reuse. The cache is rebuilt when
#' any source file is newer than it, so a re-run of GSEA cannot leave the panels
#' on stale gene sets. Every source must exist, a partial gene-set list would
#' let step 0 (identical-set de-duplication) miss pairs from the missing
#' database and a panel could gain a row.
#'
#' @param base_dir the project root, BASE_DIR.
#' @param cache the rds the gene sets are kept in.
#' @param sources the GSEA result files to read, by default the GO, KEGG and
#'   Reactome human runs written by the GSEA script (04_gsea).
pr_gene_sets_cached <- function(base_dir = BASE_DIR,
                                cache = file.path(base_dir, "saved_objects",
                                                  "pathway_gene_sets_symbol.rds"),
                                sources = NULL, rebuild = FALSE) {
  if (is.null(sources)) {
    gdir <- file.path(base_dir, "prot_RNA_multiomics_final", "saved_objects", "gsea_results")
    sources <- file.path(gdir, c("gsea_GO_human_all.rds",
                                 "gsea_KEGG_human_all.rds",
                                 "gsea_Reactome_human_all.rds"))
  }
  missing <- sources[!file.exists(sources)]
  if (length(missing) > 0) {
    stop("Gene-set source file(s) not found: ", paste(missing, collapse = ", "),
         ". They are written by the GSEA script (04_gsea). Run that first.")
  }
  if (!rebuild && file.exists(cache)) {
    newest_source <- max(file.info(sources)$mtime)
    if (file.info(cache)$mtime < newest_source) {
      message("  gene-set cache is older than its sources, rebuilding")
    } else {
      gs <- readRDS(cache)
      message(sprintf("  gene sets from cache: %d sets (%s)",
                      length(gs), format(file.info(cache)$mtime, "%Y-%m-%d %H:%M")))
      return(gs)
    }
  }
  message("  building the gene-set cache, this takes a minute")
  gs <- pr_gene_sets_from_gsea(sources)
  dir.create(dirname(cache), showWarnings = FALSE, recursive = TRUE)
  saveRDS(gs, cache)
  message("  cached to ", cache)
  gs
}

#' Sanity check before clustering, so a zero-overlap identifier mismatch cannot
#' pass unnoticed. Reports the best between-database similarity found.
pr_check_gene_sets <- function(gene_sets, ids, db_of) {
  db <- db_of[ids]
  tab <- table(db[!is.na(db)])
  message("  gene sets per database: ",
          paste(sprintf("%s %d", names(tab), as.integer(tab)), collapse = ", "))
  if (length(tab) < 2) return(invisible(TRUE))

  dbs <- names(tab)
  for (i in seq_along(dbs)) for (j in seq_along(dbs)) {
    if (j <= i) next
    a_ids <- ids[which(db == dbs[i])]; b_ids <- ids[which(db == dbs[j])]
    a_ids <- base::intersect(a_ids, names(gene_sets)); b_ids <- base::intersect(b_ids, names(gene_sets))
    if (!length(a_ids) || !length(b_ids)) next
    best <- 0
    for (a in a_ids) for (b in b_ids) {
      A <- gene_sets[[a]]; B <- gene_sets[[b]]
      if (!length(A) || !length(B)) next
      best <- max(best, length(base::intersect(A, B)) / min(length(A), length(B)))
    }
    message(sprintf("  best overlap %s vs %s: %.3f", dbs[i], dbs[j], best))
    if (best < 0.01) {
      warning("Gene sets from ", dbs[i], " and ", dbs[j], " share almost no genes. ",
              "This usually means they are still in different identifier spaces, ",
              "not that they are biologically unrelated. Check before trusting the clusters.")
    }
  }
  invisible(TRUE)
}

# --- step 1, GO ancestor pruning ---------------------------------------------

#' Flag GO terms that are significant ancestors of a more specific significant term.
#'
#' An ancestor is dropped only if the descendant is significant and concordant
#' in EVERY contrast where the ancestor is significant. This is contrast-
#' independent, so one rule serves every panel and no reference comparison has
#' to be named per figure.
#'
#' @param df long GSEA table, one row per pathway x contrast.
#' @param contrast_col the column that names the contrast of each row.
#' @return `df` with two extra columns, `go_keep` (logical) and `go_drop_reason`.
pr_prune_go_ancestors <- function(df,
                                  id_col       = "Pathway_ID",
                                  db_col       = "Database",
                                  nes_col      = "NES",
                                  padj_col     = "p.adjust",
                                  contrast_col = "Dataset_Comparison",
                                  alpha        = 0.05,
                                  go_databases = c("GO_BP", "GO_CC")) {

  if (!requireNamespace("GO.db", quietly = TRUE)) {
    stop("GO.db is required for ancestor pruning. It installs with clusterProfiler.")
  }

  ont_map <- list(GO_BP = "BP", GO_CC = "CC", GO_MF = "MF")
  anc_env <- list(BP = GO.db::GOBPANCESTOR,
                  CC = GO.db::GOCCANCESTOR,
                  MF = GO.db::GOMFANCESTOR)

  df$go_keep <- TRUE
  df$go_drop_reason <- NA_character_

  for (dbname in go_databases) {
    ont <- ont_map[[dbname]]
    if (is.null(ont)) {
      warning("No GO ontology mapping for database '", dbname, "', skipped.")
      next
    }
    sub <- df[df[[db_col]] == dbname, , drop = FALSE]
    if (nrow(sub) == 0) {
      message(sprintf("  %s: no rows, nothing to prune", dbname))
      next
    }

    # significance and direction, per term
    sig_tab <- sub %>%
      dplyr::mutate(.sig  = .data[[padj_col]] < alpha,
                    .sign = sign(.data[[nes_col]]))

    # significant somewhere, and its sign per contrast, handled below
    sig_ids <- unique(sig_tab[[id_col]][sig_tab$.sig])

    sig_ids <- unique(sig_ids)
    if (length(sig_ids) < 2) {
      message(sprintf("  %s: %d significant term(s), nothing to prune",
                      dbname, length(sig_ids)))
      next
    }

    anc_list <- AnnotationDbi::as.list(anc_env[[ont]])
    missing_ids <- base::setdiff(sig_ids, names(anc_list))
    if (length(missing_ids) > 0) {
      warning(length(missing_ids), " ", dbname,
              " term(s) absent from the GO.db ancestor table and therefore never ",
              "pruned (likely obsolete IDs): ",
              paste(utils::head(missing_ids, 5), collapse = ", "),
              if (length(missing_ids) > 5) " ..." else "")
    }

    drop_ids <- character(0)
    reasons  <- character(0)
    for (child in sig_ids) {
      anc <- anc_list[[child]]
      if (is.null(anc)) next
      anc <- base::setdiff(anc, "all")
      redundant <- base::intersect(anc, sig_ids)
      if (length(redundant) == 0) next

      keep_same <- redundant[vapply(redundant, function(a) {
        rows_a <- sig_tab[sig_tab[[id_col]] == a & sig_tab$.sig, , drop = FALSE]
        if (nrow(rows_a) == 0) return(FALSE)
        all(vapply(seq_len(nrow(rows_a)), function(i) {
          cc <- rows_a[[contrast_col]][i]
          rc <- sig_tab[sig_tab[[id_col]] == child &
                        sig_tab[[contrast_col]] == cc, , drop = FALSE]
          nrow(rc) == 1 && rc$.sig && rc$.sign == rows_a$.sign[i]
        }, logical(1)))
      }, logical(1))]
      if (length(keep_same) == 0) next
      drop_ids <- c(drop_ids, keep_same)
      reasons  <- c(reasons, rep(child, length(keep_same)))
    }

    if (length(drop_ids) == 0) {
      message(sprintf("  %s: %d significant terms, 0 redundant ancestors",
                      dbname, length(sig_ids)))
      next
    }

    # one term can be an ancestor of several children, keep the first reason
    keep_first <- !duplicated(drop_ids)
    drop_ids   <- drop_ids[keep_first]
    reasons    <- reasons[keep_first]

    idx <- df[[db_col]] == dbname & df[[id_col]] %in% drop_ids
    df$go_keep[idx] <- FALSE
    df$go_drop_reason[idx] <-
      paste0("ancestor of ", reasons[match(df[[id_col]][idx], drop_ids)])

    message(sprintf("  %s: %d significant terms -> %d kept, %d dropped as ancestors",
                    dbname, length(sig_ids),
                    length(sig_ids) - length(drop_ids), length(drop_ids)))
  }

  df
}

# --- step 2, gene-overlap clustering -----------------------------------------

#' Pairwise gene-set similarity.
#'
#' @param method "combined" is the EnrichmentMap default,
#'   0.5 * Jaccard + 0.5 * overlap coefficient. The manuscript uses "combined".
pr_similarity <- function(gene_sets, ids,
                          method = c("combined", "jaccard", "overlap")) {
  method <- match.arg(method)
  missing <- base::setdiff(ids, names(gene_sets))
  if (length(missing) > 0) {
    warning(length(missing), " pathway(s) have no gene set and are placed in ",
            "singleton clusters: ",
            paste(utils::head(missing, 5), collapse = ", "),
            if (length(missing) > 5) " ..." else "")
  }
  ids  <- base::intersect(ids, names(gene_sets))
  sets <- lapply(gene_sets[ids], unique)
  n <- length(ids)
  S <- matrix(0, n, n, dimnames = list(ids, ids))
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      if (j <= i) next
      a <- sets[[i]]; b <- sets[[j]]
      inter <- length(base::intersect(a, b))
      if (inter == 0) next
      jac <- inter / length(base::union(a, b))
      ovl <- inter / min(length(a), length(b))
      S[i, j] <- S[j, i] <- switch(method,
                                   combined = 0.5 * jac + 0.5 * ovl,
                                   jaccard  = jac,
                                   overlap  = ovl)
    }
  }
  diag(S) <- 1
  S
}

#' Cluster pathways by gene-set overlap.
#'
#' Clustering uses FULL gene-set membership, not the leading edge, because the
#' leading edge is contrast-specific (in this dataset the 4y and 8y leading
#' edges of the same mitochondrial term share a median Jaccard of only 0.45)
#' and a multi-column heatmap needs one row set for all columns.
#'
#' @param threshold similarity at which to cut. 0.375 is the EnrichmentMap /
#'   Reimand 2019 default for the combined coefficient.
pr_cluster_pathways <- function(gene_sets, ids,
                                threshold = 0.375,
                                method    = c("combined", "jaccard", "overlap"),
                                linkage   = "average") {
  method <- match.arg(method)
  ids_in <- unique(ids)
  usable <- base::intersect(ids_in, names(gene_sets))
  orphan <- base::setdiff(ids_in, usable)

  if (length(usable) < 2) {
    warning("Fewer than two pathways have gene sets, every row becomes a singleton.")
    return(data.frame(Pathway_ID = ids_in,
                      cluster    = seq_along(ids_in),
                      stringsAsFactors = FALSE))
  }

  S <- pr_similarity(gene_sets, usable, method = method)
  d <- stats::as.dist(1 - S)
  h <- stats::hclust(d, method = linkage)
  cl <- stats::cutree(h, h = 1 - threshold)

  res <- data.frame(Pathway_ID = names(cl),
                    cluster    = as.integer(cl),
                    stringsAsFactors = FALSE)
  if (length(orphan) > 0) {
    res <- rbind(res, data.frame(Pathway_ID = orphan,
                                 cluster = max(res$cluster) + seq_along(orphan),
                                 stringsAsFactors = FALSE))
  }
  # renumber so cluster order follows the dendrogram, keeps related rows adjacent
  ord <- c(h$labels[h$order], orphan)
  res$cluster <- as.integer(factor(res$cluster,
                                   levels = unique(res$cluster[match(ord, res$Pathway_ID)])))
  message(sprintf("  %d pathways -> %d clusters at %s similarity >= %.3f",
                  nrow(res), max(res$cluster), method, threshold))
  res[match(ids_in, res$Pathway_ID), , drop = FALSE]
}

#' Name each cluster after its member with the largest gene set.
pr_label_clusters <- function(clusters, gene_sets, name_lookup) {
  clusters$n_genes <- vapply(clusters$Pathway_ID,
                             function(i) if (!is.null(gene_sets[[i]]))
                               length(unique(gene_sets[[i]])) else 0L,
                             integer(1))
  clusters$Pathway_Name <- unname(name_lookup[clusters$Pathway_ID])

  auto <- clusters %>%
    dplyr::group_by(cluster) %>%
    # largest gene set wins, alphabetical tie-break so it is deterministic
    dplyr::arrange(dplyr::desc(n_genes), Pathway_Name, .by_group = TRUE) %>%
    dplyr::summarise(auto_label = dplyr::first(Pathway_Name),
                     n_members  = dplyr::n(), .groups = "drop")

  auto$label <- auto$auto_label

  dplyr::left_join(clusters, auto, by = "cluster")
}

# --- rows of a built panel ---------------------------------------------------

#' Recover the pathway ID behind every row of a built dot heatmap, in plot order.
#'
#' create_gsea_dot_heatmap() plots a cleaned label (prefixes removed, underscores
#' replaced, sentence-cased, wrapped, sometimes a database suffix appended), so
#' reconstructing that string outside the helper is fragile. The built ggplot
#' still carries the original columns in p$data, so read the mapping from there.
#' tidyr::complete() adds filler rows with no ID, which are dropped here.
#'
#' @return character vector of IDs, one per y-axis level, bottom row first.
pr_row_ids_from_plot <- function(p, id_col = "Pathway_ID",
                                 label_col = "Pathway_Name_Clean") {
  if (is.null(p)) stop("pr_row_ids_from_plot() got NULL instead of a plot.")
  d <- p$data
  if (!all(c(id_col, label_col) %in% names(d))) {
    stop("The built plot has no '", id_col, "' or '", label_col,
         "' column, so rows cannot be matched. Columns present: ",
         paste(utils::head(names(d), 20), collapse = ", "))
  }
  lv <- levels(d[[label_col]])
  if (is.null(lv)) lv <- unique(as.character(d[[label_col]]))

  map <- d[!is.na(d[[id_col]]), c(label_col, id_col), drop = FALSE]
  map[[label_col]] <- as.character(map[[label_col]])
  map <- map[!duplicated(map[[label_col]]), , drop = FALSE]

  ids <- map[[id_col]][match(lv, map[[label_col]])]
  if (anyNA(ids)) {
    warning(sum(is.na(ids)), " of ", length(ids),
            " panel rows could not be matched to a ", id_col,
            ". Those rows get no cluster.")
  }
  ids
}

# --- one-call wrapper for the figure scripts ---------------------------------

#' Build a dot heatmap with identical gene sets de-duplicated and GO ancestors
#' pruned, and cluster the rows it shows.
#'
#' Drop-in companion to create_gsea_dot_heatmap(). Give it the same plot_data you
#' already pass to that function, plus the gene sets, and it returns the reduced
#' panel. The original panel is untouched, so every figure keeps both versions.
#'
#' Pruning is contrast-independent. An ancestor is dropped only when its
#' descendant is significant and concordant in EVERY comparison where the
#' ancestor is significant. That keeps one rule for all figures and avoids
#' having to name a reference comparison per panel.
#'
#' @param cluster compute gene-overlap clusters. They are written to the
#'   redundancy csv by pr_write_tables(). Set FALSE for pruning only,
#'   in which case `gene_sets` may be NULL and nothing slow happens.
#' @param ... passed straight to create_gsea_dot_heatmap(), including
#'   force_include for pathways the Results text names by hand.
#' @param protect_names character vector of Pathway_Name values that redundancy
#'   reduction must not remove. Use it together with force_include, which only
#'   protects a pathway from the SELECTION step, not from GO ancestor pruning.
#' @return list with $plot, $panel (the same ggplot), $clusters, $row_ids,
#'   $data_pruned and $counts.
pr_dot_heatmap_clustered <- function(plot_data, gene_sets = NULL,
                                     ...,
                                     cluster         = TRUE,
                                     identical_sets  = TRUE,
                                     exclude_ids     = character(0),
                                     alpha           = 0.05,
                                     threshold       = 0.375,
                                     method          = "combined",
                                     protect_names   = NULL) {

  needed <- c("Pathway_ID", "Pathway_Name", "Database", "NES", "p.adjust")
  miss <- base::setdiff(needed, names(plot_data))
  if (length(miss) > 0) {
    stop("plot_data is missing required column(s): ", paste(miss, collapse = ", "))
  }

  n_before <- dplyr::n_distinct(plot_data$Pathway_ID[plot_data$p.adjust < alpha])

  # ID to name lookup, built once for every step below
  name_lookup <- plot_data %>% dplyr::distinct(Pathway_ID, Pathway_Name) %>%
    { stats::setNames(.$Pathway_Name, .$Pathway_ID) }

  # 0a. drop pathways with IDENTICAL gene membership.
  # Some GO pairs are annotated to exactly the same genes in this universe, for
  # example NADH dehydrogenase complex assembly and mitochondrial respiratory
  # chain complex I assembly, which is why they carry identical NES and FDR in
  # every column. Ancestor pruning does not always catch them, because the
  # relation is not always is_a. Keeping one of an identical pair is
  # de-duplication, not selection, so it needs no defence beyond a Methods line.
  # The survivor is the one whose name is shortest, then alphabetical, so the
  # choice is deterministic and does not depend on the data.
  if (identical_sets && !is.null(gene_sets)) {
    ids_here <- unique(plot_data$Pathway_ID)
    key <- vapply(ids_here, function(i) {
      g <- gene_sets[[i]]
      if (is.null(g) || !length(g)) return(NA_character_)
      paste(sort(unique(g)), collapse = "\r")
    }, character(1))
    dup_keys <- unique(key[!is.na(key) & duplicated(key)])
    for (k in dup_keys) {
      tied <- ids_here[!is.na(key) & key == k]
      labs <- name_lookup[tied]
      keep <- tied[order(nchar(labs), labs)][1]
      # a protected name always wins the tie, so a pathway the Results text
      # cites is never the one dropped as the duplicate
      if (!is.null(protect_names)) {
        prot_tied <- tied[name_lookup[tied] %in% protect_names]
        if (length(prot_tied) > 0) keep <- prot_tied[1]
      }
      drop <- base::setdiff(tied, keep)
      exclude_ids <- base::union(exclude_ids, drop)
      message(sprintf("  identical gene set, keeping '%s', dropping %s",
                      name_lookup[[keep]], paste(sprintf("'%s'", name_lookup[drop]), collapse = ", ")))
    }
  }

  # 0b. manual exclusions, for anything the rules cannot reach.
  if (length(exclude_ids) > 0) {
    hit <- plot_data$Pathway_ID %in% exclude_ids
    if (!any(hit)) {
      warning("None of the exclude_ids were found in this panel: ",
              paste(utils::head(exclude_ids, 5), collapse = ", "))
    }
    plot_data <- plot_data[!hit, , drop = FALSE]
  }

  # 1. prune GO ancestors
  pruned <- pr_prune_go_ancestors(plot_data, alpha = alpha)
  keep_ids <- unique(pruned$Pathway_ID[pruned$go_keep])

  # protect_names. GO ancestor pruning drops a parent term when a significant
  # child survives, which is right in general but wrong for a term the Results
  # text names by hand. Anything listed here is put back.
  if (!is.null(protect_names) && length(protect_names) > 0) {
    prot_ids <- unique(pruned$Pathway_ID[pruned$Pathway_Name %in% protect_names])
    if (length(prot_ids) == 0) {
      warning("protect_names: none of these are in this panel: ",
              paste(utils::head(protect_names, 5), collapse = ", "))
    }
    put_back <- base::setdiff(prot_ids, keep_ids)
    if (length(put_back) > 0) {
      message(sprintf("  protect_names: kept %d pruned term(s): %s",
                      length(put_back),
                      paste(unique(pruned$Pathway_Name[pruned$Pathway_ID %in% put_back]),
                            collapse = ", ")))
    }
    keep_ids <- base::union(keep_ids, prot_ids)
  }

  data_pruned <- pruned[pruned$Pathway_ID %in% keep_ids, , drop = FALSE]

  # 2. build the panel from the reduced data
  panel <- create_gsea_dot_heatmap(data_pruned, ...)
  if (is.null(panel)) {
    stop("create_gsea_dot_heatmap() returned NULL, no clustered panel for '",
         if (!is.null(list(...)$title)) list(...)$title else "untitled panel", "'.")
  }

  # 3. the rows the panel actually shows, in plot order
  row_ids <- pr_row_ids_from_plot(panel)
  row_ids_ok <- row_ids[!is.na(row_ids)]

  labelled <- NULL
  n_clusters <- NA_integer_

  if (cluster) {
    if (is.null(gene_sets)) {
      stop("cluster = TRUE needs `gene_sets`. Pass pr_gene_sets_cached(BASE_DIR), ",
           "or set cluster = FALSE for pruning only.")
    }
    db_of <- plot_data %>% dplyr::distinct(Pathway_ID, Database) %>%
      { stats::setNames(.$Database, .$Pathway_ID) }
    pr_check_gene_sets(gene_sets, row_ids_ok, db_of)

    clusters <- pr_cluster_pathways(gene_sets, row_ids_ok,
                                    threshold = threshold, method = method)
    labelled <- pr_label_clusters(clusters, gene_sets, name_lookup)
    n_clusters <- max(labelled$cluster, na.rm = TRUE)
  }

  message(sprintf("  %d significant -> %d rows shown%s",
                  n_before, length(row_ids_ok),
                  if (cluster) sprintf(" -> %d clusters", n_clusters) else ""))

  list(plot     = panel,
       panel    = panel,
       clusters = labelled,
       row_ids  = row_ids,
       data_pruned = data_pruned,
       counts   = c(before   = n_before,
                    after    = length(row_ids_ok),
                    clusters = n_clusters))
}

#' Save a clustered panel next to the original, with a suffix.
#'
#' Writes png and pdf into every directory given, so a KEGG+GO panel can go to
#' both the working output folder and FIG_MANU_MAIN in one call.
#'
#' Sizing, in order of precedence.
#'   1. `width` / `height` given explicitly win outright, for the
#'      `width = 3, height = 2` style.
#'   2. otherwise dothm_dims() computes them, and anything in `dims_args` is
#'      passed through to it, for the
#'      `line_h = 0.10, row_pad = 0.02, label_w = 2.4, col_w = 0.50` style.
#'   3. `height` alone is the common case, a fixed value so the panels of a pair
#'      match regardless of how many rows each ends up with.
#'
#' @param dims_args named list passed to dothm_dims(), e.g.
#'   list(row_pad = 0.03, max_height = 8.0)
#' @param extra_width inches added to the computed width.
pr_save_clustered <- function(res, base_name, dirs, suffix = "_clustered",
                              width = NULL, height = NULL,
                              n_cols = 4, dims_args = list(),
                              extra_width = 0,
                              dpi = 300, bg = "white") {
  if (is.null(res$plot)) {
    stop("pr_save_clustered(): nothing to save for '", base_name, "', the panel is NULL.")
  }
  n_rows <- length(res$row_ids)

  labs <- levels(res$panel$data$Pathway_Name_Clean)
  d <- do.call(dothm_dims,
               utils::modifyList(list(n_rows = n_rows, n_cols = n_cols,
                                      labels = labs, profile = "classic"),
                                 dims_args))
  w_auto <- d$width + extra_width
  h_auto <- d$height

  w <- if (!is.null(width))  width  else w_auto
  h <- if (!is.null(height)) height else h_auto

  message(sprintf("  %s: %d rows, canvas %.2f x %.2f in%s",
                  base_name, n_rows, w, h,
                  if (!is.null(width) || !is.null(height)) " (manual)" else ""))

  for (dir_i in dirs) {
    if (is.null(dir_i) || is.na(dir_i)) {
      stop("pr_save_clustered(): an output folder for '", base_name, "' is NULL or NA")
    }
    dir.create(dir_i, showWarnings = FALSE, recursive = TRUE)
    f_png <- file.path(dir_i, paste0(base_name, suffix, ".png"))
    f_pdf <- file.path(dir_i, paste0(base_name, suffix, ".pdf"))
    suppressMessages({
      ggplot2::ggsave(f_png, res$plot, width = w, height = h, dpi = dpi, bg = bg)
      ggplot2::ggsave(f_pdf, res$plot, width = w, height = h)
    })
    message("  saved ", f_png)
  }
  invisible(c(width = w, height = h))
}

#' Common canvas height for a set of panels, so a pair renders the same size.
#'
#' Pass the results you want matched and use the returned value as `height` in
#' each pr_save_clustered() call. Beats hard-coding a number that later stops
#' fitting when the row count changes.
#' @param profile the geometry set of DOTHM_GEOMS used, "classic" here.
pr_common_height <- function(..., n_cols = 4, dims_args = list(), min_height = 4,
                             profile = "classic") {
  res_list <- list(...)
  if (length(res_list) == 1 && is.list(res_list[[1]]) && is.null(res_list[[1]]$plot)) {
    res_list <- res_list[[1]]
  }
  hs <- vapply(res_list, function(r) {
    if (is.null(r$panel)) return(NA_real_)
    labs <- levels(r$panel$data$Pathway_Name_Clean)
    d <- do.call(dothm_dims,
                 utils::modifyList(list(n_rows = length(r$row_ids), n_cols = n_cols,
                                        labels = labs, profile = profile), dims_args))
    d$height
  }, numeric(1))
  h <- max(c(hs, min_height), na.rm = TRUE)
  message(sprintf("  common height for %d panel(s): %.2f in", length(res_list), h))
  h
}

# --- supplement --------------------------------------------------------------

#' Write the unreduced table: every pathway, its cluster, and whether GO pruning
#' dropped it. One csv per panel, next to the panel.
pr_write_tables <- function(labelled, pruned_df, out_dir,
                            prefix = "pathway_redundancy",
                            id_col = "Pathway_ID") {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  prune_info <- pruned_df %>%
    dplyr::select(dplyr::all_of(id_col), go_keep, go_drop_reason) %>%
    dplyr::distinct()

  full <- labelled %>%
    dplyr::left_join(prune_info, by = id_col) %>%
    dplyr::arrange(cluster, dplyr::desc(n_genes))

  f1 <- file.path(out_dir, paste0(prefix, "_full_table.csv"))
  utils::write.csv(full, f1, row.names = FALSE)

  message("  wrote ", f1)
  invisible(f1)
}
