# https://r-pkgs.org/whole-game.html

# =============================================================================
# Internal helpers (not exported)
# Used for comps parsing, design matrices, contrasts, and result formatting.
# =============================================================================

# What a formula in comps can use. It is run as R code when the model is built, so anything else, such as
# system(), is refused.
.formula_functions <- c(
  "~", "+", "-", "*", "/", ":", "^", "(", "|", "%in%",
  "I", "log", "log2", "log10", "log1p", "sqrt", "exp", "scale", "factor", "poly"
)

.check_formula_functions <- function(x) {
  if (!is.call(x)) return(invisible(TRUE))
  fun <- paste(deparse(x[[1]]), collapse = "")
  if (!is.name(x[[1]]) || !as.character(x[[1]]) %in% .formula_functions) {
    stop(
      "A formula in comps cannot use ", fun, "(). It can have column names, numbers, the operators ",
      "+ - * : / ^ and (1|column), and the functions ",
      paste(grep("^[A-Za-z]", .formula_functions, value = TRUE), collapse = ", "), ".",
      call. = FALSE
    )
  }
  for (part in as.list(x)[-1]) .check_formula_functions(part)
  invisible(TRUE)
}

# Parse a per-row formula string; default is ~ Condition.
.parse_comp_formula <- function(formula_entry) {
  if (is.null(formula_entry) || length(formula_entry) == 0 ||
      (length(formula_entry) == 1 && (is.na(formula_entry) || !nzchar(trimws(as.character(formula_entry)))))) {
    return(as.formula("~ Condition"))
  }
  f <- trimws(as.character(formula_entry))
  if (!startsWith(f, "~")) f <- paste("~", f)
  f <- as.formula(f)
  .check_formula_functions(f)
  .check_random_effects(f, .formula_chr(f))
  f
}

# (1|column) is the only random effect that the tests, propeller and Milo can use. Any other term with a bar
# would be read as an ordinary one, and stop later with a message about something else.
.check_random_effects <- function(x, formula, in_parentheses = FALSE) {
  if (!is.call(x)) return(invisible(TRUE))
  if (!identical(x[[1]], as.name("|"))) {
    for (part in as.list(x)[-1]) .check_random_effects(part, formula, identical(x[[1]], as.name("(")))
    return(invisible(TRUE))
  }
  text <- function(part) paste(deparse(part), collapse = " ")
  group <- all.vars(x[[3]])
  use <- paste0("(1|", if (length(group)) group[length(group)] else "Patient", ")")
  problem <- if (!in_parentheses) {
    paste0("A random effect needs parentheses: ", use, ".")
  } else if (!identical(x[[2]], 1)) {
    paste0("(", text(x), ") is a random slope, which is not supported. Use ", use, ". It gives each ", group[length(group)], " its own baseline.")
  } else if (!is.name(x[[3]])) {
    paste0("(", text(x), ") uses more than one column, which is not supported. Use ", use, ", and add the other column as an ordinary term if it matters.")
  } else if (!grepl("^[A-Za-z.][A-Za-z0-9_.]*$", as.character(x[[3]]))) {
    paste0("The column in (", text(x), ") can only have letters, digits, '.' and '_' in its name. Rename it in sample_metadata.")
  }
  if (!is.null(problem)) stop("The formula '", formula, "' cannot be used. ", problem, call. = FALSE)
  invisible(TRUE)
}

# Character form of a formula for regex parsing of (1|var) terms.
.formula_chr <- function(formula) {
  paste(deparse(as.formula(formula), width.cutoff = 500L), collapse = " ")
}

# Columns that any comps row uses as (1|Var).
.comps_random_effects <- function(comps) {
  unique(unlist(lapply(comps$formula, function(f) .formula_random_effect_vars(.parse_comp_formula(f)))))
}

# Extract intercept random-effect variables from (1|Var) terms.
.formula_random_effect_vars <- function(formula) {
  f_chr <- .formula_chr(formula)
  m <- gregexpr("\\(\\s*1\\s*\\|\\s*([A-Za-z.][A-Za-z0-9_.]*)\\s*\\)", f_chr, perl = TRUE)
  starts <- as.integer(m[[1]])
  if (length(starts) == 1L && starts[1] == -1L) return(character())
  lens <- attr(m[[1]], "match.length")
  caps <- attr(m[[1]], "capture.start")
  cap_lens <- attr(m[[1]], "capture.length")
  vapply(seq_along(starts), function(i) {
    substr(f_chr, caps[i], caps[i] + cap_lens[i] - 1L)
  }, character(1))
}

.formula_has_random_effect <- function(formula) {
  length(.formula_random_effect_vars(formula)) > 0L
}

# Strip (1|var) terms so model.matrix / propeller fixed designs stay valid.
.fixed_effects_formula <- function(formula) {
  f_chr <- .formula_chr(formula)
  f_chr <- gsub("\\(\\s*1\\s*\\|\\s*[A-Za-z.][A-Za-z0-9_.]*\\s*\\)", "", f_chr)
  f_chr <- gsub("\\+\\s*\\+", "+", f_chr)
  f_chr <- gsub("~\\s*\\+", "~ ", f_chr)
  f_chr <- gsub("\\+\\s*$", "", f_chr)
  f_chr <- trimws(gsub("\\s+", " ", f_chr))
  if (!nzchar(f_chr) || grepl("^~\\s*$", f_chr)) f_chr <- "~ 1"
  as.formula(f_chr)
}

# Pseudobulk DE tests. All of them take the same formulas and contrasts. Only Dream takes (1|var).
.pseudobulk_de_tests <- c("EdgeR-LRT", "EdgeR-QLF", "DESeq2", "Dream")

# Enforce Dream vs edgeR/DESeq2 pairing rules for a comps formula.
.validate_de_formula <- function(DE_test, formula) {
  has_re <- .formula_has_random_effect(formula)
  if (identical(DE_test, "Dream")) {
    if (!has_re) {
      stop(
        "DE_test = 'Dream' requires a random effect in comps$formula, ",
        "e.g. '~ Condition + (1|Patient)'. Got: ", .formula_chr(formula),
        call. = FALSE
      )
    }
    return(invisible(TRUE))
  }
  if (DE_test %in% .pseudobulk_de_tests && has_re) {
    stop(
      "comps$formula includes a random effect (", .formula_chr(formula), "). ",
      "Use DE_test = 'Dream' for paired mixed-model DE, or remove (1|var) for edgeR/DESeq2.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Scan all comps formulas for Dream / edgeR-DESeq2 consistency (pipeline preflight).
.validate_comps_de_formulas <- function(comps, DE_test) {
  comps <- .normalize_comps(comps)
  forms <- unique(comps$formula)
  has_any_re <- any(vapply(forms, function(f) {
    .formula_has_random_effect(.parse_comp_formula(f))
  }, logical(1)))
  if (identical(DE_test, "Dream")) {
    if (!has_any_re) {
      stop(
        "DE_test = 'Dream' requires at least one comps$row with a random effect, ",
        "e.g. formula = '~ Condition + (1|Patient)'.",
        call. = FALSE
      )
    }
  } else if (DE_test %in% .pseudobulk_de_tests && has_any_re) {
    stop(
      "At least one comps$formula includes (1|var). ",
      "Use DE_test = 'Dream' for paired mixed-model DE, or remove random effects for edgeR/DESeq2.",
      call. = FALSE
    )
  }
  for (f in forms) .validate_de_formula(DE_test, .parse_comp_formula(f))
  invisible(TRUE)
}

# TRUE when fixed design is only ~ Condition (simple propeller).
.is_simple_condition_design <- function(design_formula) {
  fixed <- .fixed_effects_formula(design_formula)
  tl <- attr(terms(fixed), "term.labels")
  length(tl) == 1L && tl[[1]] == "Condition"
}

# Ranked gene weights for downstream GSEA: -log10(p) * sign(LFC), with underflow fix.
# DESeq2 gives no p-value to genes with an outlier count. They stay in the table without a weight.
.add_pseudobulk_gene_weights <- function(res, lfc_col, pval_col) {
  known <- !is.na(res[[pval_col]]) & !is.na(res[[lfc_col]])
  logFC_vec <- stats::setNames(res[[lfc_col]][known], res$gene_symbol[known])
  scores <- stats::setNames(-log10(res[[pval_col]][known]) * sign(logFC_vec), names(logFC_vec))
  scores <- scDAPP::fix_underflow(sort(scores, decreasing = TRUE), logFC_vec)
  res$weight <- scores[match(res$gene_symbol, names(scores))]
  res[order(res$weight, decreasing = TRUE), , drop = FALSE]
}

# Columns of the DE table that describe the comparison. The rest are results.
.de_comparison_columns <- c("label", "formula", "c0", "c1", "contrast", "up_label", "down_label", "cluster")

# The comparisons in a DE or pathway table, one row each, with the names of their directions. Tables
# made before Up / Down comparisons existed have no such names, so they use c1 and c0.
# comps: keep only these, if every row has a label.
.comparisons_in <- function(results, comps = NULL) {
  columns <- setdiff(.de_comparison_columns, "cluster")
  for (v in setdiff(columns, names(results))) results[[v]] <- rep(NA_character_, nrow(results))
  out <- unique(results[columns])
  out[] <- lapply(out, as.character)
  out$up_label <- ifelse(is.na(out$up_label), out$c1, out$up_label)
  out$down_label <- ifelse(is.na(out$down_label), out$c0, out$down_label)
  labels <- as.data.frame(comps)$label
  if (length(labels) && all(!is.na(labels) & nzchar(labels))) out <- out[out$label %in% labels, , drop = FALSE]
  rownames(out) <- NULL
  out
}

# The view of a comparison that is described by one row of such a table. An older table can hold a
# contrast that is no longer read, but its c0 and c1 say the same.
.view_from_table <- function(comparison, sample_metadata) {
  read <- function(row) {
    tryCatch(.resolve_comparisons(row[c("label", "c0", "c1", "formula", "contrast")], sample_metadata)$rows[[1]]$view, error = function(e) NULL)
  }
  view <- read(comparison)
  if (is.null(view)) read(transform(comparison, contrast = NA)) else view
}

# Bind per-cluster DE tables into one long data.frame.
.flatten_de_results <- function(comps, res_list, rows) {
  pieces <- list()
  for (i in seq_along(res_list)) {
    clust_list <- res_list[[i]]
    if (is.null(clust_list) || !length(clust_list)) next
    meta <- data.frame(
      label = comps$label[i],
      formula = comps$formula[i],
      c0 = comps$c0[i],
      c1 = comps$c1[i],
      contrast = comps$contrast[i],
      up_label = rows[[i]]$view$up,
      down_label = rows[[i]]$view$down,
      stringsAsFactors = FALSE
    )
    for (clust_name in names(clust_list)) {
      res <- clust_list[[clust_name]]
      if (is.null(res) || !is.data.frame(res) || !nrow(res)) next
      meta_rep <- meta[rep(1L, nrow(res)), , drop = FALSE]
      row_df <- cbind(meta_rep, cluster = clust_name, res, stringsAsFactors = FALSE)
      pieces[[length(pieces) + 1L]] <- row_df
    }
  }
  if (!length(pieces)) {
    return(data.frame(
      label = character(), formula = character(), c0 = character(), c1 = character(),
      contrast = character(), up_label = character(), down_label = character(), cluster = character(),
      stringsAsFactors = FALSE
    ))
  }
  out <- dplyr::bind_rows(pieces)
  rownames(out) <- NULL
  meta_cols <- .de_comparison_columns
  other_cols <- setdiff(colnames(out), meta_cols)
  out[, c(meta_cols, other_cols), drop = FALSE]
}

# A failed comparison (NA FDR, logFC, or pct) is not a significant DEG.
# Subsetting with NA would keep a blank row.
.logical_na_false <- function(x) {
  x[is.na(x)] <- FALSE
  x
}

# Significant DEGs using the same rules as the numDEGs summary (FDR, |logFC|, pct).
# Two sides: an up gene must be expressed in enough cells of the up side, and a down gene in the down
# side. Up / Down comparisons have only pct.max: enough cells of any one group.
.significant_de_index <- function(df, padj_thres, lfc_thres, min_pct) {
  if (!nrow(df)) return(logical(0))
  base <- .logical_na_false(df$FDR < padj_thres & abs(df$logFC) > lfc_thres)
  expressed <- ifelse(df$logFC > 0, df$pct.1, df$pct.2)
  if ("pct.max" %in% names(df)) {
    one_rule <- is.na(df$pct.1) & is.na(df$pct.2)
    expressed[one_rule] <- df$pct.max[one_rule]
  }
  base & .logical_na_false(expressed > min_pct & df$logFC != 0)
}

.filter_significant_de_results <- function(df, padj_thres, lfc_thres, min_pct) {
  df[.significant_de_index(df, padj_thres, lfc_thres, min_pct), , drop = FALSE]
}

#' Default cross-condition DE thresholds for DEG counting (and ORA gene sets)
#'
#' @param Pseudobulk_mode logical; \code{TRUE} uses lenient pseudobulk defaults,
#'   \code{FALSE} uses stricter Wilcox defaults.
#' @param padj optional adjusted P value threshold; \code{NULL} uses the mode default.
#' @param lfc optional absolute logFC threshold; \code{NULL} uses the mode default.
#' @param min_pct optional minimum expression fraction; \code{NULL} uses the mode default.
#' @return Named list with \code{padj}, \code{lfc}, and \code{min_pct}.
#' @export
crosscondition_de_threshold_defaults <- function(Pseudobulk_mode,
                                                   padj = NULL,
                                                   lfc = NULL,
                                                   min_pct = NULL) {
  if (isTRUE(Pseudobulk_mode)) {
    def_padj <- 0.1
    def_lfc <- 0
    def_min_pct <- 0.1
  } else {
    def_padj <- 0.05
    def_lfc <- 0.25
    def_min_pct <- 0
  }
  list(
    padj = if (is.null(padj)) def_padj else padj,
    lfc = if (is.null(lfc)) def_lfc else lfc,
    min_pct = if (is.null(min_pct)) def_min_pct else min_pct
  )
}

#' Filter cross-condition DE results to significant DEGs
#'
#' Uses the same rules as \code{count_crosscondition_degs()} and
#' \code{de_across_conditions_module()} significant-gene output.
#'
#' @param df data.frame of DE results for one or more genes (harmonized columns).
#' @param padj_thres adjusted P value threshold (strict \code{<}).
#' @param lfc_thres absolute logFC threshold (strict \code{>}).
#' @param min_pct minimum \code{pct.1} (up) or \code{pct.2} (down) threshold (strict \code{>}).
#'   Comparisons without two sides use \code{pct.max}.
#' @return Subset of \code{df} with only significant DEG rows.
#' @export
filter_significant_de_results <- function(df, padj_thres, lfc_thres, min_pct) {
  .filter_significant_de_results(df, padj_thres, lfc_thres, min_pct)
}

#' Count significant DEGs per cluster for a cross-condition comparison
#'
#' @param de_by_cluster Named list of per-cluster DE tables (e.g. from
#'   \code{de_results_by_cluster()}) or a single cluster table.
#' @param padj_thres adjusted P value threshold.
#' @param lfc_thres absolute logFC threshold.
#' @param min_pct minimum expression fraction threshold.
#' @param c0 name of the column for genes with negative LFC: the reference group, or \code{"Down"}.
#' @param c1 name of the column for genes with positive LFC: the test group, or \code{"Up"}.
#' @return Matrix with rownames = cluster names and columns \code{c0}, \code{c1} (counts).
#' @export
count_crosscondition_degs <- function(de_by_cluster,
                                    padj_thres,
                                    lfc_thres,
                                    min_pct,
                                    c0,
                                    c1) {
  if (is.data.frame(de_by_cluster)) {
    de_by_cluster <- list(cluster = de_by_cluster)
  }
  clusters <- names(de_by_cluster)
  out <- matrix(0L, nrow = length(clusters), ncol = 2L,
                dimnames = list(clusters, c(c0, c1)))
  for (cl in clusters) {
    m <- de_by_cluster[[cl]]
    if (is.null(m) || !nrow(m)) next
    sig <- .filter_significant_de_results(m, padj_thres, lfc_thres, min_pct)
    if (!nrow(sig)) next
    out[cl, c0] <- sum(sig$logFC < 0, na.rm = TRUE)
    out[cl, c1] <- sum(sig$logFC > 0, na.rm = TRUE)
  }
  out
}

# Clusters with at least one significant DEG. A single remaining row stays a
# matrix (drop = FALSE); a comparison with none stays a zero-row matrix.
.clusters_with_significant_degs <- function(numdegs) {
  numdegs <- as.matrix(numdegs)
  if (!nrow(numdegs) || ncol(numdegs) < 2L) {
    return(numdegs[integer(0), , drop = FALSE])
  }
  keep <- (numdegs[, 1] > 0) | (numdegs[, 2] > 0)
  keep[is.na(keep)] <- FALSE
  numdegs[keep, , drop = FALSE]
}

# Genes x cells (or samples) for a cross-condition DEG heatmap.
# NULL when there is nothing to draw. Two or more columns are z-scored;
# non-finite scores become 0 and are clipped to [-5, 5]. One column is left
# unscaled, because scale() of a single observation is NaN.
.prepare_deg_heatmap_matrix <- function(mat) {
  if (is.null(mat)) return(NULL)
  mat <- as.matrix(mat)
  storage.mode(mat) <- "double"
  if (!nrow(mat) || !ncol(mat)) return(NULL)
  if (ncol(mat) >= 2L) {
    rn <- rownames(mat)
    cn <- colnames(mat)
    scaled <- t(scale(t(mat)))
    mat <- matrix(
      as.numeric(scaled),
      nrow = nrow(mat),
      ncol = ncol(mat),
      dimnames = list(rn, cn)
    )
    mat[!is.finite(mat)] <- 0
    mat[mat > 5] <- 5
    mat[mat < -5] <- -5
  }
  mat
}

#' Diverging barplot of significant DEG counts per cluster
#'
#' Visualizes output from \code{count_crosscondition_degs()} as a horizontal
#' diverging barplot: clusters on the Y axis, signed DEG counts on the X axis
#' (negative = higher in \code{c0}, positive = higher in \code{c1}).
#'
#' @param numdegs matrix from \code{count_crosscondition_degs()} or a data.frame
#'   with a cluster column and two count columns for \code{c0} and \code{c1}.
#'   Clusters with \code{NA} in both are labeled "not tested".
#' @param c0 name of the group with negative logFC, or \code{"Down"}.
#' @param c1 name of the group with positive logFC, or \code{"Up"}.
#' @param cluster_levels optional character vector for Y-axis cluster order.
#' @param title optional plot title (e.g. comparison label).
#' @return A \code{ggplot} object.
#' @export
plot_crosscondition_deg_barplot <- function(numdegs,
                                            c0,
                                            c1,
                                            cluster_levels = NULL,
                                            title = NULL) {
  if (is.matrix(numdegs)) {
    counts_df <- data.frame(
      Cluster = rownames(numdegs),
      numdegs,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  } else {
    counts_df <- numdegs
  }

  cluster_col <- if ("Cluster" %in% colnames(counts_df)) {
    "Cluster"
  } else if ("cluster" %in% colnames(counts_df)) {
    "cluster"
  } else {
    stop("numdegs must include a Cluster (or cluster) column when passed as a data.frame.")
  }

  c0_col <- if (c0 %in% colnames(counts_df)) {
    c0
  } else {
    grep(paste0("^", c0), colnames(counts_df), value = TRUE)[1]
  }
  c1_col <- if (c1 %in% colnames(counts_df)) {
    c1
  } else {
    grep(paste0("^", c1), colnames(counts_df), value = TRUE)[1]
  }
  if (is.na(c0_col) || is.na(c1_col)) {
    stop("Could not find count columns for c0 and c1 in numdegs.")
  }

  if (is.null(cluster_levels)) {
    cluster_levels <- counts_df[[cluster_col]]
  }

  counts_df[[cluster_col]] <- factor(counts_df[[cluster_col]], levels = cluster_levels)
  counts_df[[c0_col]] <- as.numeric(counts_df[[c0_col]])
  counts_df[[c1_col]] <- as.numeric(counts_df[[c1_col]])
  not_tested <- counts_df[[cluster_col]][is.na(counts_df[[c0_col]]) & is.na(counts_df[[c1_col]])]
  counts_df[[c0_col]][is.na(counts_df[[c0_col]])] <- 0
  counts_df[[c1_col]][is.na(counts_df[[c1_col]])] <- 0

  plot_df <- rbind(
    data.frame(
      Cluster = counts_df[[cluster_col]],
      direction = c0,
      signed_count = -counts_df[[c0_col]],
      stringsAsFactors = FALSE
    ),
    data.frame(
      Cluster = counts_df[[cluster_col]],
      direction = c1,
      signed_count = counts_df[[c1_col]],
      stringsAsFactors = FALSE
    )
  )
  plot_df$direction <- factor(plot_df$direction, levels = c(c0, c1))

  fill_vals <- stats::setNames(
    c("#2166AC", "#B2182B"),
    c(c0, c1)
  )
  groups <- !identical(c(c0, c1), c("Down", "Up"))
  higher <- if (groups) "higher in " else ""

  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = .data$signed_count,
      y = .data$Cluster,
      fill = .data$direction
    )
  ) +
    ggplot2::geom_col(position = "identity", width = 0.75) +
    ggplot2::geom_vline(xintercept = 0, color = "grey30", linewidth = 0.4) +
    ggplot2::geom_text(
      data = data.frame(Cluster = not_tested), ggplot2::aes(x = 0, y = .data$Cluster, label = "  not tested"),
      hjust = 0, size = 3, color = "grey40", inherit.aes = FALSE
    ) +
    ggplot2::scale_x_continuous(
      labels = function(x) abs(x),
      breaks = function(limits) unique(round(pretty(limits))),   # genes are whole numbers
      expand = ggplot2::expansion(mult = c(0.05, 0.05))
    ) +
    ggplot2::expand_limits(x = c(-1, 1)) +   # an axis also when there are no DEGs at all
    ggplot2::scale_y_discrete(limits = rev(cluster_levels)) +
    ggplot2::scale_fill_manual(
      values = fill_vals,
      name = if (groups) "Higher in" else "Direction"
    ) +
    ggplot2::labs(
      title = .wrap_title(title, 60),
      x = "Number of significant DEGs",
      y = NULL,
      caption = .wrap_title(paste0("Left (negative): ", higher, c0, "  |  Right (positive): ", higher, c1), 85)
    ) +
    ggplot2::theme_linedraw() +
    ggplot2::theme(
      legend.position = "bottom",
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )

  p
}

#' Select top up/down cross-condition DEG genes for one cluster
#'
#' @param de_table data.frame of DE results for one cluster.
#' @param n_top maximum genes per direction (default 10).
#' @param padj_thres adjusted P value threshold.
#' @param lfc_thres absolute logFC threshold.
#' @param min_pct minimum expression fraction threshold.
#' @return List with \code{up}, \code{down}, and \code{all} gene symbols (up block first).
#' @export
select_top_crosscondition_deg_genes <- function(de_table,
                                                n_top = 10L,
                                                padj_thres,
                                                lfc_thres,
                                                min_pct) {
  n_top <- as.integer(n_top)[1]
  if (is.null(de_table) || !nrow(de_table)) {
    return(list(up = character(), down = character(), all = character()))
  }
  sig <- .filter_significant_de_results(de_table, padj_thres, lfc_thres, min_pct)
  .select_top_crosscondition_deg_genes_core(sig, n_top)
}

#' Select top up/down DEG genes pooled across clusters for one comparison
#'
#' Significant genes are deduplicated by \code{gene_symbol}, keeping the row with
#' the largest absolute logFC.
#'
#' @param de_by_cluster named list of per-cluster DE tables.
#' @param n_top maximum genes per direction (default 10).
#' @param padj_thres adjusted P value threshold.
#' @param lfc_thres absolute logFC threshold.
#' @param min_pct minimum expression fraction threshold.
#' @return List with \code{up}, \code{down}, and \code{all} gene symbols.
#' @export
select_top_crosscondition_deg_genes_pooled <- function(de_by_cluster,
                                                       n_top = 10L,
                                                       padj_thres,
                                                       lfc_thres,
                                                       min_pct) {
  n_top <- as.integer(n_top)[1]
  if (is.data.frame(de_by_cluster)) {
    de_by_cluster <- list(cluster = de_by_cluster)
  }
  pieces <- lapply(de_by_cluster, function(m) {
    if (is.null(m) || !nrow(m)) {
      return(NULL)
    }
    .filter_significant_de_results(m, padj_thres, lfc_thres, min_pct)
  })
  pieces <- pieces[!vapply(pieces, is.null, logical(1))]
  if (!length(pieces)) {
    return(list(up = character(), down = character(), all = character()))
  }
  sig <- dplyr::bind_rows(pieces)
  if (!nrow(sig)) {
    return(list(up = character(), down = character(), all = character()))
  }
  sig <- sig[order(-abs(sig$logFC), sig$gene_symbol), , drop = FALSE]
  sig <- sig[!duplicated(sig$gene_symbol), , drop = FALSE]
  .select_top_crosscondition_deg_genes_core(sig, n_top)
}

.select_top_crosscondition_deg_genes_core <- function(sig, n_top) {
  if (!nrow(sig)) {
    return(list(up = character(), down = character(), all = character()))
  }

  has_weight <- "weight" %in% colnames(sig)

  up_df <- sig[sig$logFC > 0, , drop = FALSE]
  if (nrow(up_df)) {
    if (has_weight) {
      up_df <- up_df[order(-up_df$logFC, -up_df$weight, up_df$gene_symbol), , drop = FALSE]
    } else {
      up_df <- up_df[order(-up_df$logFC, up_df$gene_symbol), , drop = FALSE]
    }
    up_genes <- head(up_df$gene_symbol, n_top)
  } else {
    up_genes <- character()
  }

  dn_df <- sig[sig$logFC < 0, , drop = FALSE]
  if (nrow(dn_df)) {
    if (has_weight) {
      dn_df <- dn_df[order(dn_df$logFC, dn_df$weight, dn_df$gene_symbol), , drop = FALSE]
    } else {
      dn_df <- dn_df[order(dn_df$logFC, dn_df$gene_symbol), , drop = FALSE]
    }
    dn_genes <- head(dn_df$gene_symbol, n_top)
  } else {
    dn_genes <- character()
  }

  list(up = up_genes, down = dn_genes, all = c(up_genes, dn_genes))
}

#' Seurat DotPlot of top cross-condition DEGs by sample Code
#'
#' @param sobj Seurat object (integrated).
#' @param genes character vector of gene symbols to plot.
#' @param sample_codes sample \code{Code} values to include (typically from the comparison).
#' @param c0 name of the group with negative logFC, or \code{"Down"}.
#' @param c1 name of the group with positive logFC, or \code{"Up"}.
#' @param assay assay name for expression.
#' @param slot assay layer/slot (default \code{"data"}).
#' @param title optional plot title.
#' @param cluster_id optional cluster id (without \code{cluster_} prefix); \code{NULL} uses all cells in the comparison.
#' @param sample_metadata optional metadata with \code{Code} and \code{Condition} for sample ordering.
#' @param samples optional data.frame with the \code{Code} of each sample to show, in
#'   plotting order. Use it when the comparison is not between two groups of
#'   Condition. It replaces \code{sample_codes} and \code{sample_metadata}.
#' @param grouping_variable metadata column that \code{cluster_id} belongs to.
#' @return A \code{ggplot} object, or \code{NULL} if nothing to plot.
#' @export
plot_crosscondition_deg_dotplot <- function(sobj,
                                            genes,
                                            sample_codes = NULL,
                                            c0,
                                            c1,
                                            assay,
                                            slot = "data",
                                            title = NULL,
                                            cluster_id = NULL,
                                            sample_metadata = NULL,
                                            samples = NULL,
                                            grouping_variable = "seurat_clusters") {
  if (is.null(genes) || !length(genes)) {
    return(NULL)
  }
  genes <- unique(as.character(genes))
  genes <- genes[nzchar(genes)]
  if (!length(genes)) {
    return(NULL)
  }

  md <- sobj@meta.data
  cells <- rownames(md)
  if (!is.null(cluster_id)) {
    keep <- md[[grouping_variable]] %in% cluster_id
    cells <- cells[keep]
    md <- md[cells, , drop = FALSE]
  }
  if (!is.null(samples)) sample_codes <- samples$Code
  keep <- if (is.null(samples)) md$Condition %in% c(c0, c1) else rep(TRUE, nrow(md))
  cells <- cells[keep]
  md <- md[cells, , drop = FALSE]
  if (!length(cells)) {
    return(NULL)
  }
  if (!is.null(sample_codes)) {
    keep <- md$Code %in% sample_codes
    cells <- cells[keep]
    md <- md[cells, , drop = FALSE]
  }
  if (!length(cells)) {
    return(NULL)
  }

  if (!is.null(samples)) {
    code_order <- intersect(samples$Code, md$Code)
  } else if (!is.null(sample_metadata)) {
    subpmd <- sample_metadata[sample_metadata$Condition %in% c(c1, c0), , drop = FALSE]
    code_order <- c(
      subpmd$Code[subpmd$Condition == c1],
      subpmd$Code[subpmd$Condition == c0]
    )
    code_order <- code_order[code_order %in% unique(md$Code)]
  } else {
    code_order <- c(
      unique(md$Code[md$Condition == c1]),
      unique(md$Code[md$Condition == c0])
    )
  }

  sub <- sobj[, cells]
  sub$Code <- factor(as.character(sub$Code), levels = code_order)

  if (!(assay %in% Seurat::Assays(sub))) {
    return(NULL)
  }
  genes_in <- genes[genes %in% rownames(sub[[assay]])]
  if (!length(genes_in)) {
    return(NULL)
  }

  dot_args <- list(
    object = sub,
    features = rev(genes_in),
    group.by = "Code",
    assay = assay
  )
  dot_formals <- names(formals(Seurat::DotPlot))
  if ("layer" %in% dot_formals) {
    dot_args$layer <- slot
  } else if ("slot" %in% dot_formals) {
    dot_args$slot <- slot
  }

  p <- do.call(Seurat::DotPlot, dot_args) +
    ggplot2::coord_flip() +
    ggplot2::scale_color_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      name = "Average\nexpression"
    ) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5),
      plot.title.position = "plot",
      plot.caption.position = "plot"
    ) +
    ggplot2::labs(
      title = .wrap_title(title, 50),
      x = "Gene",
      y = "Sample",
      caption = if (identical(c(c0, c1), c("Down", "Up"))) {
        "Top half: positive logFC (Up). Bottom half: negative logFC (Down)."
      } else {
        .wrap_title(paste0("Positive logFC genes higher in ", c1, "; negative logFC higher in ", c0), 75)
      }
    )

  p
}

.de_heatmap_set_gene_rownames <- function(mat, gene_symbol) {
  mat <- as.matrix(mat)
  genes <- as.character(gene_symbol)
  if (length(genes) != nrow(mat)) {
    stop("gene_symbol length must equal nrow(mat).", call. = FALSE)
  }
  rownames(mat) <- make.unique(genes)
  mat
}

#' Count matrix for per-cluster pseudobulk DE heatmaps
#'
#' Extracts sample Code columns from a one-cluster DE table and sets rownames
#' from \code{gene_symbol}. This avoids ComplexHeatmap using leftover
#' flatten-table row indices (e.g. \code{FOS...42052}) as gene labels.
#'
#' @param de_table data.frame of DE results for one cluster. Must include
#'   \code{gene_symbol} and sample count columns named by sample \code{Code}
#'   (after any \code{normcounts_} prefix has been stripped).
#' @param sample_codes character vector of sample Codes to include; column
#'   order of the returned matrix. Codes missing from \code{de_table} are dropped.
#' @return numeric matrix with rownames = gene symbols (made unique if needed).
#' @export
de_pseudobulk_heatmap_matrix <- function(de_table, sample_codes) {
  if (is.null(de_table) || !is.data.frame(de_table) || !nrow(de_table)) {
    stop("de_table must be a data.frame with at least one row.", call. = FALSE)
  }
  if (!("gene_symbol" %in% colnames(de_table))) {
    stop("de_table must include a gene_symbol column.", call. = FALSE)
  }
  sample_codes <- as.character(sample_codes)
  sample_codes <- sample_codes[sample_codes %in% colnames(de_table)]
  if (!length(sample_codes)) {
    stop("None of sample_codes match columns in de_table.", call. = FALSE)
  }
  mat <- as.matrix(de_table[, sample_codes, drop = FALSE])
  storage.mode(mat) <- "numeric"
  .de_heatmap_set_gene_rownames(mat, de_table$gene_symbol)
}

# TRUE when the formula has a covariate, an interaction, or a random effect.
.design_heatmap_is_complex <- function(formula) {
  f <- .parse_comp_formula(formula)
  .formula_has_random_effect(f) || !.is_simple_condition_design(f)
}

.design_heatmap_sort_vars <- function(formula) {
  f <- .parse_comp_formula(formula)
  re <- .formula_random_effect_vars(f)
  fixed <- all.vars(.fixed_effects_formula(f))
  unique(c(re, fixed))
}

# Normalized counts. The raw ones follow the number of cells of a sample, whatever the gene does.
.design_heatmap_count_col <- function(colnames_de, code) {
  pref <- paste0("normcounts_", code)
  if (pref %in% colnames_de) return(pref)
  if (code %in% colnames_de) return(code)
  NA_character_
}

.design_heatmap_axis_labels <- function(codes, md, ann_vars, max_len = 18L) {
  codes <- as.character(codes)
  if (!length(codes) || all(nchar(codes) <= max_len)) return(codes)
  labels <- sub("_.*$", "", codes)
  empty <- !nzchar(labels)
  labels[empty] <- codes[empty]
  for (v in ann_vars) {
    if (!any(duplicated(labels))) break
    if (!v %in% colnames(md)) next
    vals <- as.character(md[[v]])
    dups <- unique(labels[duplicated(labels) | duplicated(labels, fromLast = TRUE)])
    for (d in dups) {
      idx <- which(labels == d)
      if (length(unique(vals[idx])) > 1L) {
        labels[idx] <- paste0(labels[idx], "-", vals[idx])
      }
    }
  }
  still <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
  if (!any(still)) return(labels)
  for (d in unique(labels[still])) {
    idx <- which(labels == d)
    rest <- substring(codes[idx], nchar(d) + 2L)
    rest <- sub(paste0("^", d, "-?"), "", rest)
    rest[!nzchar(rest)] <- codes[idx][!nzchar(rest)]
    n <- 1L
    cand <- paste0(d, "-", substring(rest, 1L, n))
    while (any(duplicated(cand)) && n < max(nchar(rest), 1L)) {
      n <- n + 1L
      cand <- paste0(d, "-", substring(rest, 1L, n))
    }
    labels[idx] <- cand
  }
  labels
}

.design_heatmap_order_samples <- function(sample_metadata, formula, colnames_de) {
  if (!"Code" %in% colnames(sample_metadata)) {
    stop("sample_metadata must include Code.", call. = FALSE)
  }
  md <- .set_metadata_levels(sample_metadata, .formula_random_effect_vars(.parse_comp_formula(formula)))
  md$.row_id <- seq_len(nrow(md))
  count_col <- vapply(md$Code, .design_heatmap_count_col, character(1), colnames_de = colnames_de)
  names(count_col) <- md$Code
  keep <- !is.na(count_col)
  md <- md[keep, , drop = FALSE]
  count_col <- count_col[keep]
  if (!nrow(md)) return(NULL)
  sort_vars <- .design_heatmap_sort_vars(formula)
  sort_vars <- sort_vars[sort_vars %in% colnames(md)]
  if (length(sort_vars)) {
    ord <- do.call(order, c(lapply(sort_vars, function(v) md[[v]]), list(md$.row_id)))
    md <- md[ord, , drop = FALSE]
    count_col <- count_col[match(md$Code, names(count_col))]
  }
  md$.count_col <- unname(count_col)
  md
}

.design_heatmap_order_genes <- function(de_rows) {
  if (!"PValue" %in% colnames(de_rows)) de_rows$PValue <- NA_real_
  pos <- de_rows[de_rows$logFC > 0, , drop = FALSE]
  neg <- de_rows[de_rows$logFC < 0, , drop = FALSE]
  if (nrow(pos)) pos <- pos[order(-pos$logFC, pos$PValue, pos$gene_symbol), , drop = FALSE]
  if (nrow(neg)) neg <- neg[order(neg$logFC, neg$PValue, neg$gene_symbol), , drop = FALSE]
  rbind(pos, neg)
}

.design_heatmap_top_genes <- function(de_rows, n_per_sign = 25L) {
  if (!"PValue" %in% colnames(de_rows)) de_rows$PValue <- NA_real_
  pieces <- lapply(c(1, -1), function(sgn) {
    sub <- de_rows[sign(de_rows$logFC) == sgn, , drop = FALSE]
    if (!nrow(sub)) return(NULL)
    sub <- sub[order(sub$PValue, -abs(sub$logFC), sub$gene_symbol), , drop = FALSE]
    utils::head(sub, n_per_sign)
  })
  pieces <- pieces[!vapply(pieces, is.null, logical(1))]
  if (!length(pieces)) return(de_rows[0, , drop = FALSE])
  do.call(rbind, pieces)
}

.design_heatmap_scale <- function(de_rows, count_cols) {
  mat <- as.matrix(de_rows[, count_cols, drop = FALSE])
  storage.mode(mat) <- "numeric"
  mat <- log1p(mat)
  mat <- t(scale(t(mat)))
  mat[!is.finite(mat)] <- 0
  mat[mat > 5] <- 5
  mat[mat < -5] <- -5
  .de_heatmap_set_gene_rownames(mat, de_rows$gene_symbol)
}

.design_heatmap_draw <- function(de_rows, md, ann_vars, title_lines, show_names, colors) {
  mat <- .design_heatmap_scale(de_rows, md$.count_col)
  labels <- .design_heatmap_axis_labels(md$Code, md, ann_vars)
  colnames(mat) <- labels
  ann_df <- as.data.frame(md[, ann_vars, drop = FALSE], stringsAsFactors = FALSE)
  rownames(ann_df) <- labels
  ha <- ComplexHeatmap::HeatmapAnnotation(
    df = ann_df,
    col = .annotation_colors(colors, md, ann_vars),
    annotation_name_side = "left",
    annotation_name_gp = grid::gpar(fontsize = 9),
    show_legend = TRUE
  )
  sgn <- sign(de_rows$logFC)
  row_split <- factor(sgn, levels = intersect(c(1, -1), unique(sgn)))
  lfc <- de_rows$logFC
  lfc_lim <- max(abs(lfc), na.rm = TRUE)
  if (!is.finite(lfc_lim) || lfc_lim == 0) lfc_lim <- 1
  lfc_col <- circlize::colorRamp2(
    c(-lfc_lim, 0, lfc_lim),
    c("#2166AC", "white", "#B2182B")
  )
  row_ha <- ComplexHeatmap::rowAnnotation(
    logFC = lfc,
    col = list(logFC = lfc_col),
    annotation_name_side = "bottom",
    annotation_name_gp = grid::gpar(fontsize = 9),
    show_legend = TRUE,
    annotation_legend_param = list(logFC = list(title = "logFC"))
  )
  ComplexHeatmap::Heatmap(
    mat,
    name = "Scaled\nPseudobulk\nValues",
    col = circlize::colorRamp2(c(-5, 0, 5), c("#2166AC", "white", "#B2182B")),
    cluster_columns = FALSE,
    cluster_rows = FALSE,
    cluster_column_slices = FALSE,
    cluster_row_slices = FALSE,
    show_column_names = TRUE,
    column_names_side = "bottom",
    column_names_rot = 90,
    column_names_max_height = grid::unit(20, "cm"),
    column_names_gp = grid::gpar(fontsize = 8),
    show_row_names = isTRUE(show_names),
    row_names_gp = grid::gpar(fontsize = 7),
    row_split = row_split,
    row_title = NULL,
    left_annotation = row_ha,
    top_annotation = ha,
    border = TRUE,
    border_gp = grid::gpar(col = "black", lwd = 1),
    column_title = .wrap_title(title_lines, 55),
    column_title_gp = grid::gpar(fontsize = 11, fontface = "bold"),
    heatmap_legend_param = list(
      title_gp = grid::gpar(fontsize = 9),
      labels_gp = grid::gpar(fontsize = 8)
    )
  )
}

#' Per-sample heatmaps of significant DEGs annotated by the model formula
#'
#' Draw one column per sample and annotate the columns with the formula
#' variables. A plain \code{~ Condition} formula annotates and orders samples
#' by Condition. When more than 50 significant genes are present, \code{top}
#' is a second heatmap of up to 25 genes in each logFC direction, chosen by
#' the smallest P value.
#'
#' @param de_table Significant DE rows for one cluster. Must include
#'   \code{gene_symbol}, \code{logFC}, and \code{normcounts_} columns named by
#'   sample \code{Code}, as in the CSV files of the DE results. The heatmaps show
#'   them as \code{log1p()}, scaled for each gene.
#' @param sample_metadata Sample table with \code{Code} and the formula
#'   variables. Samples follow the factor levels, or first appearance when a
#'   column is text, and then the row order.
#' @param formula Formula string for this comparison.
#' @param contrast Contrast string printed in the title. May be blank.
#' @param label Comparison label printed in the title.
#' @param cluster Cluster name printed in the title.
#' @param colors Optional colors from the main run, one named set per column of
#'   \code{sample_metadata}. By default they are made from \code{sample_metadata}.
#' @return A list with \code{all} (a Heatmap) and \code{top} (a Heatmap, or
#'   \code{NULL} when there are 50 or fewer genes). \code{NULL} when no sample
#'   count columns match.
#' @export
plot_crosscondition_design_heatmaps <- function(de_table,
                                                sample_metadata,
                                                formula,
                                                contrast = "",
                                                label = "",
                                                cluster = "",
                                                colors = NULL) {
  if (is.null(de_table) || !is.data.frame(de_table) || !nrow(de_table)) return(NULL)
  needed <- c("gene_symbol", "logFC")
  if (!all(needed %in% colnames(de_table))) {
    stop("de_table must include gene_symbol and logFC.", call. = FALSE)
  }
  md <- .design_heatmap_order_samples(sample_metadata, formula, colnames(de_table))
  if (is.null(md) || !nrow(md)) return(NULL)
  ann_vars <- .annotation_columns(formula, md)
  if (is.null(colors)) colors <- .metadata_colors(.set_metadata_levels(sample_metadata))

  contrast <- as.character(contrast)[1]
  if (is.na(contrast) || !nzchar(contrast)) contrast <- "(not set)"
  title <- c(
    paste0(label, " | ", cluster),
    paste0("formula: ", as.character(formula)[1]),
    paste0("contrast: ", contrast)
  )
  all_rows <- .design_heatmap_order_genes(de_table)
  if (!nrow(all_rows)) return(NULL)
  show_all_names <- nrow(all_rows) <= 50L
  all_title <- c(
    title,
    if (show_all_names) {
      "all significant DEGs"
    } else {
      "all significant DEGs (gene names hidden; n > 50)"
    }
  )
  ht_all <- .design_heatmap_draw(all_rows, md, ann_vars, all_title, show_all_names, colors)
  ht_top <- NULL
  if (nrow(all_rows) > 50L) {
    top_rows <- .design_heatmap_order_genes(.design_heatmap_top_genes(all_rows, 25L))
    if (nrow(top_rows)) {
      ht_top <- .design_heatmap_draw(
        top_rows, md, ann_vars,
        c(title, "top 25 per logFC sign by lowest PValue"),
        TRUE,
        colors
      )
    }
  }
  list(all = ht_all, top = ht_top)
}

# Safe filename stem encoding run parameters.
.de_output_basename <- function(DE_test, grouping_variable, assay, slot, pseudobulk_mode) {
  mode_chr <- if (isTRUE(pseudobulk_mode)) "pseudobulk" else "singlecell"
  sanitize <- function(x) gsub("[^A-Za-z0-9._-]+", "_", as.character(x))
  paste(
    "crosscondition_DE",
    mode_chr,
    paste0("test_", sanitize(DE_test)),
    paste0("grp_", sanitize(grouping_variable)),
    paste0("assay_", sanitize(assay)),
    paste0("layer_", sanitize(slot)),
    sep = "_"
  )
}

.de_thresholds_suffix <- function(padj_thres, lfc_thres, min_pct) {
  sanitize <- function(x) gsub("[^A-Za-z0-9._-]+", "_", as.character(x))
  paste0(
    "_padj", sanitize(padj_thres),
    "_lfc", sanitize(lfc_thres),
    "_minpct", sanitize(min_pct)
  )
}

# Per-comparison x cluster DEG counts (significant genes only).
# A cluster that was not tested has no numbers, and the reason in the last column.
.write_numdegs_summary <- function(de_sig, comps, groupinglev_nicelabs, filepath, rows, untested) {
  rows <- lapply(seq_len(nrow(comps)), function(i) {
    lab <- comps$label[i]
    c0 <- comps$c0[i]
    c1 <- comps$c1[i]
    sub <- de_sig[de_sig$label == lab, , drop = FALSE]
    lapply(groupinglev_nicelabs, function(cl) {
      m <- sub[sub$cluster == cl, , drop = FALSE]
      why <- untested$reason[untested$label == lab & untested$cluster == cl]
      data.frame(
        label = lab,
        cluster = cl,
        c0 = c0,
        c1 = c1,
        down_label = rows[[i]]$view$down,
        up_label = rows[[i]]$view$up,
        n_down = if (length(why)) NA_integer_ else sum(m$logFC < 0, na.rm = TRUE),
        n_up = if (length(why)) NA_integer_ else sum(m$logFC > 0, na.rm = TRUE),
        not_tested = if (length(why)) why[1] else "",
        stringsAsFactors = FALSE
      )
    })
  })
  numdegs_all <- dplyr::bind_rows(unlist(rows, recursive = FALSE))
  data.table::fwrite(numdegs_all, filepath, na = "NA")   # with quotes where a reason has a comma
  invisible(numdegs_all)
}

#' Differential expression analysis across conditions for integrated Seurat objects
#'
#' This is a modular component of the scDAPP scRNAseq pipeline. Perform DE analysis across conditions. Supports A vs B vs C pairwise (multiple conditions) comparisons. Options for Pseudobulk DE via EdgeR - LRT, DREAM (paired / mixed models), or old-school scRNAseq DE via wilcoxon test.
#'
#' @param sobjint integrated Seurat object. metadata needs two special columns: one called "Condition" that contains the A vs B conditions, and a second that matches the  `grouping_variable` parameter of this function.
#' @param sample_metadata data.frame with three columns called Sample, Condition, Code.
#' @param comps data.frame with one comparison per row. Each row has \code{c0}
#'   (reference) and \code{c1} (test), or a \code{contrast} written with group
#'   names, such as \code{Treatment - Control}. A positive log2FC means higher in
#'   \code{c1}, or on the + side of the contrast. Optional: \code{formula}
#'   (default \code{~ Condition}) and \code{label}, which names the outputs. For
#'   paired pseudobulk DE with \code{DE_test = "Dream"}, include an intercept
#'   random effect such as \code{~ Condition + (1|Patient)}. See
#'   \code{preflight_comparisons()}.
#' @param grouping_variable string, column name of identity in Seurat object meta.data to stratify DE by. For example, clusters or celltype. Will perform A vs B DE in each of these groupings. Default is "seurat_clusters". It is not mandatory, but will use factor level ordering of this variable in the meta.data to control analysis order, and if not will sort by alphanumeric order (cluster 1, then 2, cluster A, then B, etc)
#' @param Pseudobulk_mode T/F. Sets the cross-conditional analysis mode. TRUE uses pseudobulk EdgeR for DE testing and propeller for compositional analysis. FALSE uses single-cell wilcox test within Seurat for DE testing and 2-prop Z test within the `prop.test()` function for compositional analysis.
#' @param DE_test a string, default is 'EdgeR-LRT' when Pseudobulk_mode is set to True, or 'wilcox' when Pseudobulk_mode is False. Can be "EdgeR-LRT", "EdgeR-QLF", "DESeq2", or "Dream" for pseudobulk (Dream requires \code{variancePartition} and a \code{(1|var)} term in \code{comps$formula}), or any of the tests supported by the "test.use" argument in the FindMarkers function in Seurat; see `?Seurat::FindMarkers` for more. Note the Seurat "roc" test is not included, and some additional packages like DESeq2 may require installation.
#' @param outdir_int optional path to save CSVs under
#'   \code{differentialexpression_crosscondition/}. Writes
#'   natural method output column names to \code{{params}_all.csv},
#'   \code{{params}_{thresholds}_significant.csv}, and
#'   \code{{params}_numDEGs_summary.csv} where \code{params} encodes
#'   \code{DE_test}, pseudobulk mode, \code{grouping_variable}, \code{assay}, and
#'   \code{slot} (layer). The returned data.frame is harmonized to edgeR-style
#'   column names for downstream code.
#' @param assay string, name of Seurat assay to use, default is DefaultAssay(sobjint)
#' @param slot string, name of Seurat assay slot to use, default is 'data'
#' @param cluster_prefix T/F, whether to append prefix "cluster_" to grouping_variable levels, useful if grouping_variable is a cluster. Rather than saving results with names such as "1", "2", "3", will save as "cluster_1", and so on.
#' @param crossconditionDE_padj_thres numeric; adjusted P value maximum threshold for calling DEGs (counting and ORA). If missing, 0.1 when \code{Pseudobulk_mode} is \code{TRUE}, 0.05 when \code{FALSE}.
#' @param crossconditionDE_lfc_thres numeric; absolute logFC minimum for calling DEGs. If missing, 0 when pseudobulk, 0.25 when Wilcox.
#' @param crossconditionDE_min.pct numeric; minimum \code{pct.1} (up) or \code{pct.2} (down) to count as a DEG. If missing, 0.1 when pseudobulk, 0 when Wilcox. See \code{crosscondition_de_threshold_defaults()}.
#' @param workernum integer; parallel workers for Dream (\code{BiocParallel}); default 1.
#' @param crossconditionDE_min.cells integer, for pseudobulk only; a sample is used in a cluster if it has at
#'   least this many cells there. Default 10. With 1, every sample with cells is used.
#' @param write_separate_tables T/F, default \code{TRUE}: also write one table per comparison and cluster (\code{<label>/<cluster>.csv}) and the numbers of DEGs per comparison (\code{<label>_numDEGs_summary.csv}), with the file names and columns of scDAPP v1.3.1. The joined table, which is always written, has all of it. The separate files are kept for scripts made for v1.3.1. Most users can set this to \code{FALSE}.
#'
#' @return A single harmonized data.frame with one row per gene x cluster x comparison. Metadata
#'   columns: \code{label}, \code{formula}, \code{c0}, \code{c1}, \code{contrast},
#'   \code{up_label} and \code{down_label} (what a positive and a negative
#'   \code{logFC} are called), \code{cluster}; then DE statistics (\code{gene_symbol},
#'   \code{logFC}, \code{PValue}, \code{FDR}, \code{pct.1}, \code{pct.2},
#'   \code{pct.diff}, \code{pct.max}, \code{weight}).
#'   \code{pct.1} and \code{pct.2} are blank when a comparison does not have two
#'   sides, such as an interaction; \code{pct.max} is then the highest share of
#'   expressing cells in any one group. \code{weight} is \eqn{-\log_{10}(p) \times \mathrm{sign}(log2FC)}.
#'
#'   \code{attr(x, "untested")} lists the clusters without results (\code{label},
#'   \code{cluster}, \code{reason}). In pseudobulk mode, \code{attr(x, "counts")}
#'   has the \code{rawcounts} and \code{normcounts} of the samples, once per
#'   cluster. The CSV has them as columns.
#' @export
#'
#' @examples
#' \dontrun{
#' de_results <- de_across_conditions_module(
#'  sobjint = sobjint,
#'  sample_metadata = sample_metadata,
#'  comps = comps,
#'  outdir_int = outdir_int,
#'  grouping_variable = 'seurat_clusters',
#'  Pseudobulk_mode = T
#'  )
#' }
de_across_conditions_module <- function(sobjint,
                                        sample_metadata,
                                        comps,
                                        grouping_variable,
                                        Pseudobulk_mode,
                                        DE_test,
                                        outdir_int,
                                        assay,
                                        slot,
                                        cluster_prefix,
                                        crossconditionDE_padj_thres,
                                        crossconditionDE_lfc_thres,
                                        crossconditionDE_min.pct,
                                        workernum = 1L,
                                        crossconditionDE_min.cells = 10L,
                                        write_separate_tables = TRUE
                                        
){
  
  # ---------------------------------------------------------------------------
  # Argument defaults
  # ---------------------------------------------------------------------------
  if( missing(sobjint)) { stop('Provide Seurat object') }
  if( missing(grouping_variable)) { grouping_variable <- 'seurat_clusters' }
  # if( missing(min.pct)) { stop(min.pct <- 0.1) } # for GSEA, don't do this
  
  if(missing(assay)){assay <- Seurat::DefaultAssay(sobjint)}
  if(missing(slot)){slot <- 'data'}
  if(missing(cluster_prefix)){cluster_prefix <- NULL}
  
  th <- crosscondition_de_threshold_defaults(
    Pseudobulk_mode,
    padj = if (missing(crossconditionDE_padj_thres)) NULL else crossconditionDE_padj_thres,
    lfc = if (missing(crossconditionDE_lfc_thres)) NULL else crossconditionDE_lfc_thres,
    min_pct = if (missing(crossconditionDE_min.pct)) NULL else crossconditionDE_min.pct
  )
  crossconditionDE_padj_thres <- th$padj
  crossconditionDE_lfc_thres <- th$lfc
  crossconditionDE_min.pct <- th$min_pct
  
  if(missing(DE_test)){
    if(Pseudobulk_mode == T){DE_test = 'EdgeR-LRT'}
    if(Pseudobulk_mode == F){DE_test = 'wilcox'}
  }
  .check_de_test_and_packages(DE_test, Pseudobulk_mode)
  if (missing(workernum) || is.null(workernum)) workernum <- 1L
  workernum <- as.integer(workernum)[1]
  if (is.na(workernum) || workernum < 1L) workernum <- 1L
  
  # What each row compares, and which samples and directions belong to it
  resolved <- .resolve_comparisons(comps, sample_metadata, isTRUE(Pseudobulk_mode))
  comps <- resolved$comps
  sample_metadata <- resolved$sample_metadata
  if (isTRUE(Pseudobulk_mode)) .validate_comps_de_formulas(comps, DE_test)
  
  # ---------------------------------------------------------------------------
  # Grouping variable (clusters / cell types to stratify DE)
  # ---------------------------------------------------------------------------
  groupingvec <- sobjint@meta.data[,grouping_variable]
  if(!is.factor(groupingvec)){
    message('The groups in ', grouping_variable, ' are in alphanumeric order, because it is not a factor.')
    
    groupinglevs <- unique(groupingvec)
    groupinglevs <- stringr::str_sort(groupinglevs, numeric=T)
    groupingvec <- factor(groupingvec, levels = groupinglevs)
    
  }
  
  
  #get the actual clusters (grouping levels)
  groupinglevs <- levels( groupingvec )
  
  #remove empty levels
  groupinglevs <- groupinglevs[groupinglevs %in% groupingvec]
  
  # for later, if they are clusters, we want better labels than just numerics
  # try to check if they are clusters; max str len will probably be 3 (in huge datasets...)
  if( is.null(cluster_prefix) ) {
    
    if( max(stringr::str_length(groupinglevs)) <= 3 ){cluster_prefix <- T} else{cluster_prefix = F}
    
  }
  
  if(cluster_prefix==T){
    groupinglev_nicelabs <- paste0('cluster_', groupinglevs)
  } else{groupinglev_nicelabs <- groupinglevs}
  
  
  names(groupinglev_nicelabs) <- groupinglevs
  tested <- if (isTRUE(Pseudobulk_mode)) {
    .test_all_pseudobulk(
      sobjint, resolved, groupingvec, groupinglevs, DE_test, assay, slot,
      padj_thres = crossconditionDE_padj_thres, min_cells = crossconditionDE_min.cells, workernum = workernum
    )
  } else {
    .test_all_single_cell(sobjint, resolved, groupingvec, groupinglevs, DE_test, assay, slot)
  }
  tested$untested$cluster <- unname(groupinglev_nicelabs[tested$untested$cluster])
  names(tested$counts) <- unname(groupinglev_nicelabs[names(tested$counts)])
  tested$results <- lapply(tested$results, function(by_cluster) {
    stats::setNames(by_cluster, unname(groupinglev_nicelabs[names(by_cluster)]))
  })
  .warn_untested(tested$untested)

  # ---------------------------------------------------------------------------
  # The same column names for every test, as edgeR has them
  # ---------------------------------------------------------------------------
  harmonize <- if (!isTRUE(Pseudobulk_mode)) {
    function(res) {
      res <- res[, c("gene_symbol", "avg_log2FC", "p_val", "p_val_adj", "pct.1", "pct.2", "pct.diff", "pct.max", "weight")]
      colnames(res)[2:4] <- c("logFC", "PValue", "qvalue_bonferroni")
      res$FDR <- p.adjust(res$PValue, method = 'fdr')
      res
    }
  } else if (identical(DE_test, 'DESeq2')) {
    function(res) {
      res <- res[, c("gene_symbol", "log2FoldChange", "pvalue", "padj", "pct.1", "pct.2", "pct.diff", "pct.max", "weight")]
      # FDR is DESeq2's own adjusted p-value, as in the CSV
      colnames(res)[2:4] <- c("logFC", "PValue", "FDR")
      res
    }
  } else {
    identity
  }
  de_results <- .flatten_de_results(comps, lapply(tested$results, lapply, harmonize), resolved$rows)

  # ---------------------------------------------------------------------------
  # Optional file output (skipped when outdir_int is missing)
  # ---------------------------------------------------------------------------
  save_results <- !missing(outdir_int) && !is.null(outdir_int) && nzchar(as.character(outdir_int)[1])
  if (save_results) {
    out_dir <- file.path(outdir_int, "differentialexpression_crosscondition")
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    file_stem <- .de_output_basename(
      DE_test = DE_test,
      grouping_variable = grouping_variable,
      assay = assay,
      slot = slot,
      pseudobulk_mode = Pseudobulk_mode
    )
    significant <- .significant_de_index(
      de_results, crossconditionDE_padj_thres, crossconditionDE_lfc_thres, crossconditionDE_min.pct
    )
    .write_de_tables(
      tested$results, tested$counts, comps, resolved$rows, significant,
      all_file = file.path(out_dir, paste0(file_stem, "_all.csv")),
      significant_file = file.path(out_dir, paste0(
        file_stem,
        .de_thresholds_suffix(crossconditionDE_padj_thres, crossconditionDE_lfc_thres, crossconditionDE_min.pct),
        "_significant.csv"
      ))
    )
    numdegs <- .write_numdegs_summary(
      de_results[significant, , drop = FALSE],
      comps,
      groupinglev_nicelabs,
      file.path(out_dir, paste0(file_stem, "_numDEGs_summary.csv")),
      resolved$rows,
      tested$untested
    )
    if (isTRUE(write_separate_tables)) {
      .write_separate_de_tables(tested$results, tested$counts, resolved$rows, numdegs, out_dir)
    }
  }

  attr(de_results, "untested") <- tested$untested
  attr(de_results, "counts") <- tested$counts
  de_results
}

# The reasons why clusters have no results, one warning per comparison and reason.
.warn_untested <- function(untested) {
  for (lab in unique(untested$label)) {
    one <- untested[untested$label == lab, , drop = FALSE]
    for (reason in unique(one$reason)) {
      .warn("'", lab, "' has no results for ", paste(one$cluster[one$reason == reason], collapse = ", "), ": ", reason, ".")
    }
  }
}

.untested_rows <- function(label, reasons) {
  data.frame(label = rep(label, length(reasons)), cluster = as.character(names(reasons)), reason = unname(reasons), stringsAsFactors = FALSE)
}

# All comparisons in all clusters, with counts summed per sample. Returns
#   results: for each comparison, the table of each tested cluster
#   counts: for each cluster, the raw and normalized counts of the samples that were tested. They are the
#     same for every comparison.
#   untested: label, cluster and reason
.test_all_pseudobulk <- function(sobjint, resolved, clusters, cluster_levels, DE_test, assay, slot, padj_thres, min_cells, workernum) {
  comps <- resolved$comps
  samples <- as.character(resolved$sample_metadata$Code)
  sums <- .sum_by_sample(
    Seurat::GetAssayData(sobjint, assay = assay, layer = slot), as.character(sobjint$Code), as.character(clusters),
    samples, cluster_levels
  )
  cores <- NULL
  if (identical(DE_test, "Dream")) {
    cores <- .dream_bpparam(workernum)
    BiocParallel::bpstart(cores)
    on.exit(BiocParallel::bpstop(cores))
  }

  results <- vector("list", nrow(comps))
  names(results) <- comps$label
  untested <- list()
  counts <- list()
  few_cells <- if (min_cells > 1) paste0(" with at least ", min_cells, " cells") else ""

  # Comparisons with the same formula share the fit. Each is then tested with its own contrast.
  for (row_idx in split(seq_len(nrow(comps)), comps$formula)) {
    rows <- resolved$rows[row_idx]
    fits <- lapply(cluster_levels, function(clust) {
      message(clust)
      gem <- round(sums[[clust]]$counts)
      gem <- gem[, sums[[clust]]$n_cells >= max(1, min_cells), drop = FALSE]
      gem <- gem[rowSums(gem) > 3, , drop = FALSE]      # low-expression genes
      gem <- gem[, colSums(gem) > 10, drop = FALSE]     # empty pseudobulk samples
      coldata <- resolved$sample_metadata[match(colnames(gem), samples), , drop = FALSE]
      rownames(coldata) <- coldata$Code
      fitted <- if (!ncol(gem) || !nrow(gem)) {
        "no counts"
      } else {
        tryCatch(.fit_pseudobulk(gem, coldata, rows, DE_test, cores, length(samples)), error = conditionMessage)
      }
      list(samples = colnames(gem), fitted = fitted)
    })
    names(fits) <- cluster_levels

    for (j in seq_along(rows)) {
      row <- rows[[j]]
      message('\n', row$label)
      reasons <- character()
      by_cluster <- list()
      for (clust in cluster_levels) {
        fitted <- fits[[clust]]$fitted
        few <- .groups_without_replicates(row$view, fits[[clust]]$samples)
        tab <- if (length(few)) {
          paste0("fewer than two samples in ", paste(few, collapse = ", "), few_cells)
        } else if (is.character(fitted)) {
          fitted
        } else if (is.null(fitted$weights[[j]])) {
          "its samples cannot give this comparison"
        } else {
          tryCatch({
            res <- .test_pseudobulk(fitted, j, padj_thres)
            pct <- .pct_by_group(sums[[clust]], row$view, rownames(fitted$raw))
            res <- cbind(res, pct[match(res$gene_symbol, pct$gene), -1, drop = FALSE])
            if (fitted$type == "deseq2") {
              .add_pseudobulk_gene_weights(res, "log2FoldChange", "pvalue")
            } else {
              .add_pseudobulk_gene_weights(res, "logFC", "PValue")
            }
          }, error = conditionMessage)
        }
        if (is.character(tab)) {
          reasons[clust] <- sub("[.]$", "", tab)
        } else {
          by_cluster[[clust]] <- tab
          counts[[clust]] <- list(normcounts = fitted$normalized, rawcounts = fitted$raw)
        }
      }
      results[[row_idx[j]]] <- by_cluster
      untested[[row_idx[j]]] <- .untested_rows(row$label, reasons)
    }
  }
  list(results = results, counts = counts, untested = dplyr::bind_rows(untested))
}

# All comparisons in all clusters, cell against cell, with Seurat::FindMarkers(). Two groups only.
# Returns the same as .test_all_pseudobulk(), without counts.
.test_all_single_cell <- function(sobjint, resolved, clusters, cluster_levels, DE_test, assay, slot, min_cells = 5L) {
  # SCT was fitted per sample. Its counts must be brought to one depth, once and with all cells.
  sct <- inherits(sobjint[[assay]], "SCTAssay")
  if (sct && length(levels(sobjint[[assay]])) > 1L) {
    sobjint <- Seurat::PrepSCTFindMarkers(sobjint, assay = assay, verbose = FALSE)
  }
  results <- list()
  untested <- list()
  for (row in resolved$rows) {
    c1 <- row$view$up
    c0 <- row$view$down
    message('\n', row$label)
    reasons <- character()
    by_cluster <- list()
    for (clust in cluster_levels) {
      message(clust)
      cells <- which(clusters == clust & sobjint$Condition %in% c(c0, c1))
      n <- table(factor(as.character(sobjint$Condition)[cells], levels = c(c0, c1)))
      few <- names(n)[n < min_cells]
      tab <- if (length(few)) {
        paste0("fewer than ", min_cells, " cells in ", paste(few, collapse = ", "))
      } else {
        tryCatch({
          sub <- sobjint[, cells]
          find <- function(...) {
            Seurat::FindMarkers(
              sub, logfc.threshold = 0, min.pct = 0, ident.1 = c1, ident.2 = c0,
              assay = assay, slot = slot, group.by = "Condition", test.use = DE_test, ...
            )
          }
          # With SCT, the depth was corrected above. A part of the object cannot do it again.
          res <- if (sct) find(recorrect_umi = FALSE) else find()
          res <- cbind(gene_symbol = rownames(res), res)
          rownames(res) <- NULL
          res$pct.diff <- res$pct.1 - res$pct.2
          res$pct.max <- pmax(res$pct.1, res$pct.2)
          .add_pseudobulk_gene_weights(res, "avg_log2FC", "p_val")
        }, error = conditionMessage)
      }
      if (is.character(tab)) reasons[clust] <- sub("[.]$", "", tab) else by_cluster[[clust]] <- tab
    }
    results[[row$label]] <- by_cluster
    untested[[row$label]] <- .untested_rows(row$label, reasons)
  }
  list(results = results, counts = list(), untested = dplyr::bind_rows(untested))
}

# The result tables with the test's own column names, one cluster at a time. The counts of the samples are
# added here: repeated for every comparison, they can take many GB in memory.
# significant: for the rows in this order.
.write_de_tables <- function(results, counts, comps, rows, significant, all_file, significant_file) {
  samples <- unique(unlist(lapply(counts, function(x) colnames(x$rawcounts))))
  done <- 0L
  append <- FALSE
  for (i in seq_along(results)) {
    for (clust in names(results[[i]])) {
      res <- results[[i]][[clust]]
      out <- cbind(
        label = comps$label[i], formula = comps$formula[i], c0 = comps$c0[i], c1 = comps$c1[i],
        contrast = comps$contrast[i], up_label = rows[[i]]$view$up, down_label = rows[[i]]$view$down,
        cluster = clust, res
      )
      for (kind in names(counts[[clust]])) {
        x <- counts[[clust]][[kind]]
        x <- x[match(res$gene_symbol, rownames(x)), match(samples, colnames(x)), drop = FALSE]
        colnames(x) <- paste0(kind, "_", samples)
        out <- cbind(out, x)
      }
      keep <- significant[done + seq_len(nrow(res))]
      done <- done + nrow(res)
      data.table::fwrite(out, all_file, append = append, quote = FALSE, na = "NA")
      data.table::fwrite(out[keep, , drop = FALSE], significant_file, append = append, quote = FALSE, na = "NA")
      append <- TRUE
    }
  }
  if (!append) for (f in c(all_file, significant_file)) data.table::fwrite(.flatten_de_results(comps, list(), rows), f)
}

# Normalized counts of the samples in one cluster, as columns normcounts_<Code>, added to its DE results.
# de_results: the whole table of de_across_conditions_module(). Older tables have the columns themselves.
.add_sample_counts <- function(res, de_results, cluster) {
  x <- attr(de_results, "counts")[[cluster]]$normcounts
  if (is.null(x) || any(startsWith(names(res), "normcounts_"))) return(res)
  x <- x[match(res$gene_symbol, rownames(x)), , drop = FALSE]
  colnames(x) <- paste0("normcounts_", colnames(x))
  rownames(x) <- NULL
  cbind(res, x)
}

# Propeller's test for any design: a moderated t-test on the transformed proportions. The same model as
# speckle::propeller.ttest(), and with `block`, as its vignette for paired samples.
# weights: one per column of the design. Returns one row per cluster, smallest p-value first.
.propeller_ttest <- function(prop.list, design, weights, block = NULL) {
  props <- prop.list$TransformedProps
  robust <- nrow(props) > 2
  if (!robust) message("Setting robust to FALSE for eBayes for less than 3 cell types")
  fit <- if (is.null(block)) {
    limma::lmFit(props, design)
  } else {
    within <- limma::duplicateCorrelation(props, design, block = block)$consensus
    limma::lmFit(props, design, block = block, correlation = within)
  }
  fit <- limma::contrasts.fit(fit, contrasts = matrix(weights, ncol = 1, dimnames = list(names(weights), "comparison")))
  fit <- limma::eBayes(fit, robust = robust, trend = FALSE)
  out <- data.frame(
    Tstatistic = fit$t[, 1], P.Value = fit$p.value[, 1], FDR = stats::p.adjust(fit$p.value[, 1], method = "BH"),
    row.names = rownames(props)
  )
  out[order(out$P.Value), , drop = FALSE]
}

# Add each side's mean proportion and their ratio, from the samples that are compared. An Up / Down
# comparison has no two sides, so it has neither.
.propeller_add_means <- function(res, proportions, view) {
  if (!view$two_sided) {
    res$PropRatio <- NA_real_
    return(res)
  }
  means <- .composition_group_means(proportions, view)[rownames(res), , drop = FALSE]
  sides <- stats::setNames(as.data.frame(means), paste0("PropMean.", c(view$up, view$down)))
  cbind(sides, PropRatio = means[, 1] / means[, 2], res)
}

# Mean proportion of each cluster in the two sides of a comparison.
.composition_group_means <- function(proportions, view) {
  side <- function(g) {
    codes <- intersect(view$samples$Code[view$samples$group == g], colnames(proportions))
    rowMeans(as.matrix(proportions[, codes, drop = FALSE]), na.rm = TRUE)
  }
  cbind(side(view$up), side(view$down))
}

.propeller_use_simple_wrapper <- function(design_formula, sample_metadata) {
  .is_simple_condition_design(design_formula) &&
    length(unique(sample_metadata$Condition)) == 2L
}

# Two-column non-negative matrix for ComplexHeatmap::anno_barplot().
# A zero-sum row (cluster absent from both groups) stays 0,0. Dividing it by
# its sum is NaN, which anno_barplot rejects.
.composition_bar_annotation_matrix <- function(propmat_annot, fill = TRUE) {
  x <- as.matrix(propmat_annot)
  if (ncol(x) < 2L) {
    stop("Composition bar annotation needs two columns.", call. = FALSE)
  }
  x <- x[, seq_len(2L), drop = FALSE]
  storage.mode(x) <- "double"
  x[!is.finite(x)] <- 0
  x <- abs(x)
  if (isTRUE(fill) && nrow(x)) {
    denom <- rowSums(x)
    ok <- is.finite(denom) & denom > 0
    x[ok, 1] <- x[ok, 1] / denom[ok]
    x[ok, 2] <- x[ok, 2] / denom[ok]
  }
  x
}

# Proportion heatmap of the samples that are compared. NULL when there is no row to draw.
# Two sides: the bar on the right is each side's mean proportion, in that group's color.
# Up / Down: the bar is the t-statistic, red for up and blue for down.
.composition_proportion_heatmap <- function(comp_proptab, bar, column_split, col_fun, bar_colors = NULL) {
  if (is.null(comp_proptab) || !nrow(comp_proptab) || !ncol(comp_proptab)) return(NULL)
  row_ha <- if (is.null(bar_colors)) {
    side <- ifelse(bar > 0, "#B2182B", "#2166AC")
    ComplexHeatmap::rowAnnotation(
      `t-statistic` = ComplexHeatmap::anno_barplot(bar, baseline = 0, gp = grid::gpar(fill = side, col = side))
    )
  } else {
    ComplexHeatmap::rowAnnotation(
      Proportions = ComplexHeatmap::anno_barplot(bar, gp = grid::gpar(fill = bar_colors, col = bar_colors))
    )
  }
  ComplexHeatmap::Heatmap(
    comp_proptab,
    name = "Proportion",
    col = col_fun,
    rect_gp = grid::gpar(col = "black", lwd = 0.1),
    border_gp = grid::gpar(col = "black", lwd = 1),
    column_split = column_split,
    column_title_rot = if (is.null(column_split)) 0 else .group_name_rot(column_split),
    column_names_max_height = grid::unit(20, "cm"),   # the default of 6 cm cuts off long sample names
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    right_annotation = row_ha,
    cell_fun = .write_in_cells(comp_proptab)
  )
}

.de_results_cluster_table <- function(de_results, label, cluster) {
  sub <- de_results[de_results$label == label & de_results$cluster == cluster, , drop = FALSE]
  if (!nrow(sub)) return(NULL)
  stat_cols <- setdiff(colnames(sub), .de_comparison_columns)
  sub[, stat_cols, drop = FALSE]
}

# Clusters by ratio, or by t-statistic when the comparison has no two sides.
.propeller_format_pres <- function(pres, view) {
  # abs() is the old sign flip for finite ratios. A logical subscript cannot
  # assign through NA, which is what a 0/0 cluster produces. NA and Inf stay.
  pres$PropRatio <- abs(suppressWarnings(as.numeric(pres$PropRatio)))
  by <- if (view$two_sided) pres$PropRatio else pres$Tstatistic
  pres <- pres[order(by, decreasing = TRUE), , drop = FALSE]
  row_cn <- if ("BaselineProp.clusters" %in% colnames(pres)) {
    "BaselineProp.clusters"
  } else {
    rownames(pres)
  }
  if (is.character(row_cn) && length(row_cn) == 1L && row_cn %in% colnames(pres)) {
    pres$BaselineProp.clusters <- as.character(pres[[row_cn]])
  } else {
    pres$BaselineProp.clusters <- rownames(pres)
  }
  pres
}

# Same DE_test allow-list and package checks as scRNAseq_pipeline_runner().
.check_de_test_and_packages <- function(DE_test, Pseudobulk_mode) {
  if (Pseudobulk_mode == TRUE) {
    replaced <- c("EdgeR" = "'EdgeR-LRT' or 'EdgeR-QLF'", "DESeq2-LRT" = "'DESeq2', 'EdgeR-LRT' or 'EdgeR-QLF'")
    if (DE_test %in% names(replaced)) {
      stop("DE_test = '", DE_test, "' was removed. Use ", replaced[[DE_test]], ".", call. = FALSE)
    }
    if (!DE_test %in% .pseudobulk_de_tests) {
      stop(
        "With 'Pseudobulk_mode' set to T, DE_test must be one of: ",
        paste0("'", .pseudobulk_de_tests, "'", collapse = ", "), "; value ", DE_test, " was passed"
      )
    }
  }
  if (Pseudobulk_mode == FALSE) {
    if (!DE_test %in% c("wilcox", "wilcox_limma", "bimod", "t", "negbinom", "poisson", "LR", "MAST", "DESeq2")) {
      stop(
        "With 'Pseudobulk_mode' set to F, DE_test must be one of: 'wilcox' , 'wilcox_limma', 'bimod', 't', 'negbinom', 'poisson', 'LR', 'MAST', 'DESeq2'; value ",
        DE_test, " was passed"
      )
    }
  }
  if (DE_test == "MAST") {
    if (!("MAST" %in% rownames(utils::installed.packages()))) {
      stop("DE_test is set to \"MAST\". Please install MAST first.")
    }
  }
  if (DE_test == "DESeq2") {
    if (!("DESeq2" %in% rownames(utils::installed.packages()))) {
      stop("DE_test is set to \"DESeq2\". Please install DESeq2 first")
    }
  }
  if (identical(DE_test, "Dream")) {
    if (!requireNamespace("variancePartition", quietly = TRUE)) {
      stop(
        "DE_test is set to \"Dream\". Please install variancePartition first ",
        "(BiocManager::install(\"variancePartition\"))."
      )
    }
  }
  invisible(TRUE)
}

#' Split flat DE results into a named list of per-cluster tables (one comparison)
#'
#' @param de_results output of `de_across_conditions_module()`
#' @param label comparison label from `comps$label`
#' @return named list of data.frames keyed by cluster
#' @export
de_results_by_cluster <- function(de_results, label) {
  de_sub <- de_results[de_results$label == label, , drop = FALSE]
  clusters <- unique(de_sub$cluster)
  out <- lapply(clusters, function(cl) {
    .de_results_cluster_table(de_sub, label, cl)
  })
  names(out) <- clusters
  out[lengths(out) > 0]
}

# Strip display asterisks from compositional cluster labels.
.clean_composition_cluster_label <- function(x) {
  trimws(gsub("\\*\\s*", "", as.character(x)))
}

# Harmonize propeller or chisq compres to fixed columns for flat output.
# PropMean_c1 is the + side and PropMean_c0 the - side, also when they are not Condition groups.
.harmonize_compres_table <- function(compres, view) {
  df <- as.data.frame(compres, stringsAsFactors = FALSE)
  if ("BaselineProp.clusters" %in% colnames(df)) {
    display <- as.character(df$BaselineProp.clusters)
    mean_of <- function(g) if (paste0("PropMean.", g) %in% names(df)) df[[paste0("PropMean.", g)]] else NA_real_
    data.frame(
      cluster = .clean_composition_cluster_label(display),
      significant = .logical_na_false(df$P.Value < 0.05),
      BaselineProp = df$BaselineProp.Freq,
      PropMean_c1 = mean_of(view$up),
      PropMean_c0 = mean_of(view$down),
      PropRatio = df$PropRatio,
      Tstatistic = df$Tstatistic,
      P.Value = df$P.Value,
      FDR = df$FDR,
      stringsAsFactors = FALSE
    )
  } else if (all(c("cluster", "p") %in% colnames(df))) {
    display <- as.character(df$cluster)
    data.frame(
      cluster = .clean_composition_cluster_label(display),
      significant = .logical_na_false(df$p < 0.05),   # one cluster holds every cell, and has no p-value
      BaselineProp = df$BaselineProp,
      PropMean_c1 = df$c1prop,
      PropMean_c0 = df$c0prop,
      PropRatio = df$PropRatio,
      Tstatistic = NA_real_,
      P.Value = df$p,
      FDR = df$FDR,
      stringsAsFactors = FALSE
    )
  } else {
    NULL
  }
}

.composition_results_empty <- function() {
  data.frame(
    label = character(), formula = character(), c0 = character(), c1 = character(),
    contrast = character(), up_label = character(), down_label = character(),
    cluster = character(), significant = logical(), BaselineProp = numeric(),
    PropMean_c1 = numeric(), PropMean_c0 = numeric(), PropRatio = numeric(),
    Tstatistic = numeric(), P.Value = numeric(), FDR = numeric(),
    stringsAsFactors = FALSE
  )
}

.flatten_composition_results <- function(comps, composition_comps_list, rows) {
  pieces <- list()
  for (i in seq_len(nrow(comps))) {
    lab <- comps$label[i]
    entry <- composition_comps_list[[lab]]
    if (is.null(entry) || is.null(entry$compres)) next
    harmonized <- .harmonize_compres_table(entry$compres, rows[[i]]$view)
    if (is.null(harmonized) || !nrow(harmonized)) next
    meta <- data.frame(
      label = lab,
      formula = comps$formula[i],
      c0 = comps$c0[i],
      c1 = comps$c1[i],
      contrast = comps$contrast[i],
      up_label = rows[[i]]$view$up,
      down_label = rows[[i]]$view$down,
      stringsAsFactors = FALSE
    )
    meta_rep <- meta[rep(1L, nrow(harmonized)), , drop = FALSE]
    pieces[[length(pieces) + 1L]] <- cbind(meta_rep, harmonized, stringsAsFactors = FALSE)
  }
  if (!length(pieces)) return(.composition_results_empty())
  out <- dplyr::bind_rows(pieces)
  meta_cols <- c(.de_comparison_columns, "significant", "BaselineProp", "PropMean_c1", "PropMean_c0", "PropRatio", "Tstatistic", "P.Value", "FDR")
  out[, meta_cols, drop = FALSE]
}

.composition_results_by_comparison_table <- function(composition_results, label) {
  sub <- composition_results[composition_results$label == label, , drop = FALSE]
  if (!nrow(sub)) return(sub)
  stat_cols <- setdiff(colnames(sub), setdiff(.de_comparison_columns, "cluster"))
  sub[, stat_cols, drop = FALSE]
}

# Collapse fgsea leadingEdge (list or character vector per row) to one string.
.collapse_leading_edge <- function(x) {
  if (is.null(x) || length(x) == 0L) return(NA_character_)
  genes <- if (is.list(x)) unlist(x, use.names = FALSE) else x
  genes <- as.character(genes)
  genes <- genes[!is.na(genes) & nzchar(genes)]
  if (!length(genes)) return(NA_character_)
  paste(genes, collapse = "/")
}

.pathway_results_empty <- function() {
  data.frame(
    label = character(), c0 = character(), c1 = character(),
    formula = character(), contrast = character(),
    up_label = character(), down_label = character(),
    cluster = character(), pathway_category = character(),
    pathway = character(), pval = numeric(), padj = numeric(), log2err = numeric(),
    ES = numeric(), NES = numeric(), size = numeric(), leadingEdge = character(),
    stringsAsFactors = FALSE
  )
}

.flatten_pathway_gsea_results <- function(comps, pathway_analysis_mainlist_comps) {
  pieces <- list()
  for (i in seq_len(nrow(comps))) {
    lab <- comps$label[i]
    comp_list <- pathway_analysis_mainlist_comps[[lab]]
    if (is.null(comp_list) || !length(comp_list)) next
    for (pwaycat in names(comp_list)) {
      clust_list <- comp_list[[pwaycat]]
      if (is.null(clust_list) || !length(clust_list)) next
      for (clust in names(clust_list)) {
        entry <- clust_list[[clust]]
        if (is.null(entry)) next
        gseares <- if (is.list(entry) && !is.data.frame(entry)) entry$gseares else entry
        if (is.null(gseares) || !is.data.frame(gseares) || !nrow(gseares)) next
        gseares <- as.data.frame(gseares, stringsAsFactors = FALSE)
        if ("leadingEdge" %in% colnames(gseares)) {
          gseares$leadingEdge <- vapply(gseares$leadingEdge, .collapse_leading_edge, character(1))
        }
        meta <- cbind(comps[i, setdiff(.de_comparison_columns, "cluster")], cluster = clust, pathway_category = pwaycat)
        meta_rep <- meta[rep(1L, nrow(gseares)), , drop = FALSE]
        pieces[[length(pieces) + 1L]] <- cbind(meta_rep, gseares, stringsAsFactors = FALSE)
      }
    }
  }
  if (!length(pieces)) return(.pathway_results_empty())
  out <- dplyr::bind_rows(pieces)
  want <- c("label", "c0", "c1", "formula", "contrast", "up_label", "down_label", "cluster", "pathway_category",
            "pathway", "pval", "padj", "log2err", "ES", "NES", "size", "leadingEdge")
  keep <- intersect(want, colnames(out))
  out[, keep, drop = FALSE]
}

.ora_results_empty <- function() {
  data.frame(
    label = character(), c0 = character(), c1 = character(),
    cluster = character(), pathway_category = character(),
    Direction = character(),
    ID = character(), Description = character(),
    GeneRatio = character(), BgRatio = character(),
    pvalue = numeric(), p.adjust = numeric(), qvalue = numeric(),
    geneID = character(), Count = integer(),
    stringsAsFactors = FALSE
  )
}

.flatten_ora_results <- function(comps, ora_mainlist_comps) {
  pieces <- list()
  for (i in seq_len(nrow(comps))) {
    lab <- comps$label[i]
    comp_list <- ora_mainlist_comps[[lab]]
    if (is.null(comp_list) || !length(comp_list)) next
    for (pwaycat in names(comp_list)) {
      clust_list <- comp_list[[pwaycat]]
      if (is.null(clust_list) || !length(clust_list)) next
      for (clust in names(clust_list)) {
        ora_res <- clust_list[[clust]]
        if (is.null(ora_res) || !is.data.frame(ora_res) || !nrow(ora_res)) next
        ora_res <- as.data.frame(ora_res, stringsAsFactors = FALSE)
        meta <- data.frame(
          label = lab, c0 = comps$c0[i], c1 = comps$c1[i],
          cluster = clust, pathway_category = pwaycat,
          stringsAsFactors = FALSE
        )
        meta_rep <- meta[rep(1L, nrow(ora_res)), , drop = FALSE]
        pieces[[length(pieces) + 1L]] <- cbind(meta_rep, ora_res, stringsAsFactors = FALSE)
      }
    }
  }
  if (!length(pieces)) return(.ora_results_empty())
  dplyr::bind_rows(pieces)
}

#' Filter flat compositional results to one comparison
#'
#' @param composition_results output of `compositional_analysis_module()`
#' @param label comparison label from `comps$label`
#' @return data.frame of compositional statistics for that comparison
#' @export
composition_results_by_comparison <- function(composition_results, label) {
  .composition_results_by_comparison_table(composition_results, label)
}

#' Filter flat pathway GSEA results
#'
#' @param pathway_results output of `pathwayanalysis_crosscondition_module()`
#' @param label comparison label
#' @param cluster optional cluster filter
#' @param pathway_category optional MSigDB category filter
#' @return filtered data.frame
#' @export
pathway_results_by_cluster <- function(pathway_results, label, cluster = NULL, pathway_category = NULL) {
  sub <- pathway_results[pathway_results$label == label, , drop = FALSE]
  if (!is.null(cluster)) sub <- sub[sub$cluster == cluster, , drop = FALSE]
  if (!is.null(pathway_category)) sub <- sub[sub$pathway_category == pathway_category, , drop = FALSE]
  sub
}

#' Filter flat ORA results
#'
#' @param ora_results output of `ORA_crosscondition_module()`
#' @param label comparison label
#' @param cluster optional cluster filter
#' @param pathway_category optional MSigDB category filter
#' @return filtered data.frame
#' @export
ora_results_by_cluster <- function(ora_results, label, cluster = NULL, pathway_category = NULL) {
  sub <- ora_results[ora_results$label == label, , drop = FALSE]
  if (!is.null(cluster)) sub <- sub[sub$cluster == cluster, , drop = FALSE]
  if (!is.null(pathway_category)) sub <- sub[sub$pathway_category == pathway_category, , drop = FALSE]
  sub
}

.ora_marker_msigdb_celltype_results_empty <- function() {
  data.frame(
    context = character(),
    cluster = character(),
    pathway_category = character(),
    ID = character(), Description = character(),
    GeneRatio = character(), BgRatio = character(),
    pvalue = numeric(), p.adjust = numeric(), qvalue = numeric(),
    geneID = character(), Count = integer(),
    stringsAsFactors = FALSE
  )
}

.select_cluster_marker_genes <- function(marker_results,
                                         cluster,
                                         marker_padj_thres,
                                         top_markers_per_cluster,
                                         min_genes) {
  req <- c("cluster", "gene", "p_val_adj", "score")
  miss <- setdiff(req, colnames(marker_results))
  if (length(miss)) {
    stop(
      "marker_results missing columns: ", paste(miss, collapse = ", "),
      call. = FALSE
    )
  }
  sub <- marker_results[marker_results$cluster == cluster, , drop = FALSE]
  sub <- sub[!is.na(sub$p_val_adj) & sub$p_val_adj < marker_padj_thres, , drop = FALSE]
  if (!nrow(sub)) return(character())
  sub <- sub[order(sub$score, decreasing = TRUE), , drop = FALSE]
  sub <- utils::head(sub, top_markers_per_cluster)
  genes <- unique(sub$gene)
  if (length(genes) < min_genes) return(character())
  genes
}

.top_pathways_per_cluster_msigdb_celltype <- function(ora_results, dotplot_top_n = 5L) {
  empty <- data.frame(
    context = character(),
    cluster = character(),
    pathway_category = character(),
    ID = character(),
    Description = character(),
    GeneRatio = character(),
    BgRatio = character(),
    pvalue = numeric(),
    p.adjust = numeric(),
    qvalue = numeric(),
    geneID = character(),
    Count = integer(),
    stringsAsFactors = FALSE
  )
  if (is.null(ora_results) || !is.data.frame(ora_results) || !nrow(ora_results)) {
    return(empty)
  }
  plot_df <- ora_results
  plot_df$pathway <- plot_df$Description
  if ("ID" %in% colnames(plot_df)) {
    empty_desc <- !nzchar(plot_df$pathway)
    plot_df$pathway[empty_desc] <- plot_df$ID[empty_desc]
  }
  plot_df$neglog10padj <- -log10(pmax(plot_df$p.adjust, .Machine$double.xmin))
  plot_df %>%
    dplyr::group_by(cluster) %>%
    dplyr::slice_max(.data$neglog10padj, n = dotplot_top_n, with_ties = FALSE) %>%
    dplyr::slice_max(.data$Count, n = dotplot_top_n, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    as.data.frame()
}

.save_celltype_marker_prediction_outputs <- function(ora_results,
                                                     context_label,
                                                     outdir,
                                                     dotplot_top_n = 5L,
                                                     cp.font.size = 5) {
  out_subdir <- file.path(outdir, "celltype_marker_prediction", context_label)
  dir.create(out_subdir, recursive = TRUE, showWarnings = FALSE)

  write.csv(
    ora_results,
    file.path(out_subdir, "ora_results.csv"),
    quote = FALSE,
    row.names = FALSE
  )

  top_pathways <- .top_pathways_per_cluster_msigdb_celltype(
    ora_results = ora_results,
    dotplot_top_n = dotplot_top_n
  )
  write.csv(
    top_pathways,
    file.path(out_subdir, "top_pathways_per_cluster.csv"),
    quote = FALSE,
    row.names = FALSE
  )

  dotplot <- .build_msigdb_celltype_ora_dotplot(
    ora_results = ora_results,
    context_label = context_label,
    dotplot_top_n = dotplot_top_n,
    cp.font.size = cp.font.size
  )
  if (!is.null(dotplot)) {
    pdf(
      file.path(out_subdir, "celltype_marker_prediction_dotplot.pdf"),
      width = 7,
      height = 7
    )
    print(dotplot)
    while (!is.null(grDevices::dev.list())) grDevices::dev.off()
  }

  list(ora_results = ora_results, dotplot = dotplot, context_label = context_label)
}

.build_msigdb_celltype_ora_dotplot <- function(ora_results,
                                  context_label,
                                  dotplot_top_n = 5,
                                  cp.font.size = 5) {
  if (is.null(ora_results) || !is.data.frame(ora_results) || !nrow(ora_results)) {
    return(NULL)
  }
  plot_df <- .top_pathways_per_cluster_msigdb_celltype(
    ora_results = ora_results,
    dotplot_top_n = dotplot_top_n
  )
  if (!nrow(plot_df)) return(NULL)

  top_pathway_labels <- plot_df$Description
  if ("ID" %in% colnames(plot_df)) {
    empty_desc <- !nzchar(top_pathway_labels)
    top_pathway_labels[empty_desc] <- plot_df$ID[empty_desc]
  }
  top_pathway_labels <- unique(top_pathway_labels)

  plot_df <- ora_results
  plot_df$pathway <- plot_df$Description
  if ("ID" %in% colnames(plot_df)) {
    empty_desc <- !nzchar(plot_df$pathway)
    plot_df$pathway[empty_desc] <- plot_df$ID[empty_desc]
  }
  plot_df <- plot_df[plot_df$pathway %in% top_pathway_labels, , drop = FALSE]
  plot_df$neglog10padj <- -log10(pmax(plot_df$p.adjust, .Machine$double.xmin))

  if (!nrow(plot_df)) return(NULL)

  plot_df$cluster <- factor(plot_df$cluster, levels = unique(as.character(plot_df$cluster)))
  plot_df$pathway <- factor(plot_df$pathway, levels = rev(unique(as.character(plot_df$pathway))))

  ggplot2::ggplot(plot_df, ggplot2::aes(x = cluster, y = pathway, size = Count, col = neglog10padj)) +
    ggplot2::geom_point() +
    ggplot2::theme_linedraw() +
    ggplot2::theme(
      axis.text = ggplot2::element_text(size = cp.font.size),
      axis.text.x = ggplot2::element_text(angle = 45, vjust = 1, hjust = 1)
    ) +
    ggplot2::scale_color_gradient(low = "grey80", high = "#B2182B", name = "-log10(padj)") +
    ggplot2::scale_size(range = c(2, 6), name = "Gene count") +
    ggplot2::xlab("Cluster") +
    ggplot2::ylab("") +
    ggplot2::ggtitle("MSigDB cell-type signatures", subtitle = context_label)
}

#' ORA of cluster markers against MSigDB cell-type signatures
#'
#' Runs `clusterProfiler::enricher()` on cluster marker genes (top N by score among
#' markers passing `marker_padj_thres`) against MSigDB cell-type gene sets from a prepared
#' msigdbr table. Saves CSV tables and a summary dotplot with inclusive
#' top-pathway filtering per cluster (same idea as GSEA summary dotplots).
#'
#' @param marker_results data.frame from `Seurat::FindAllMarkers()` with `score` column.
#' @param pathways output of `preppathways_pathwayanalysis_crosscondition_module()`.
#' @param context_label string label for outputs (e.g. sample Code or `"integrated"`).
#' @param outdir directory; writes to `{outdir}/celltype_marker_prediction/{context_label}/`.
#' @param marker_padj_thres adjusted p-value cutoff for marker genes (default 0.05).
#' @param top_markers_per_cluster max markers per cluster after padj filter (default 100).
#' @param min_genes minimum genes required to run ORA per cluster (default 7).
#' @param pathway_padj_thres q-value cutoff passed to `enricher()` (default 0.1).
#' @param dotplot_top_n top pathways per cluster for dotplot when many are significant (default 5).
#' @param workernum number of parallel workers (default 1).
#' @param cp.font.size axis text size for dotplot (default 5).
#'
#' @return List with `ora_results` (data.frame), `dotplot` (ggplot or NULL), and `context_label`.
#' @export
ORA_cluster_markers_msigdb_celltype_module <- function(marker_results,
                                          pathways,
                                          context_label,
                                          outdir,
                                          marker_padj_thres = 0.05,
                                          top_markers_per_cluster = 100L,
                                          min_genes = 7L,
                                          pathway_padj_thres = 0.1,
                                          dotplot_top_n = 5L,
                                          workernum = 1L,
                                          cp.font.size = 5) {
  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    stop("Install clusterProfiler to run MSigDB cell-type ORA.", call. = FALSE)
  }
  if (!is.data.frame(marker_results)) {
    stop("marker_results must be a data.frame.", call. = FALSE)
  }
  if (!is.data.frame(pathways)) {
    stop("pathways must be a data.frame.", call. = FALSE)
  }

  celltype_subcat <- .msigdb_celltype_gs_subcat()
  term2gene <- pathways[pathways$gs_subcat == celltype_subcat, c("gs_name", "gene_symbol"), drop = FALSE]
  if (!nrow(term2gene)) {
    .warn("No MSigDB cell-type gene sets found in pathways table.", call. = FALSE)
    empty <- .ora_marker_msigdb_celltype_results_empty()
    return(.save_celltype_marker_prediction_outputs(
      ora_results = empty,
      context_label = context_label,
      outdir = outdir,
      dotplot_top_n = dotplot_top_n,
      cp.font.size = cp.font.size
    ))
  }

  if ("gene" %in% colnames(marker_results)) {
    marker_genes <- unique(as.character(marker_results$gene))
    marker_genes <- marker_genes[!is.na(marker_genes) & nzchar(marker_genes)]
    pathway_genes <- unique(as.character(term2gene$gene_symbol))
    overlap_n <- length(intersect(marker_genes, pathway_genes))
    if (overlap_n < min_genes) {
      .warn(
        "Low overlap (", overlap_n, " genes) between cluster marker genes and MSigDB ",
        celltype_subcat, " gene symbols for context ", context_label,
        ". Check that marker genes use the same identifier type as msigdbr (e.g. symbols, not Ensembl IDs).",
        call. = FALSE
      )
    }
  }

  clusters <- unique(as.character(marker_results$cluster))
  clusters <- clusters[!is.na(clusters)]

  if (workernum > 1L) {
    cl <- .make_cluster(workernum, rscript_args = c("--no-init-file", "--no-site-file", "--no-environ"))
    doParallel::registerDoParallel(cl)
    on.exit(parallel::stopCluster(cl), add = TRUE)

    clust_res <- foreach::foreach(
      clust = clusters,
      .packages = c("clusterProfiler"),
      .export = ".select_cluster_marker_genes",   # foreach finds the variables of this function itself
      .noexport = c("pathways"),
      .verbose = FALSE
    ) %dopar% {
      genenames <- .select_cluster_marker_genes(
        marker_results = marker_results,
        cluster = clust,
        marker_padj_thres = marker_padj_thres,
        top_markers_per_cluster = top_markers_per_cluster,
        min_genes = min_genes
      )
      if (!length(genenames)) return(NULL)

      ora_res <- tryCatch(
        clusterProfiler::enricher(
          genenames,
          TERM2GENE = term2gene,
          qvalueCutoff = pathway_padj_thres,
          pvalueCutoff = 1
        ),
        error = function(e) NULL
      )
      if (is.null(ora_res) || !length(ora_res)) return(NULL)
      ora_res <- as.data.frame(ora_res, stringsAsFactors = FALSE)
      if (!nrow(ora_res)) return(NULL)
      ora_res$cluster <- clust
      ora_res$context <- context_label
      ora_res$pathway_category <- celltype_subcat
      ora_res
    }
    names(clust_res) <- clusters
  } else {
    clust_res <- stats::setNames(lapply(clusters, function(clust) {
      genenames <- .select_cluster_marker_genes(
        marker_results = marker_results,
        cluster = clust,
        marker_padj_thres = marker_padj_thres,
        top_markers_per_cluster = top_markers_per_cluster,
        min_genes = min_genes
      )
      if (!length(genenames)) return(NULL)

      ora_res <- tryCatch(
        clusterProfiler::enricher(
          genenames,
          TERM2GENE = term2gene,
          qvalueCutoff = pathway_padj_thres,
          pvalueCutoff = 1
        ),
        error = function(e) NULL
      )
      if (is.null(ora_res) || !length(ora_res)) return(NULL)
      ora_res <- as.data.frame(ora_res, stringsAsFactors = FALSE)
      if (!nrow(ora_res)) return(NULL)
      ora_res$cluster <- clust
      ora_res$context <- context_label
      ora_res$pathway_category <- celltype_subcat
      ora_res
    }), clusters)
  }

  clust_res <- clust_res[lengths(clust_res) > 0L]
  if (!length(clust_res)) {
    empty <- .ora_marker_msigdb_celltype_results_empty()
    return(.save_celltype_marker_prediction_outputs(
      ora_results = empty,
      context_label = context_label,
      outdir = outdir,
      dotplot_top_n = dotplot_top_n,
      cp.font.size = cp.font.size
    ))
  }

  ora_results <- dplyr::bind_rows(clust_res)
  want <- c(
    "context", "cluster", "pathway_category", "ID", "Description",
    "GeneRatio", "BgRatio", "pvalue", "p.adjust", "qvalue", "geneID", "Count"
  )
  keep <- intersect(want, colnames(ora_results))
  ora_results <- ora_results[, keep, drop = FALSE]

  .save_celltype_marker_prediction_outputs(
    ora_results = ora_results,
    context_label = context_label,
    outdir = outdir,
    dotplot_top_n = dotplot_top_n,
    cp.font.size = cp.font.size
  )
}

#' Batch MSigDB cell-type ORA on named per-sample cluster marker tables
#'
#' @param marker_results_list named list of FindAllMarkers data.frames.
#' @param pathways output of `preppathways_pathwayanalysis_crosscondition_module()`.
#' @param outdir base output directory (typically `outdir_indi`).
#' @param ... passed to `ORA_cluster_markers_msigdb_celltype_module()`.
#'
#' @return Named list of results from `ORA_cluster_markers_msigdb_celltype_module()` per sample.
#' @export
ORA_cluster_markers_msigdb_celltype_batch_module <- function(marker_results_list,
                                                pathways,
                                                outdir,
                                                ...) {
  if (!is.list(marker_results_list) || is.null(names(marker_results_list))) {
    stop("marker_results_list must be a named list.", call. = FALSE)
  }
  res_list <- lapply(names(marker_results_list), function(code) {
    ORA_cluster_markers_msigdb_celltype_module(
      marker_results = marker_results_list[[code]],
      pathways = pathways,
      context_label = code,
      outdir = outdir,
      ...
    )
  })
  stats::setNames(res_list, names(marker_results_list))
}







#' Prep MSIGDB pathways for pathway analysis
#'
#' This is a modular component of the scRNAseq analysis pipeline. Prep pathways from MSIGDB via the msigdbr package. We include the Hallmarks category; Gene Ontology BP, MF and CC; Reactome; KEGG; transcription factor CHIP-seq targets in the Gene Transcription Regulation Database (TFT_GTRD); inferred transcription factor targets via motif analysis from Xie et al Nature 2005 (TFT_Legacy); and MSigDB cell-type signatures (cached for cluster-marker ORA, not used in cross-condition GSEA/ORA). Non-cell-type gene sets with < 500 genes are included; cell-type sets may contain up to 1000 genes.
#'
#' Prepared pathways are cached on disk (see [scDAPP::resolve_msigdbr_cache_dir()]) and are not written to `outdir_int` by default.
#'
#' @param species string, species such as "Homo sapiens" or "Mus musculus"
#' @param outdir_int string, pipeline integration output directory; used as fallback cache location when user/XDG/R cache dirs are not writable.
#' @param msigdbr_cache_dir optional string, directory for cached msigdbr tables (typically .../scDAPP). When NULL, uses `XDG_CACHE_HOME/scDAPP` if set, else [tools::R_user_dir()] cache.
#' @param pwaycats optional character vector of normalized `gs_subcat` values to retain. Defaults to Hallmark, GO, Reactome, KEGG, and TFT categories used by the pipeline.
#' @param refresh_msigdbr_cache logical; if TRUE, ignore existing cache and re-download from msigdbr.
#'
#' @return a data.frame similar to the output of `msigdbr::msigdbr`, but filtering for some specific categories / subcategories.
#' @export
#'
#' @examples
#' \dontrun{
#' pathways <- preppathways_pathwayanalysis_crosscondition_module(
#' species = 'Mus musculus',
#' outdir_int = 'path/to/directory')
#' }
preppathways_pathwayanalysis_crosscondition_module <- function(species,
                                                               outdir_int,
                                                               msigdbr_cache_dir = NULL,
                                                               pwaycats = NULL,
                                                               refresh_msigdbr_cache = FALSE,
                                                               saving_algorithm = "qs2",
                                                               nthreads = 1L)
{
  if (is.null(pwaycats)) {
    pwaycats <- .default_msigdbr_pwaycats()
  } else {
    pwaycats <- gsub(":", "_", pwaycats)
    names(pwaycats) <- pwaycats
  }

  if (!refresh_msigdbr_cache) {
    pathways <- .load_msigdbr_cache(
      species = species,
      pwaycats = pwaycats,
      cache_dir = msigdbr_cache_dir,
      fallback_dir = outdir_int,
      saving_algorithm = saving_algorithm,
      nthreads = nthreads
    )
    if (!is.null(pathways)) {
      invisible(gc(full = TRUE, reset = FALSE, verbose = FALSE))
      return(pathways)
    }
  }

  message("Accessing MSIGDBR database")
  pathways <- msigdbr::msigdbr(species = species)
  .validate_msigdbr_raw(pathways)
  pathways <- .normalize_msigdbr_pathways(pathways, pwaycats = pwaycats)
  .validate_prepared_pathways(pathways, pwaycats = pwaycats, species = species)

  .save_msigdbr_cache(
    pathways = pathways,
    species = species,
    pwaycats = pwaycats,
    cache_dir = msigdbr_cache_dir,
    fallback_dir = outdir_int,
    saving_algorithm = saving_algorithm,
    nthreads = nthreads
  )

  invisible(gc(full = TRUE, reset = FALSE, verbose = FALSE))
  pathways
}





.pathway_display_to_id <- function(x) {
  x <- gsub("\n", "", as.character(x), fixed = TRUE)
  gsub(" ", "_", x, fixed = TRUE)
}

.leading_edge_genes <- function(x) {
  if (is.null(x)) return(character())
  if (is.list(x)) {
    if (!length(x)) return(character())
    x <- unlist(x, recursive = TRUE, use.names = FALSE)
  }
  if (!length(x)) return(character())
  x <- as.character(x)
  if (length(x) == 1L && !is.na(x) && grepl("/", x, fixed = TRUE)) {
    x <- strsplit(x, "/", fixed = TRUE)[[1]]
  }
  x <- x[!is.na(x) & nzchar(x) & x != "..."]
  unique(x)
}

# Top 10 positive and top 10 negative NES rows, in the order the per-cluster
# dot plot and the summary dot plot both use. pathway_id is the MSigDB name.
.pathway_cluster_plot_frame <- function(gseares) {
  if (is.null(gseares) || !is.data.frame(gseares) || !nrow(gseares)) return(NULL)
  if (!all(c("pathway", "NES", "padj") %in% colnames(gseares))) return(NULL)
  gseares <- as.data.frame(gseares, stringsAsFactors = FALSE)
  gseares <- gseares[order(gseares$NES, decreasing = TRUE), , drop = FALSE]
  drop_cols <- intersect("leadingEdge", colnames(gseares))
  if (length(drop_cols)) {
    gseares <- gseares[, setdiff(colnames(gseares), drop_cols), drop = FALSE]
  }
  pos <- utils::head(gseares[gseares$NES > 0, , drop = FALSE], 10)
  neg <- utils::tail(gseares[gseares$NES < 0, , drop = FALSE], 10)
  gseares_plot <- rbind(pos, neg)
  if (!nrow(gseares_plot)) return(NULL)
  gseares_plot$pathway_id <- as.character(gseares_plot$pathway)
  gseares_plot$pathway <- gsub("_", " ", gseares_plot$pathway, fixed = TRUE)
  gseares_plot$pathway <- stringr::str_wrap(gseares_plot$pathway, width = 35)
  gseares_plot$weight <- -log(gseares_plot$padj) * sign(gseares_plot$NES)
  gseares_plot[order(gseares_plot$weight, decreasing = TRUE), , drop = FALSE]
}

.pathway_cluster_dotplot <- function(gseares_plot, cp.font.size = 5) {
  if (is.null(gseares_plot) || !nrow(gseares_plot)) return(NULL)
  gseares_plot$pathway <- factor(
    gseares_plot$pathway,
    levels = rev(as.character(gseares_plot$pathway))
  )
  if (nrow(gseares_plot) == 1L) {
    dp_single_col <- sign(gseares_plot$NES)
    dp_single_col <- ifelse(dp_single_col == 1, "red", "steelblue")
    ggplot2::ggplot(
      gseares_plot,
      ggplot2::aes(-log10(padj), pathway, col = NES, size = size)
    ) +
      ggplot2::geom_point() +
      ggplot2::theme_linedraw() +
      ggplot2::theme(axis.text = ggplot2::element_text(size = cp.font.size)) +
      ggplot2::scale_color_gradientn(colors = dp_single_col) +
      ggplot2::scale_size(range = c(2, 6))
  } else {
    ggplot2::ggplot(
      gseares_plot,
      ggplot2::aes(-log10(padj), pathway, col = NES, size = size)
    ) +
      ggplot2::geom_point() +
      ggplot2::theme_linedraw() +
      ggplot2::theme(axis.text = ggplot2::element_text(size = cp.font.size)) +
      ggplot2::scale_color_gradient2(
        low = "steelblue", high = "red", mid = "white", midpoint = 0,
        name = "Normalized\nEnrichment\nScore"
      ) +
      ggplot2::scale_size(range = c(2, 6))
  }
}

.pathway_category_plot_table <- function(cluster_list) {
  if (is.null(cluster_list) || !length(cluster_list)) return(NULL)
  pieces <- lapply(names(cluster_list), function(cl) {
    entry <- cluster_list[[cl]]
    if (is.null(entry)) return(NULL)
    gseares <- if (is.data.frame(entry)) entry else entry$gseares
    df <- .pathway_cluster_plot_frame(gseares)
    if (is.null(df) || !nrow(df)) return(NULL)
    df$cluster <- cl
    df$pathway <- as.character(df$pathway)
    df$pathway_id <- as.character(df$pathway_id)
    df
  })
  pieces <- pieces[!vapply(pieces, is.null, logical(1))]
  if (!length(pieces)) return(NULL)
  dplyr::bind_rows(pieces)
}

.pathway_summary_keep <- function(df) {
  if (is.null(df) || !nrow(df)) return(df)
  if (nrow(df) <= 30L) return(df)
  pieces <- lapply(c(1, -1), function(sgn) {
    sub <- df[sign(df$NES) == sgn, , drop = FALSE]
    if (!nrow(sub)) return(NULL)
    sub <- dplyr::group_by(sub, cluster)
    sub <- dplyr::top_n(sub, n = 5, wt = -log10(padj))
    sub <- dplyr::top_n(sub, n = 5, wt = abs(NES))
    as.data.frame(sub)
  })
  pieces <- pieces[!vapply(pieces, is.null, logical(1))]
  if (!length(pieces)) return(df[0, , drop = FALSE])
  picked <- unique(dplyr::bind_rows(pieces)$pathway_id)
  df[df$pathway_id %in% picked, , drop = FALSE]
}

.pathway_summary_dotplot <- function(df, category, subtitle) {
  if (is.null(df) || !nrow(df)) return(NULL)
  means <- stats::aggregate(NES ~ pathway_id, data = df, FUN = mean)
  pos <- means[means$NES > 0, , drop = FALSE]
  neg <- means[means$NES <= 0, , drop = FALSE]
  if (nrow(pos)) pos <- pos[order(-pos$NES, pos$pathway_id), , drop = FALSE]
  if (nrow(neg)) neg <- neg[order(-neg$NES, neg$pathway_id), , drop = FALSE]
  ord_ids <- c(pos$pathway_id, neg$pathway_id)
  # Make the names smaller until they do not overlap. Smaller names also fit more letters on a line. The
  # axis is about 460 points high.
  for (size in seq(8, 4.5, by = -0.5)) {
    lines <- lapply(gsub("_", " ", ord_ids, fixed = TRUE), .wrap_text, width = round(35 * 8 / size))
    height <- size * (0.9 + 1.05 * (lengths(lines) - 1))   # points, with the line height set below
    if (all((height[-1] + height[-length(height)]) / 2 <= 460 / length(ord_ids))) break
  }
  labels <- vapply(lines, paste, "", collapse = "\n")
  df$pathway <- factor(df$pathway_id, levels = rev(ord_ids), labels = rev(labels))
  df$cluster <- factor(df$cluster, levels = unique(as.character(df$cluster)))
  ggplot2::ggplot(df, ggplot2::aes(
    x = cluster, y = pathway, size = -log10(padj), col = NES
  )) +
    ggplot2::geom_point() +
    ggplot2::theme_linedraw() +
    ggplot2::theme(
      axis.text = ggplot2::element_text(size = 8),
      axis.text.x = ggplot2::element_text(angle = 45, vjust = 1, hjust = 1),
      axis.text.y = ggplot2::element_text(size = size, lineheight = 0.85)
    ) +
    ggplot2::scale_color_gradient2(
      low = "steelblue", high = "red", mid = "white", midpoint = 0,
      name = "Normalized\nEnrichment\nScore"
    ) +
    ggplot2::scale_size(range = c(2, 6), name = "-log10(padj)") +
    ggplot2::xlab("Cluster") +
    ggplot2::ylab("") +
    ggplot2::ggtitle(category, subtitle = .wrap_title(strsplit(subtitle, "\n")[[1]], 50))
}

# One plot per direction. up and down are the names of the directions.
.pathway_summary_legacy_plots <- function(df, category, up, down, cp.font.size = 5) {
  if (is.null(df) || !nrow(df)) return(stats::setNames(list(NULL, NULL), c(up, down)))
  df$condition <- ifelse(df$NES < 0, down, up)
  plots <- lapply(c(up, down), function(cond) {
    sub <- df[df$condition == cond, , drop = FALSE]
    if (!nrow(sub)) return(NULL)
    if (nrow(sub) > 30L) {
      picked <- dplyr::group_by(sub, cluster)
      picked <- dplyr::top_n(picked, n = 5, wt = -log10(padj))
      picked <- dplyr::top_n(picked, n = 5, wt = abs(NES))
      picked <- as.data.frame(picked)
      sub <- sub[sub$pathway %in% picked$pathway, , drop = FALSE]
    }
    sub$cluster <- factor(sub$cluster, levels = unique(as.character(sub$cluster)))
    sub$pathway <- factor(sub$pathway, levels = rev(unique(as.character(sub$pathway))))
    ggplot2::ggplot(
      sub,
      ggplot2::aes(x = cluster, y = pathway, size = -log10(padj), col = NES)
    ) +
      ggplot2::geom_point() +
      ggplot2::theme_linedraw() +
      ggplot2::theme(
        axis.text = ggplot2::element_text(size = cp.font.size),
        axis.text.x = ggplot2::element_text(angle = 45, vjust = 1, hjust = 1)
      ) +
      ggplot2::scale_color_gradient2(
        low = "steelblue", high = "red", mid = "white", midpoint = 0,
        name = "Normalized\nEnrichment\nScore"
      ) +
      ggplot2::scale_size(range = c(2, 6), name = "-log10(padj)") +
      ggplot2::xlab("Cluster") +
      ggplot2::ylab("") +
      ggplot2::ggtitle(category, subtitle = cond)
  })
  names(plots) <- c(up, down)
  plots
}

.pathway_score_rows <- function(summary_rows, gseares) {
  if (is.null(summary_rows) || !nrow(summary_rows) || is.null(gseares)) return(NULL)
  gseares <- as.data.frame(gseares, stringsAsFactors = FALSE)
  if (!"pathway" %in% colnames(gseares) || !"leadingEdge" %in% colnames(gseares)) return(NULL)
  ids <- as.character(summary_rows$pathway_id)
  hit <- match(ids, as.character(gseares$pathway))
  genes <- lapply(seq_along(ids), function(i) {
    if (is.na(hit[[i]])) return(character())
    .leading_edge_genes(gseares$leadingEdge[hit[[i]]])
  })
  display <- as.character(summary_rows$pathway)
  pos <- which(summary_rows$NES > 0)
  neg <- which(summary_rows$NES <= 0)
  if (length(pos)) pos <- pos[order(-summary_rows$NES[pos], ids[pos])]
  if (length(neg)) neg <- neg[order(-summary_rows$NES[neg], ids[neg])]
  ord <- c(pos, neg)
  data.frame(
    pathway_id = ids[ord],
    pathway = display[ord],
    NES = summary_rows$NES[ord],
    padj = summary_rows$padj[ord],
    genes = I(genes[ord]),
    stringsAsFactors = FALSE
  )
}

# The samples that are compared, in plotting order, with their group and count column.
.pathway_compared_samples <- function(sample_metadata, colnames_de, view) {
  if (is.null(view)) return(NULL)
  md <- .set_metadata_levels(sample_metadata)
  md <- md[match(view$samples$Code, md$Code), , drop = FALSE]
  md$.group <- view$samples$group
  md$.count_col <- unname(vapply(md$Code, .design_heatmap_count_col, character(1), colnames_de = colnames_de))
  md <- md[!is.na(md$.count_col), , drop = FALSE]
  if (nrow(md)) md
}

.pathway_leading_edge_matrix <- function(rows, de_table, count_cols) {
  scores <- lapply(seq_len(nrow(rows)), function(i) {
    genes <- .leading_edge_genes(rows$genes[i])
    genes <- genes[genes %in% de_table$gene_symbol]
    if (!length(genes)) return(rep(NA_real_, length(count_cols)))
    sub <- de_table[match(genes, de_table$gene_symbol), count_cols, drop = FALSE]
    mat <- as.matrix(sub)
    storage.mode(mat) <- "numeric"
    colMeans(log1p(mat), na.rm = TRUE)
  })
  mat <- do.call(rbind, scores)
  rownames(mat) <- make.unique(gsub("\n", " ", rows$pathway, fixed = TRUE))
  keep <- rowSums(is.finite(mat)) > 0
  if (!any(keep)) return(NULL)
  mat <- mat[keep, , drop = FALSE]
  rows <- rows[keep, , drop = FALSE]
  mat <- t(scale(t(mat)))
  mat[!is.finite(mat)] <- 0
  mat[mat > 5] <- 5
  mat[mat < -5] <- -5
  list(mat = mat, rows = rows)
}

.pathway_leading_edge_heatmap <- function(rows,
                                          de_table,
                                          sample_metadata,
                                          formula,
                                          contrast,
                                          view,
                                          label,
                                          cluster,
                                          category,
                                          colors) {
  if (is.null(rows) || !nrow(rows) || is.null(de_table) || !nrow(de_table)) return(NULL)
  if (!"gene_symbol" %in% colnames(de_table)) return(NULL)
  complex_design <- .design_heatmap_is_complex(formula)
  if (complex_design) {
    md <- .design_heatmap_order_samples(sample_metadata, formula, colnames(de_table))
  } else {
    md <- .pathway_compared_samples(sample_metadata, colnames(de_table), view)
  }
  if (is.null(md) || !nrow(md)) return(NULL)
  built <- .pathway_leading_edge_matrix(rows, de_table, md$.count_col)
  if (is.null(built)) return(NULL)
  mat <- built$mat
  rows <- built$rows
  ann_vars <- .annotation_columns(formula, md)
  labels <- .design_heatmap_axis_labels(md$Code, md, ann_vars)
  colnames(mat) <- labels
  nes <- rows$NES
  nes_lim <- max(abs(nes), na.rm = TRUE)
  if (!is.finite(nes_lim) || nes_lim == 0) nes_lim <- 1
  nes_col <- circlize::colorRamp2(
    c(-nes_lim, 0, nes_lim),
    c("#2166AC", "white", "#B2182B")
  )
  row_ha <- ComplexHeatmap::rowAnnotation(
    NES = nes,
    col = list(NES = nes_col),
    annotation_name_side = "bottom",
    show_legend = TRUE,
    annotation_legend_param = list(NES = list(title = "NES"))
  )
  top_ha <- NULL
  column_split <- NULL
  if (length(ann_vars)) {
    ann_df <- as.data.frame(md[, ann_vars, drop = FALSE], stringsAsFactors = FALSE)
    rownames(ann_df) <- labels
    top_ha <- ComplexHeatmap::HeatmapAnnotation(
      df = ann_df,
      col = .annotation_colors(colors, md, ann_vars),
      annotation_name_side = "left",
      show_legend = TRUE
    )
  }
  if (!complex_design && length(unique(md$.group)) > 1L) {
    column_split <- droplevels(md$.group)
  }
  sgn <- sign(nes)
  row_split <- factor(sgn, levels = intersect(c(1, -1), unique(sgn)))
  contrast <- as.character(contrast)[1]
  if (is.na(contrast) || !nzchar(contrast)) contrast <- "(not set)"
  title_lines <- c(
    paste0(category, " | ", cluster),
    label,
    paste0("formula: ", as.character(formula)[1]),
    paste0("contrast: ", contrast)
  )
  # Long names take two lines, so that they do not run under the legends
  row_labels <- vapply(rownames(mat), .wrap_title, "", width = 45, USE.NAMES = FALSE)
  ht <- ComplexHeatmap::Heatmap(
    mat,
    name = "Scaled\nleading-edge\nmean",
    col = circlize::colorRamp2(c(-5, 0, 5), c("#2166AC", "white", "#B2182B")),
    cluster_columns = FALSE,
    cluster_rows = FALSE,
    cluster_column_slices = FALSE,
    cluster_row_slices = FALSE,
    column_split = column_split,
    show_column_names = TRUE,
    column_names_rot = 90,
    column_names_max_height = grid::unit(20, "cm"),
    column_names_gp = grid::gpar(fontsize = 8),
    show_row_names = TRUE,
    row_labels = row_labels,
    row_names_gp = grid::gpar(fontsize = 7),
    row_names_max_width = grid::unit(20, "cm"),
    row_split = row_split,
    row_title = NULL,
    left_annotation = row_ha,
    top_annotation = top_ha,
    border = TRUE,
    column_title = .wrap_title(title_lines, 40),
    column_title_gp = grid::gpar(fontsize = 10, fontface = "bold")
  )
  lead_show <- vapply(rows$genes, function(genes) {
    genes <- genes[!is.na(genes) & nzchar(genes)]
    if (!length(genes)) return("")
    shown <- utils::head(genes, 8)
    out <- paste(shown, collapse = "/")
    if (length(genes) > 8L) out <- paste0(out, "/...")
    out
  }, character(1))
  table <- data.frame(
    pathway = gsub("\n", " ", rows$pathway, fixed = TRUE),
    NES = rows$NES,
    padj = rows$padj,
    leading_edge = lead_show,
    stringsAsFactors = FALSE
  )
  list(heatmap = ht, table = table)
}

.pathway_label_design <- function(de_results, label, pathway_results = NULL) {
  formula_i <- "~ Condition"
  contrast_i <- "(not set)"
  take <- function(df, col) {
    if (!is.data.frame(df) || !nrow(df)) return(NA_character_)
    if (!col %in% colnames(df) || !"label" %in% colnames(df)) return(NA_character_)
    vals <- unique(as.character(df[[col]][df$label == label]))
    vals <- vals[!is.na(vals) & nzchar(vals)]
    if (!length(vals)) return(NA_character_)
    vals[[1]]
  }
  f <- take(de_results, "formula")
  if (is.na(f)) f <- take(pathway_results, "formula")
  if (!is.na(f)) formula_i <- f
  ct <- take(de_results, "contrast")
  if (is.na(ct)) ct <- take(pathway_results, "contrast")
  if (!is.na(ct)) contrast_i <- ct
  list(formula = formula_i, contrast = contrast_i)
}

.pathway_comparison_subtitle <- function(label, design) {
  paste(
    label,
    paste0("formula: ", design$formula),
    paste0("contrast: ", design$contrast),
    sep = "\n"
  )
}

# comparison: one row of .comparisons_in()
.pathway_write_comparison_pdfs <- function(pathway_analysis_mainlist,
                                          comparison,
                                          de_results,
                                          sample_metadata,
                                          pwayoutdir,
                                          legacy,
                                          cp.font.size,
                                          colors) {
  lab <- comparison$label
  design <- .pathway_label_design(de_results, lab)
  subtitle <- .pathway_comparison_subtitle(lab, design)
  view <- .view_from_table(comparison, sample_metadata)
  if (is.null(pathway_analysis_mainlist)) pathway_analysis_mainlist <- list()

  # The file is opened with the first plot, because a PDF without pages cannot be read
  printer <- function(file, width, height) {
    open <- FALSE
    function(p) {
      if (is.null(p)) return(invisible(NULL))
      if (!open) grDevices::pdf(paste0(pwayoutdir, "/", file), width = width, height = height)
      open <<- TRUE
      print(p)
    }
  }
  print_summary <- printer("SummaryDotPlots.pdf", 8, 8)
  for (catname in names(pathway_analysis_mainlist)) {
    plot_table <- .pathway_category_plot_table(pathway_analysis_mainlist[[catname]])
    if (isTRUE(legacy)) {
      plots <- .pathway_summary_legacy_plots(plot_table, catname, comparison$up_label, comparison$down_label, cp.font.size)
      for (one in plots) print_summary(one)
    } else {
      print_summary(.pathway_summary_dotplot(.pathway_summary_keep(plot_table), catname, subtitle))
    }
  }
  while (!is.null(grDevices::dev.list())) grDevices::dev.off()

  if (!isTRUE(legacy)) {
    print_heatmap <- printer("LeadingEdgeMeanHeatmaps.pdf", 11, 8)
    for (catname in names(pathway_analysis_mainlist)) {
      plot_table <- .pathway_category_plot_table(pathway_analysis_mainlist[[catname]])
      kept <- .pathway_summary_keep(plot_table)
      if (is.null(kept) || !nrow(kept)) next
      for (cl in unique(as.character(kept$cluster))) {
        rows <- kept[as.character(kept$cluster) == cl, , drop = FALSE]
        entry <- pathway_analysis_mainlist[[catname]][[cl]]
        gseares <- if (is.data.frame(entry)) entry else entry$gseares
        de_sub <- de_results[de_results$label == lab & de_results$cluster == cl, , drop = FALSE]
        de_sub <- .add_sample_counts(de_sub, de_results, cl)
        one <- .pathway_leading_edge_heatmap(
          rows = .pathway_score_rows(rows, gseares),
          de_table = de_sub,
          sample_metadata = sample_metadata,
          formula = design$formula,
          contrast = design$contrast,
          view = view,
          label = lab,
          cluster = cl,
          category = catname,
          colors = colors
        )
        print_heatmap(one$heatmap)
      }
    }
    while (!is.null(grDevices::dev.list())) grDevices::dev.off()
  }
  invisible(NULL)
}

#' Rebuild GSEA figures for one comparison
#'
#' Summary dot plots and leading-edge heatmaps are not stored. This rebuilds
#' them from \code{pathway_results} for one comparison label. Pass
#' \code{de_results} and \code{sample_metadata} to rebuild heatmaps. Without
#' them, only summary dot plots are returned.
#'
#' @param pathway_results Flat GSEA table from \code{pathwayanalysis_crosscondition_module()}.
#' @param label Comparison label.
#' @param de_results Optional DE table. Required, with \code{sample_metadata}, for leading-edge heatmaps.
#' @param sample_metadata Optional sample table. Required, with \code{de_results}, for leading-edge heatmaps.
#' @param legacy If \code{TRUE}, each category is the previous positive and negative summary pair.
#' @param cp.font.size Axis text size for legacy summary plots.
#' @param colors Optional colors from the main run. See \code{plot_crosscondition_design_heatmaps()}.
#' @return A list with \code{summary} (one ggplot per category, or a named pair when \code{legacy = TRUE})
#'   and \code{heatmaps} (per category, per cluster: \code{heatmap} and \code{table}).
#' @export
pathway_comparison_figures <- function(pathway_results,
                                       label,
                                       de_results = NULL,
                                       sample_metadata = NULL,
                                       legacy = FALSE,
                                       cp.font.size = 5,
                                       colors = NULL) {
  if (!is.data.frame(pathway_results)) {
    stop("pathway_results must be a data.frame.", call. = FALSE)
  }
  label <- as.character(label)[1]
  sub <- pathway_results[as.character(pathway_results$label) == label, , drop = FALSE]
  design <- .pathway_label_design(de_results, label, pathway_results)
  subtitle <- .pathway_comparison_subtitle(label, design)
  comparison <- .comparisons_in(sub)[1, ]
  cats <- unique(as.character(sub$pathway_category))
  summary <- stats::setNames(vector("list", length(cats)), cats)
  heatmaps <- stats::setNames(vector("list", length(cats)), cats)
  make_heatmaps <- !isTRUE(legacy) && is.data.frame(de_results) && is.data.frame(sample_metadata)
  view <- if (make_heatmaps && nrow(sub)) .view_from_table(comparison, sample_metadata)
  if (make_heatmaps && is.null(colors)) colors <- .metadata_colors(.set_metadata_levels(sample_metadata))

  for (catname in cats) {
    cat_rows <- sub[as.character(sub$pathway_category) == catname, , drop = FALSE]
    clusters <- unique(as.character(cat_rows$cluster))
    cluster_list <- lapply(clusters, function(cl) {
      cat_rows[as.character(cat_rows$cluster) == cl, , drop = FALSE]
    })
    names(cluster_list) <- clusters
    plot_table <- .pathway_category_plot_table(cluster_list)
    if (isTRUE(legacy)) {
      summary[[catname]] <- .pathway_summary_legacy_plots(
        plot_table, catname, comparison$up_label, comparison$down_label, cp.font.size
      )
      heatmaps[[catname]] <- list()
      next
    }
    kept <- .pathway_summary_keep(plot_table)
    summary[[catname]] <- .pathway_summary_dotplot(kept, catname, subtitle)
    cluster_heats <- list()
    if (make_heatmaps && !is.null(kept) && nrow(kept)) {
      for (cl in unique(as.character(kept$cluster))) {
        rows <- kept[as.character(kept$cluster) == cl, , drop = FALSE]
        gseares <- cat_rows[as.character(cat_rows$cluster) == cl, , drop = FALSE]
        de_sub <- de_results[de_results$label == label & de_results$cluster == cl, , drop = FALSE]
        de_sub <- .add_sample_counts(de_sub, de_results, cl)
        cluster_heats[[cl]] <- .pathway_leading_edge_heatmap(
          rows = .pathway_score_rows(rows, gseares),
          de_table = de_sub,
          sample_metadata = sample_metadata,
          formula = design$formula,
          contrast = design$contrast,
          view = view,
          label = label,
          cluster = cl,
          category = catname,
          colors = colors
        )
      }
    }
    heatmaps[[catname]] <- cluster_heats
  }
  list(summary = summary, heatmaps = heatmaps)
}

#' GSEA analysis for cross condition DE analysis
#'
#' This function is a modular component of the scRNAseq pipeline. Perform GSEA analysis via the FGSEA package on the results of differential expression (DE) analysis for cross-condition comparison. Multiple conditions are supported. Plots and tables are saved.
#'
#' @param de_results harmonized data.frame from `scDAPP::de_across_conditions_module()`.
#' @param pathways data.frame, the output of `scDAPP::preppathways_pathwayanalysis_crosscondition_module()`
#' @param sample_metadata data.frame with sample names and conditions, same as in `scDAPP::de_across_conditions_module()`, see that function's documentation for description.
#' @param comps optional. The comparisons are read from `de_results`. A comps table with labels keeps only those comparisons.
#' @param pathway_padj_thres numeric, threshold for significance of pathway enrichment after multiple test correction
#' @param pwaycats UNTESTED CURRENTLY. character vector of msigdb pathways data.frame in gs_subcat to run.
#' @param workernum integer. number of CPUs. default = 1.
#' @param outdir_int string, directory to save pathways to. Will create a sub-directory called "pathwayanalysis_crosscondition" and save inside of there.
#' @param write_separate_tables T/F, default \code{TRUE}: also write one table per comparison, category and cluster (\code{pathwaytable.csv}), with the file names and columns of scDAPP v1.3.1. The joined table, which is always written, has all of it. The separate files are kept for scripts made for v1.3.1. Most users can set this to \code{FALSE}.
#' @param cp.font.size numeric. size of pathway name test in summary plots. larger than 5 will likely result in name overlap and unreadable plots, currently not easy to solve
#' @param pathway_seed integer, default 2022. Random seed set inside each
#'   parallel worker immediately before every `fgsea::fgsea()` call, so p-values
#'   and NES are reproducible between runs and do not depend on `workernum` or
#'   on the order in which workers pick up clusters.
#' @param colors Optional colors from the main run. See `plot_crosscondition_design_heatmaps()`.
#'
#' @return A list with `pathway_results`, a flat data.frame of significant
#'   pathways (one row per pathway, cluster, category, and comparison).
#'   Summary dot plots and leading-edge heatmaps are written to PDF under
#'   `outdir_int` and are not kept in memory. Rebuild them with
#'   `pathway_comparison_figures()`.
#' @export
#'
#' @examples
#' \dontrun{
#'
#'
#' # FIRST: run `scDAPP::de_across_conditions_module()`. the output object of that is used as the main input for this pathway analysis function.
#'
#' # SECOND: prep pathways before running
#' pathways <- scDAPP::preppathways_pathwayanalysis_crosscondition_module(species = species,
#' outdir_int = outdir_int)
#'
#' # THIRD: run the pathway analysis.
#' # see `scDAPP::de_across_conditions_module()` for a description of the sample_metadata and comps files.
#' pways_output_list <- pathwayanalysis_crosscondition_module(
#' de_results = de_results,
#' pathways = pathways,
#' sample_metadata = sample_metadata,
#' comps = comps,
#' workernum = 6,
#' outdir_int = outdir_int
#' )
#'
#' # Access the results table (also saved under outdir_int):
#' pathway_results <- pways_output_list$pathway_results
#' figs <- pathway_comparison_figures(
#'   pathway_results,
#'   label = pathway_results$label[1],
#'   de_results = de_results,
#'   sample_metadata = sample_metadata
#' )
#'
#' }
pathwayanalysis_crosscondition_module <- function(de_results,
                                                  pathways,
                                                  sample_metadata,
                                                  comps = NULL,
                                                  pathway_padj_thres,
                                                  pwaycats,
                                                  workernum,
                                                  outdir_int,
                                                  cp.font.size,
                                                  saving_algorithm = "qs2",
                                                  nthreads = 1L,
                                                  legacy = FALSE,
                                                  pathway_seed = 2022L,
                                                  colors = NULL,
                                                  write_separate_tables = TRUE
){
  
  
  require(fgsea)
  require(foreach)
  require(doParallel)
  require(parallel)
  
  if (!is.data.frame(de_results)) {
    stop("de_results must be a data.frame from de_across_conditions_module().", call. = FALSE)
  }
  comparisons <- .comparisons_in(de_results, comps)
  
  
  #   UPDATE DECEMBER 7 2023 deg.weight has been deprecated, we will stick with -log10pval * sign FC, but weight value can be modified for res before this
  #   if( missing(deg.weight) ){deg.weight <- 'pval'}
  #   if( !(deg.weight %in% c('auto', 'pval') ) ){
  #     stop('deg.weight must be either "auto" or "pval" ')
  #   }
  
  if( missing(cp.font.size) ) {
    
    #set font size
    # this is the best size, any bigger there will be overlap...
    cp.font.size <- 5
  }
  
  
  
  
  #### picking default categories
  # because hallmark is a "category" and rest are "subcategories", it is hard to make this automated
  # guess it may be possible if we set missing subcat as cat...
  # table( pathways[pathways$gs_subcat=='',"gs_cat"] )
  # for now hardcode these
  if(missing(pwaycats)){
    pwaycats <- c("HALLMARK", "GO_BP", "GO_MF", "GO_CC", "CP_REACTOME", "CP_KEGG", "TFT_GTRD", "TFT_TFT_Legacy")
  }
  
  if(missing(pathway_padj_thres)){
    pathway_padj_thres <- 0.1
  }
  if(missing(workernum)){
    workernum <- 1
  }
  
  
  ### pathway analysis for each condition comparison
  
  # for each condition comparison,
  # for each cluster
  # do pathway analysis and make plot
  
  
  
  
  
  # One set of workers for all comparisons and categories. Starting them takes seconds each time.
  cl <- .make_cluster(workernum, rscript_args = c("--no-init-file", "--no-site-file", "--no-environ"))
  on.exit(parallel::stopCluster(cl), add = TRUE)
  doParallel::registerDoParallel(cl)

  pathway_pieces <- list()

  for (compidx in seq_len(nrow(comparisons))) {
    
    lab <- comparisons$label[compidx]
    
    message(lab)
    
    de_sub <- de_results[de_results$label == lab, , drop = FALSE]
    clusters <- unique(de_sub$cluster)
    
    # Rank the genes of each cluster here, so that the workers need nothing but plain data.
    # Genes without a p-value (DESeq2 outliers) cannot be ranked.
    rankings <- lapply(clusters, function(clust) {
      res <- de_sub[de_sub$cluster == clust & !is.na(de_sub$weight), c("gene_symbol", "weight"), drop = FALSE]
      res <- res[order(res$weight, decreasing = TRUE), , drop = FALSE]
      stats::setNames(as.numeric(res$weight), res$gene_symbol)
    })
    
    pwayoutdir <- paste0(outdir_int, '/pathwayanalysis_crosscondition/', lab, '/')
    if( !dir.exists(pwayoutdir) ){ dir.create(pwayoutdir, recursive = T) }
    if (isTRUE(write_separate_tables)) .remove_old_tables(pwayoutdir, "^pathwaytable[.]csv$")
    
    
    ### loop thru pathway categories
    names(pwaycats) <- pwaycats
    
    pathway_analysis_mainlist <- lapply(pwaycats, function(pwaycat){
      
      message('\n\n', pwaycat, '\n\n')
      
      
      #get pways and genes in this category
      term2gene <- pathways[pathways$gs_subcat == pwaycat,c('gs_name', 'gene_symbol')]
      
      
      #pways as list for gsea
      pwayl = split(term2gene$gene_symbol, term2gene$gs_name)
      rm(term2gene)
      
      
      
      
      #pwayres_DE_across_conditions_per_cluster <- lapply(clusters, function(clust){
      pwayres_DE_across_conditions_per_cluster <- foreach(gl = rankings,
                                                          .packages = c('fgsea'),
                                                          .export = c('pathway_padj_thres', 'pathway_seed'),
                                                          .noexport = c('pathways', 'de_sub', 'de_results'),
                                                          .verbose = T) %dopar%
        {
          
          
          
          invisible(gc(full = T, reset = F, verbose = F))
          
          
          if (!length(gl)) return(NULL)
          
          ## run GSEA ##
          # multilevel first; unbalanced pathways come back with NA NES.
          # Seed each fgsea call inside the worker: PSOCK workers do not inherit
          # the main session's seed, and a per-worker seed would still depend on
          # task scheduling and workernum.
          set.seed(pathway_seed)
          gseares <- fgsea::fgsea(pathways=pwayl, stats=gl, nproc = 1)
          
          invisible(gc(full = T, reset = F, verbose = F))
          
          gseares <- as.data.frame(gseares)
          
          # redo only pathways whose NES is NA, with 10,000 simple permutations. The first try used 1,000.
          na_ids <- gseares$pathway[is.na(gseares$NES)]
          if (length(na_ids)) {
            set.seed(pathway_seed)
            redo <- fgsea::fgsea(
              pathways = pwayl[na_ids],
              stats = gl,
              nPermSimple = 10000,
              nproc = 1
            )
            redo <- as.data.frame(redo)
            gseares <- rbind(
              gseares[!gseares$pathway %in% na_ids, , drop = FALSE],
              redo
            )
            invisible(gc(full = T, reset = F, verbose = F))
          }
          
          #clean env
          rm(gl)
          
          gseares <- gseares[, c("pathway", "pval", "padj", "log2err", "ES", "NES", "size", "leadingEdge"), drop = FALSE]
          
          # BH across the whole category, not the redo subset
          gseares$padj <- p.adjust(gseares$pval, method = "BH", n = length(pwayl))
          
          #ensure no NAs are kept
          gseares <- gseares[complete.cases(gseares[,1:7]),,drop=F]
          
          #order by NES
          gseares <- gseares[order(gseares$NES, decreasing = T),]
          
          #apply cutoff of pathway_padj_thres
          gseares <- gseares[gseares$padj < pathway_padj_thres, ,drop=F]
          
          #select pathways with more than just 1 gene in the list
          gseares <- gseares[gseares$size > 2,,drop=F]
          
          #skip if no significant results
          if( nrow(gseares)==0){ return() }

          return(list(gseares = gseares))
          
          
          
          
        } #per-cluster loop for this pathway category loop end
      
      names(pwayres_DE_across_conditions_per_cluster) <- clusters
      
      
      return(pwayres_DE_across_conditions_per_cluster)
      
    }) #per-pathway category loop end
    
    
    
    
    ### remove all NULLS (clusters with no pathways)
    
    # remove null categories, ie entire category had no significant pathways
    
    #recursively set all missing to 0
    pathway_analysis_mainlist = lapply(pathway_analysis_mainlist, function(pwayres_cats){
      
      pwayres_cats <- lapply(pwayres_cats, function(pwayres_clusts){
        pwayres_clusts[lengths(pwayres_clusts) > 0]
      })
      
      pwayres_cats[lengths(pwayres_cats) > 0]
      
      
    })
    
    #remove any missing categories
    pathway_analysis_mainlist <- pathway_analysis_mainlist[lengths(pathway_analysis_mainlist)>0]
    
    
    invisible(gc(full = T, reset = F, verbose = F))
    
    
    #save pway analysis for this comparison
    
    # loop over this new pwayruns, since some categories theoretically don't have any enriched though unlikely
    pwayruns <- names(pathway_analysis_mainlist)
    
    
    #for each category, get clster res in that cateogry,
    # for each cluster, save the up/down csv and plots
    invisible(
      finalpwayouts <- lapply(pwayruns, function(pwaycat){
        
        
        
        # message(pwaycat)
        
        
        subcatout <- paste0(pwayoutdir, '/', pwaycat, '/')
        
        # dir.create(subcatout) --> do this with recursive later, maybe prevent even making it if all don't work
        
        clustres <- pathway_analysis_mainlist[[pwaycat]]
        
        clusters <- names(clustres)
        
        
        #for each cluster, get up/down csv, up/dwon plot, and save
        numpways <- lapply(clusters, function(clust){
          
          
          
          
          pwayres_DE_across_conditions_per_cluster <- clustres[[clust]]
          
          
          
          if(is.null(pwayres_DE_across_conditions_per_cluster)){return()}
          
          gseares <- pwayres_DE_across_conditions_per_cluster$gseares
          
          #save CSVs
          
          subcatout_clustdir <- paste0(subcatout, '/', .file_name(clust), '/')
          
          if (isTRUE(write_separate_tables) || isTRUE(legacy)) .make_dir(subcatout_clustdir)
          
          
          #upcsv
          subcatout_clustdir_gseares <- paste0(subcatout_clustdir, '/pathwaytable.csv')
          
          #gseares, leading edge needs to be adjusted...
          gseares$leadingEdge <- sapply(gseares$leadingEdge, function(x){ paste(x, collapse = '/') })
          
          if (isTRUE(write_separate_tables)) write.csv(gseares, subcatout_clustdir_gseares, quote = F, row.names = F)

          if (isTRUE(legacy)) {
            dp <- .pathway_cluster_dotplot(
              .pathway_cluster_plot_frame(pwayres_DE_across_conditions_per_cluster$gseares),
              cp.font.size
            )
            if (!is.null(dp)) {
              dot_pdf <- paste0(subcatout_clustdir, "/dotplot_toppathways.pdf")
              grDevices::pdf(dot_pdf)
              print(dp)
              while (!is.null(grDevices::dev.list())) grDevices::dev.off()
            }
            rm(dp)
          }
          
          nrow(gseares)
          
          
          
          
          
          
          
        } ) # close clusters lapply
        
        
      }) # close saving loop for all categories
      
    ) # close invisible wrap around lapply
    
    
    
    
    
    
    
    
    
    
    ### close any open devices
    while (!is.null(dev.list()))  dev.off()
    
    
    
    
    .pathway_write_comparison_pdfs(
      pathway_analysis_mainlist = pathway_analysis_mainlist,
      comparison = comparisons[compidx, ],
      de_results = de_results,
      sample_metadata = sample_metadata,
      pwayoutdir = pwayoutdir,
      legacy = legacy,
      cp.font.size = cp.font.size,
      colors = if (is.null(colors)) .metadata_colors(.set_metadata_levels(sample_metadata)) else colors
    )

    one_list <- stats::setNames(list(pathway_analysis_mainlist), lab)
    piece <- .flatten_pathway_gsea_results(comparisons[compidx, , drop = FALSE], one_list)
    pathway_pieces[[length(pathway_pieces) + 1L]] <- piece
    rm(pathway_analysis_mainlist, one_list, piece)
    invisible(gc(full = TRUE, reset = FALSE, verbose = FALSE))
  }

  rm(pathways)
  invisible(gc(full = TRUE, reset = FALSE, verbose = FALSE))

  if (!length(pathway_pieces)) {
    pathway_results <- .pathway_results_empty()
  } else {
    pathway_results <- dplyr::bind_rows(pathway_pieces)
  }
  want <- c(
    "label", "c0", "c1", "formula", "contrast", "up_label", "down_label", "cluster", "pathway_category",
    "pathway", "pval", "padj", "log2err", "ES", "NES", "size", "leadingEdge"
  )
  pathway_results <- pathway_results[, intersect(want, colnames(pathway_results)), drop = FALSE]

  pwayoutdir <- paste0(outdir_int, "/pathwayanalysis_crosscondition/")
  if (!dir.exists(pwayoutdir)) dir.create(pwayoutdir, recursive = TRUE)
  utils::write.csv(
    pathway_results,
    file.path(pwayoutdir, "pathway_results.csv"),
    quote = FALSE,
    row.names = FALSE
  )

  DE_pathways_plot_objects_list_file <- scdapp_object_path(
    paste0(pwayoutdir, "/DE_pathways_plot_objects_list"),
    saving_algorithm
  )
  write_scdapp_object(
    list(pathway_results = pathway_results),
    DE_pathways_plot_objects_list_file,
    saving_algorithm = saving_algorithm,
    nthreads = nthreads
  )

  return(list(pathway_results = pathway_results))


}

#' Legacy cross-condition GSEA plots
#'
#' Runs the same fgsea fit as \code{pathwayanalysis_crosscondition_module()}
#' and writes the previous figures to PDF: a separate summary dot plot for
#' positive and negative NES, plus a per-cluster \code{dotplot_toppathways.pdf}.
#' Leading-edge mean heatmaps are not written. Plot objects are not returned.
#' Rebuild the legacy summary plots with
#' \code{pathway_comparison_figures(legacy = TRUE)}. Each category is then a
#' list of two ggplots named \code{c1} and \code{c0}. Either element is
#' \code{NULL} when that direction has no pathways.
#'
#' @inheritParams pathwayanalysis_crosscondition_module
#' @return The same list as \code{pathwayanalysis_crosscondition_module()}.
#' @export
pathwayanalysis_crosscondition_legacy <- function(de_results,
                                                  pathways,
                                                  sample_metadata,
                                                  comps = NULL,
                                                  pathway_padj_thres,
                                                  pwaycats,
                                                  workernum,
                                                  outdir_int,
                                                  cp.font.size,
                                                  saving_algorithm = "qs2",
                                                  nthreads = 1L,
                                                  pathway_seed = 2022L,
                                                  write_separate_tables = TRUE) {
  cl <- match.call()
  cl[[1L]] <- quote(pathwayanalysis_crosscondition_module)
  cl$legacy <- TRUE
  eval(cl, parent.frame())
}












#' Overrepresentation analysis for cross condition pathway analysis
#'
#' This function is a modular component of the scRNAseq pipeline. Perform OverRepresentation Analysis (ORA) via the ClusterProfiler package on the results of differential expression (DE) analysis for cross-condition comparison. Multiple conditions are supported. ClusterProfiler objects and tables are saved.
#'
#' @param de_results harmonized data.frame from `scDAPP::de_across_conditions_module()`.
#' @param pathways data.frame, the output of `scDAPP::preppathways_pathwayanalysis_crosscondition_module()`
#' @param sample_metadata data.frame with sample names and conditions, same as in `scDAPP::de_across_conditions_module()`, see that function's documentation for description.
#' @param comps optional. The comparisons are read from `de_results`. A comps table with labels keeps only those comparisons.
#' @param pathway_padj_thres numeric, threshold for significance of pathway enrichment after multiple test correction, passed to qvalueCutoff in `clusterProfiler::enricher`
#' @param pwaycats UNTESTED CURRENTLY. character vector of msigdb pathways data.frame in gs_subcat to run.
#' @param workernum integer. number of CPUs. default = 1.
#' @param outdir_int string, directory to save pathways to. Will create a sub-directory called "overrepresentation_pathway_analysis" and save inside of there.
#' @param write_separate_tables T/F, default \code{TRUE}: also write one table per comparison, category and cluster (\code{significantpathways_<cluster>.csv}), with the file names and columns of scDAPP v1.3.1. The joined table, which is always written, has all of it. The separate files are kept for scripts made for v1.3.1. Most users can set this to \code{FALSE}.
#'
#' @return Flat `ora_results` data.frame (pathway x cluster x category x comparison x direction), as in
#'   \code{ora_results.csv}.
#' @export
#'
#' @examples
#' \dontrun{
#'
#'
#' # FIRST: run `scDAPP::de_across_conditions_module()`. the output object of that is used as the main input for this pathway analysis function.
#'
#' # SECOND: prep pathways before running
#' pathways <- scDAPP::preppathways_pathwayanalysis_crosscondition_module(species = species,
#' outdir_int = outdir_int)
#'
#' # THIRD: run the pathway analysis.
#' # see `scDAPP::de_across_conditions_module()` for a description of the sample_metadata and comps files.
#' pways_output_list <- scDAPP::ORA_crosscondition_module(
#' de_results = de_results,
#' pathways = pathways,
#' sample_metadata = sample_metadata,
#' comps = comps,
#' workernum = 6,
#' outdir_int = outdir_int
#' )
#'
#' # Access the output files
#' # note that all results will be saved to outdir_int.
#' ora_results <- ORA_crosscondition_module(...)
#' subset(ora_results, label == "KO1_vs_Control")
#'
#' }
ORA_crosscondition_module <- function(de_results,
                                      pathways,
                                      sample_metadata,
                                      comps = NULL,
                                      crossconditionDE_padj_thres = NULL,
                                      crossconditionDE_lfc_thres = NULL,
                                      crossconditionDE_min.pct = NULL,
                                      pathway_padj_thres,
                                      pwaycats,
                                      workernum,
                                      outdir_int,
                                      saving_algorithm = "qs2",
                                      nthreads = 1L,
                                      write_separate_tables = TRUE
){
  
  
  require(clusterProfiler)
  require(foreach)
  require(doParallel)
  require(parallel)
  
  if (!is.data.frame(de_results)) {
    stop("de_results must be a data.frame from de_across_conditions_module().", call. = FALSE)
  }
  comparisons <- .comparisons_in(de_results, comps)
  
  
  
  
  
  thresholds <- crosscondition_de_threshold_defaults(
    !"qvalue_bonferroni" %in% names(de_results),   # only the tables of single-cell mode have it
    crossconditionDE_padj_thres, crossconditionDE_lfc_thres, crossconditionDE_min.pct
  )
  
  
  #### picking default categories
  # for now hardcode these
  if(missing(pwaycats)){
    # pwaycats <- c("HALLMARK", "GO_BP", "GO_MF", "GO_CC", "CP_REACTOME", "CP_KEGG", "TFT_GTRD", "TFT_TFT_Legacy")
    pwaycats <- c("HALLMARK", "GO_BP", "GO_MF", "GO_CC", "CP_REACTOME", "CP_KEGG", "TFT_GTRD", "TFT_TFT_Legacy")
  }
  
  if(missing(pathway_padj_thres)){
    pathway_padj_thres <- 0.1
  }
  if(missing(workernum)){
    workernum <- 1
  }
  
  
  ### pathway analysis for each condition comparison
  
  # for each condition comparison,
  # for each cluster
  # do pathway analysis and make plot
  
  
  
  
  
  cl <- .make_cluster(workernum, rscript_args = c("--no-init-file", "--no-site-file", "--no-environ"))
  on.exit(parallel::stopCluster(cl), add = TRUE)
  doParallel::registerDoParallel(cl)
  
  pathway_analysis_mainlist_comps <- lapply(seq_len(nrow(comparisons)), function(compidx){
    
    up_label <- comparisons$up_label[compidx]
    down_label <- comparisons$down_label[compidx]
    lab <- comparisons$label[compidx]
    
    message(lab)
    
    de_sub <- de_results[de_results$label == lab, , drop = FALSE]
    clusters <- unique(de_sub$cluster)
    
    # Same DEG rules as de_across_conditions_module / count_crosscondition_degs. Picked here, so that
    # the workers need nothing but plain data.
    sig <- filter_significant_de_results(
      de_sub, thresholds$padj, thresholds$lfc, thresholds$min_pct
    )[c("cluster", "gene_symbol", "logFC")]
    # The background: genes that could have been found, which are those tested in the cluster
    tested <- split(as.character(de_sub$gene_symbol), factor(de_sub$cluster, levels = clusters))
    
    pwayoutdir <- paste0(outdir_int, '/overrepresentation_pathway_analysis/', lab, '/')
    if (isTRUE(write_separate_tables)) {
      .make_dir(pwayoutdir)
      .remove_old_tables(pwayoutdir, "^significantpathways_.*[.]csv$")
    }
    
    
    ### loop thru pathway categories
    names(pwaycats) <- pwaycats
    
    pathway_analysis_mainlist <- lapply(pwaycats, function(pwaycat){
      
      message('\n\n', pwaycat, '\n\n')
      
      
      #get pways and genes in this category
      term2gene <- pathways[pathways$gs_subcat == pwaycat,c('gs_name', 'gene_symbol')]
      
      
      
      #pwayres_DE_across_conditions_per_cluster <- lapply(clusters, function(clust){
      pwayres_DE_across_conditions_per_cluster <- foreach(clust = clusters, universe = tested,
                                                          .packages = c('clusterProfiler'),
                                                          .export = c('sig', 'pathway_padj_thres', 'up_label', 'down_label'),
                                                          .noexport = c('pathways', 'de_sub', 'de_results'),
                                                          .verbose = T) %dopar%
        {
          
          
          
          invisible(gc(full = T, reset = F, verbose = F))
          
          
          ## split by lfc sign and run ##
          sign_nums <- c(1, -1)
          ts <- 1 #test
          signres_l <- lapply(sign_nums, function(ts){
            
            subres <- sig[sig$cluster == clust & sign(sig$logFC) == ts, , drop = FALSE]
            
            
            
            #important, select min num genes; let's say 7 genes min for good luck
            if(nrow(subres) < 7){
              return()
            }
            
            
            ## if not, we can proceed with clusterProfiler
            genenames <- subres$gene_symbol
            
            
            
            
            # NULL if no gene is in any pathway. An error in one cluster does not stop the others.
            ora_res <- tryCatch(
              clusterProfiler::enricher(
                genenames,
                universe = universe,
                TERM2GENE = term2gene,
                qvalueCutoff = pathway_padj_thres,
                pvalueCutoff = 1
              ),
              error = function(e) NULL
            )
            ora_res <- as.data.frame(ora_res)
            if(nrow(ora_res) == 0){return()}
            
            
            # add a direction column
            ora_res$Direction <- ifelse(ts == 1, up_label, down_label)
            
            
            
            return(ora_res)
            
          })
          
          
          
          #remove empty res
          signres_l <- signres_l[lengths(signres_l) > 0]
          
          if(length(signres_l) == 0){return()} # if there are just no pathways, return null
          
          signres <- dplyr::bind_rows(signres_l)
          
          
          #return the result table and the plot
          return(signres)
          
          
          
          
        } #per-cluster loop for this pathway category loop end
      
      names(pwayres_DE_across_conditions_per_cluster) <- clusters
      
      
      return(pwayres_DE_across_conditions_per_cluster)
      
    }) #per-pathway category loop end
    
    
    
    
    ### remove all NULLS (clusters with no pathways)
    
    # remove null categories, ie entire category had no significant pathways
    
    #recursively set all missing to 0
    pathway_analysis_mainlist = lapply(pathway_analysis_mainlist, function(pwayres_cats){
      
      pwayres_cats <- lapply(pwayres_cats, function(pwayres_clusts){
        pwayres_clusts[lengths(pwayres_clusts) > 0]
      })
      
      pwayres_cats[lengths(pwayres_cats) > 0]
      
      
    })
    
    #remove any missing categories
    pathway_analysis_mainlist <- pathway_analysis_mainlist[lengths(pathway_analysis_mainlist)>0]
    
    
    invisible(gc(full = T, reset = F, verbose = F))
    
    
    #save pway analysis for this comparison
    
    # loop over this new pwayruns, since some categories theoretically don't have any enriched though unlikely
    pwayruns <- names(pathway_analysis_mainlist)
    
    
    #for each category, get clster res in that cateogry,
    # for each cluster, save the up/down csv and plots
    invisible(
      finalpwayouts <- lapply(pwayruns, function(pwaycat){
        
        
        
        # message(pwaycat)
        
        
        subcatout <- paste0(pwayoutdir, '/', pwaycat, '/')
        
        # dir.create(subcatout) --> do this with recursive later, maybe prevent even making it if all don't work
        
        clustres <- pathway_analysis_mainlist[[pwaycat]]
        
        clusters <- names(clustres)
        
        
        #for each cluster, get csv and save
        numpways <- lapply(clusters, function(clust){
          
          
          
          
          pwayres_DE_across_conditions_per_cluster <- clustres[[clust]]
          
          
          
          if(is.null(pwayres_DE_across_conditions_per_cluster)){return()}
          
          #this is the table
          signres <- pwayres_DE_across_conditions_per_cluster
          
          #save csv
          if (isTRUE(write_separate_tables)) {
            .make_dir(subcatout)
            write.csv(signres, paste0(subcatout, '/significantpathways_', .file_name(clust), '.csv'), quote = F, row.names = F)
          }
          
          
          
          
          nrow(signres)
          
          
          
          
          
          
          
        } ) # close clusters lapply
        
        
      }) # close saving loop for all categories
      
    ) # close invisible wrap around lapply
    
    
    
    
    
    
    
    
    
    
    ### close any open devices
    while (!is.null(dev.list()))  dev.off()
    
    
    
    
    return(pathway_analysis_mainlist)
    
    
  }) # close cross condition lapply
  
  
  names(pathway_analysis_mainlist_comps) <- comparisons$label
  
  
  
  
  #remove big objects
  rm(pathways)
  invisible(gc(full = T, reset = F, verbose = F))
  
  
  
  
  ora_results <- .flatten_ora_results(comparisons, pathway_analysis_mainlist_comps)

  pwayoutdir <- paste0(outdir_int, '/overrepresentation_pathway_analysis/')
  .make_dir(pwayoutdir)
  data.table::fwrite(ora_results, file.path(pwayoutdir, "ora_results.csv"), na = "NA")
  DE_pathways_plot_objects_list_file <- scdapp_object_path(
    paste0(pwayoutdir, '/DE_ORA_list_object'),
    saving_algorithm
  )

  write_scdapp_object(
    list(
      comps = comparisons,
      de_results = de_results,
      ora_results = ora_results
    ),
    DE_pathways_plot_objects_list_file,
    saving_algorithm = saving_algorithm,
    nthreads = nthreads
  )

  return(ora_results)
  
  
}

















#' Compositional analysis comparing proportional abundnace across conditions for integrated Seurat objects
#'
#' This is a modular component of the scDAPP scRNAseq pipeline. Perform compositional analysis across conditions to compare the proportion of cell types. Supports multiple condtions (A vs B vs C). Supports "pseudobulk" replicate-aware analysis as implemented in the propeller test with arcsin transformation, as recommended by Simmons 2022 (https://doi.org/10.1101/2022.02.04.479123). When \code{comps$formula} includes an intercept random effect such as \code{(1|Patient)}, paired testing uses limma \code{duplicateCorrelation} with blocked \code{lmFit}. Alternatively supports old-school, non-replicate aware chisq test as implemented by the `prop.test()` function.
#'
#' @param sobjint integrated Seurat object. Metadata should have two columns: "Condition" corresponding to the A vs B conditions to compare across, and "Code" corresponding to sample / replicate names. A third column for clusters or celltypes should also be in the metadata and the name of that column will be passed to the `grouping_variable` parameter.
#' @param comps data.frame with one comparison per row, as in `de_across_conditions_module()`. Formulas with \code{(1|var)} enable paired / blocked propeller.
#' @param sample_metadata data.frame with Sample, Condition, Code, and any covariates (including random-effect block columns) in `comps$formula`.
#' @param outdir_int string, path to save results to. Will create a sub-directory called "compositional_proportion_analysis" and save inside of there.
#' @param grouping_variable string, column name of identity in Seurat object meta.data to stratify DE by. For example, clusters or celltype. Will perform A vs B DE in each of these groupings. Default is "seurat_clusters"
#' @param compositional_test string, which test to use, either "propeller" or "chisq"; will use chisq if not set and issue a warning
#' @param fill_barplots T/F, whether to "fill" the annotation barplots on the side of the heatmap, normalizing to 1; default = T
#' @param write_separate_tables T/F, default \code{TRUE}: also write one table per comparison (\code{CompositionAnalysis.csv}), with the file names and columns of scDAPP v1.3.1. The joined table, which is always written, has all of it. The separate files are kept for scripts made for v1.3.1. Most users can set this to \code{FALSE}.
#'
#' @return A list with `composition_results` (flat data.frame: one row per cluster x comparison, as in
#'   \code{composition_results.csv}; `BaselineProp` is the share of the cluster in all compared cells),
#'   `composition_plots` (named list of per-comparison ComplexHeatmap objects), and
#'   `globalcomposition` (cell counts and proportion tables).
#' @export
#'
#' @examples
#' \dontrun{
#'
#'
#' # `sample_metadata` looks like this:
#' Sample,Condition,Code
#' SampleXYZ1,Control,Control1
#' SampleXYZ2,Control,Control2
#' SampleABC1,KO1,KO1_1
#' SampleABC2,KO1,KO1_2
#' SampleJKL1,KO2,KO2_1
#' SampleJKL2,KO2,KO2_1
#'
#'
#' # `comps` looks like this:
#' c1,c2
#' KO1,Control
#' KO2,Control
#' KO1,K2
#'
#'
#' ## Run the analysis ##
#' comp_result <- compositional_analysis_module(sobjint,
#' comps,
#' sample_metadata,
#' outdir_int,
#' grouping_variable,
#' compositional_test = 'propeller')
#'
#' # Flat table for one comparison:
#' subset(comp_result$composition_results, label == "KO1_vs_Control")
#' # Heatmap for that comparison:
#' comp_result$composition_plots$KO1_vs_Control
#'
#' #Get some global information including cell numbers, proportions
#' # table of cell numbers
#' comp_result$globalcomposition$cellstab
#'
#' #table of cell proportions, ie the table above with each column divided by column sum
#' comp_result$globalcomposition$proptab
#'
#' #heatmap of cell proportions, without any statistical testing
#' comp_result$globalcomposition$hmprop
#' }
#'
compositional_analysis_module <- function(sobjint,
                                          comps,
                                          sample_metadata,
                                          outdir_int,
                                          grouping_variable,
                                          compositional_test,
                                          fill_barplots,
                                          write_separate_tables = TRUE
){

  require(ComplexHeatmap)
  require(circlize)
  require(speckle) #package with propeller test

  if(missing(grouping_variable)){grouping_variable = "seurat_clusters"}
  if(missing(compositional_test)){.warn("No compositional test selected, will use chisq test"); compositional_test = 'chisq'}
  if(missing(fill_barplots)){fill_barplots = T}

  # What each row compares, and which samples and directions belong to it
  resolved <- .resolve_comparisons(comps, sample_metadata, identical(compositional_test, "propeller"))
  if (identical(compositional_test, "propeller")) .check_pairing(resolved)
  comps <- resolved$comps
  sample_metadata <- resolved$sample_metadata
  colors <- .metadata_colors(sample_metadata, sobjint@misc$scDAPP_colors)

  outdir_comp <- paste0(outdir_int, '/compositional_proportion_analysis/')
  .make_dir(outdir_comp)

  ### get the composition table

  #num cells per cluster table
  md <- sobjint@meta.data
  cellstab <- table(md[,grouping_variable], md$Code)



  #prop table, divide num cells by total cells for each samp
  # ensure no div by zero; keep a one-sample result as a matrix
  if (ncol(cellstab)) {
    keep_samp <- Matrix::colSums(cellstab) > 0 & colnames(cellstab) %in% sample_metadata$Code
    keep_samp[is.na(keep_samp)] <- FALSE
    cellstab2 <- cellstab[, keep_samp, drop = FALSE]
    sample_metadata <- sample_metadata[match(colnames(cellstab2), sample_metadata$Code), , drop = FALSE]
  } else {
    cellstab2 <- cellstab
    sample_metadata <- sample_metadata[0, , drop = FALSE]
  }
  if (ncol(cellstab2)) {
    proptab <- t(t(cellstab2) / Matrix::colSums(cellstab2))
  } else {
    proptab <- cellstab2
  }

  # A flat or empty table has no two distinct breaks for a red ramp.
  prop_max <- suppressWarnings(max(proptab, na.rm = TRUE))
  if (!is.finite(prop_max) || prop_max <= 0) prop_max <- 1
  col_fun <- circlize::colorRamp2(c(0, prop_max), c("white", "red"))

  hmprop <- NULL
  if (nrow(proptab) > 0 && ncol(proptab) > 0) {
    hmprop <- ComplexHeatmap::Heatmap(proptab, name = "Proportion", col = col_fun,
                                      rect_gp = gpar(col = "black", lwd = 0.1),
                                      border_gp = gpar(col = "black", lwd = 1),
                                      column_split = sample_metadata$Condition,
                                      column_title_rot = .group_name_rot(sample_metadata$Condition),
                                      column_names_max_height = unit(20, "cm"),
                                      cluster_rows = T, cluster_columns = F,
                                      cell_fun = .write_in_cells(proptab))
  }



  ## save global tables/heatmap
  cellnumfile <- paste0(outdir_comp, '/NumberCells.csv')
  write.csv(cellstab, cellnumfile, quote = F)

  cellpropfile <- paste0(outdir_comp, '/ProportionCells.csv')
  write.csv(proptab, cellpropfile, quote = F)

  hmprop_file <- paste0(outdir_comp, '/HeatmapProportions.pdf')
  if (!is.null(hmprop)) {
    pdf(hmprop_file, height = .composition_fig_height(proptab), width = 7)
    print(hmprop)
    dev.off()
  }


  # proplong <- reshape2::melt(proptab)
  # proplong$Var1 <- factor(proplong$Var1, levels = str_sort(unique(proplong$Var1), numeric = T))

  # ggplot(proplong, aes(Var1, value, fill=Var2))+
  #   geom_col(position = 'fill')





  #for each comparison, do the compositional analysis

  composition_comps <- lapply(resolved$rows, function(row) {

    lab <- row$label
    view <- row$view
    message(lab)

    # the samples that are compared, in plotting order
    shown <- view$samples[view$samples$Code %in% colnames(proptab), , drop = FALSE]
    empty <- setdiff(levels(shown$group), as.character(shown$group))
    if (length(empty)) {
      .warn(
        "Skipping composition for comparison '", lab, "': no samples left in ",
        paste(empty, collapse = ", "), ".",
        call. = FALSE
      )
      return(NULL)
    }
    column_split <- if (nlevels(shown$group) > 1L) shown$group else NULL
    two_colors <- .side_colors(view, colors)

    ### use propeller if multiple samples ###

    if(compositional_test == 'propeller'){
      md <- sobjint@meta.data
      simple <- !length(row$random) && view$two_sided && .propeller_use_simple_wrapper(row$fixed, sample_metadata)
      # a plain comparison of two groups uses speckle's own function
      codes <- if (simple) shown$Code else sample_metadata$Code
      md <- md[md$Code %in% codes, ]
      cluster_of_cell <- factor(
        md[, grouping_variable],
        levels = stringr::str_sort(unique(md[, grouping_variable]), numeric = TRUE)
      )
      sample_of_cell <- factor(as.character(md$Code), levels = codes)

      if (simple) {
        pres <- speckle::propeller(
          clusters = cluster_of_cell,
          sample = sample_of_cell,
          group = factor(as.character(md$Condition), levels = c(view$up, view$down)),
          transform = 'asin'
        )
      } else {
        prop.list <- speckle::getTransformedProps(
          clusters = cluster_of_cell, sample = sample_of_cell, transform = "asin"
        )
        # a sample without any cells is not in the table, so a group may be missing here too
        design <- stats::model.matrix(row$fixed, sample_metadata)
        weights <- .estimable_contrast(design, row$weights)
        if (is.null(weights)) {
          .warn("Skipping composition for comparison '", lab, "': its samples cannot give this comparison.", call. = FALSE)
          return(NULL)
        }
        block <- if (length(row$random)) sample_metadata[[row$random]]
        pres <- .propeller_ttest(prop.list, design[, names(weights), drop = FALSE], weights, block)
        pres <- .propeller_add_means(pres, prop.list$Proportions, view)
        compared <- table(cluster_of_cell[sample_of_cell %in% shown$Code])
        pres$BaselineProp.Freq <- as.numeric(compared[rownames(pres)]) / sum(compared)
      }
      pres <- .propeller_format_pres(pres, view)

      #subset table of proportions
      comp_proptab <- proptab[, shown$Code, drop = FALSE]

      # Heatmap rows are clusters that match the proportion table. Statistics
      # keep every propeller cluster, including ones absent from this table.
      cluster_ids <- as.character(pres$BaselineProp.clusters)
      hit <- match(cluster_ids, rownames(comp_proptab))
      keep <- !is.na(hit)
      pres$BaselineProp.clusters <- cluster_ids
      sig <- !is.na(pres$P.Value) & pres$P.Value < 0.05
      pres$BaselineProp.clusters[sig] <- paste0("* ", pres$BaselineProp.clusters[sig], " *")

      hmprop_comp <- NULL
      if (any(keep)) {
        comp_hm <- comp_proptab[hit[keep], , drop = FALSE]
        rownames(comp_hm) <- pres$BaselineProp.clusters[keep]
        bar <- if (view$two_sided) {
          .composition_bar_annotation_matrix(.composition_group_means(comp_hm, view), fill = fill_barplots)
        } else {
          pres$Tstatistic[keep]
        }
        hmprop_comp <- .composition_proportion_heatmap(
          comp_hm, bar, column_split, col_fun, if (view$two_sided) two_colors
        )
      } else {
        .warn(
          "Skipping composition heatmap for comparison '", lab,
          "': no clusters matched the proportion table.",
          call. = FALSE
        )
      }

      compres <- pres

    } else{



      # if no replicates, use prop.test (formula ignored)
      c0 <- row$c0
      c1 <- row$c1

      md <- sobjint@meta.data
      md <- md[md$Condition %in% c(c0, c1), ]
      cells_condtab <- table(md[, grouping_variable], md$Condition)

      tots <- table(md$Condition)
      c1tot <- unname(tots[as.character(c1)])
      c0tot <- unname(tots[as.character(c0)])
      if (length(c1tot) != 1L || length(c0tot) != 1L ||
          is.na(c1tot) || is.na(c0tot) || c1tot == 0 || c0tot == 0) {
        .warn(
          "Skipping composition for comparison '", lab,
          "': one condition has no cells.",
          call. = FALSE
        )
        return(NULL)
      }
      if (!all(c(as.character(c1), as.character(c0)) %in% colnames(cells_condtab))) {
        .warn(
          "Skipping composition for comparison '", lab,
          "': condition columns are missing from the cell counts.",
          call. = FALSE
        )
        return(NULL)
      }

      cells_condtab <- cells_condtab[, c(as.character(c1), as.character(c0)), drop = FALSE]

      #remove all zero clusters; one remaining cluster must stay a matrix
      keep_cl <- Matrix::rowSums(cells_condtab) > 0
      keep_cl[is.na(keep_cl)] <- FALSE
      cells_condtab <- cells_condtab[keep_cl, , drop = FALSE]
      if (!nrow(cells_condtab)) {
        .warn(
          "Skipping composition for comparison '", lab,
          "': no cluster has cells in c0 or c1.",
          call. = FALSE
        )
        return(NULL)
      }


      #in each cluster, calculate proportion of c1 and c2 from overall c1 and c2, then compare with prop.test
      clust_proptest_res <- lapply(seq_len(nrow(cells_condtab)), function(i){

        clust <- rownames(cells_condtab)[i]

        #get this clusters' props
        vec <- cells_condtab[i,,drop=F]

        x = c(vec[1, 1], vec[1, 2])
        n = c(c1tot, c0tot)

        pt <- suppressWarnings(prop.test(x = x, n = n))

        ptdf <- data.frame(cluster = clust,
                           c1prop = pt$estimate[1],
                           c0prop = pt$estimate[2],
                           PropRatio = pt$estimate[1] / pt$estimate[2],
                           difference = pt$estimate[1] - pt$estimate[2],
                           p = pt$p.value,
                           BaselineProp = sum(x) / sum(n),
                           row.names = NULL)


      })




      #make results to data.frame
      clust_proptest_resdf <- dplyr::bind_rows(clust_proptest_res)

      #add FDR
      clust_proptest_resdf$FDR <- p.adjust(clust_proptest_resdf$p, method = "BH")

      #sort by directional pvalue?
      # dirpval <- -log1p(clust_proptest_resdf$p) * sign(clust_proptest_resdf$difference)
      # dirpval <- order(dirpval, decreasing = T)
      # clust_proptest_resdf <- clust_proptest_resdf[order(clust_proptest_resdf$difference, decreasing = T),]

      #sort by difference, deprecated
      clust_proptest_resdf <- clust_proptest_resdf[order(clust_proptest_resdf$difference, decreasing = T),]

      #subset table of proportions
      comp_proptab <- proptab[, shown$Code, drop = FALSE]

      cluster_ids <- as.character(clust_proptest_resdf$cluster)
      hit <- match(cluster_ids, rownames(comp_proptab))
      keep <- !is.na(hit)
      sig <- !is.na(clust_proptest_resdf$p) & clust_proptest_resdf$p < 0.05
      clust_proptest_resdf$cluster <- cluster_ids
      clust_proptest_resdf$cluster[sig] <- paste0("* ", clust_proptest_resdf$cluster[sig], " *")

      hmprop_comp <- NULL
      if (any(keep)) {
        comp_hm <- comp_proptab[hit[keep], , drop = FALSE]
        rownames(comp_hm) <- clust_proptest_resdf$cluster[keep]
        propmat_annot <- .composition_bar_annotation_matrix(
          clust_proptest_resdf[keep, c("c1prop", "c0prop"), drop = FALSE],
          fill = fill_barplots
        )
        hmprop_comp <- .composition_proportion_heatmap(
          comp_hm, propmat_annot, column_split, col_fun, two_colors
        )
      } else {
        .warn(
          "Skipping composition heatmap for comparison '", lab,
          "': no clusters matched the proportion table.",
          call. = FALSE
        )
      }

      compres <- clust_proptest_resdf

    }




    ### save it ###
    if(compositional_test == 'propeller'){
      outdir_comp_thiscomparison <- paste0(outdir_comp,
                                           '/Propellertest/',
                                           lab, '/'
      )
    } else{
      outdir_comp_thiscomparison <- paste0(outdir_comp,
                                           '/2PropZtest/',
                                           lab, '/'
      )
    }

    .make_dir(outdir_comp_thiscomparison)
    
    if (isTRUE(write_separate_tables)) {
      compresfile <- paste0(outdir_comp_thiscomparison, '/CompositionAnalysis.csv')
      write.csv(.separate_composition_table(compres), file = compresfile, quote = F)
    }

    if (!is.null(hmprop_comp)) {
      hmprop_comp_file <- paste0(outdir_comp_thiscomparison, '/HeatmapProportions.pdf')
      pdf(hmprop_comp_file, height = .composition_fig_height(proptab), width = 7)
      print(hmprop_comp)
      dev.off()
    }

    return(list(compres = compres,
                hmprop_comp = hmprop_comp))

  })

  names(composition_comps) <- comps$labels

  composition_results <- .flatten_composition_results(comps, composition_comps, resolved$rows)
  data.table::fwrite(composition_results, file.path(outdir_comp, "composition_results.csv"), na = "NA")
  composition_plots <- lapply(composition_comps, function(x) x$hmprop_comp)
  names(composition_plots) <- names(composition_comps)

  globalcomposition <- list(cellstab = cellstab,
                            proptab = proptab,
                            hmprop = hmprop)

  comp_out <- list(
    composition_results = composition_results,
    composition_plots = composition_plots,
    globalcomposition = globalcomposition
  )

  return(comp_out)

}








# # ### testing ###
# #
# library(Seurat)
# library(tidyverse)
# library(edgeR)
#
# # rm(sobj)
# sobjint <- readRDS('~/Dropbox/Result_from_Alex/deyoudata/hto_prostate/outs/scRNAseqpipeline/multisample_integration/data_objects/Seurat-object_integrated.rds')
# sample_metadata <- read.csv('~/Dropbox/Result_from_Alex/deyoudata/hto_prostate/data/metadata/sample_metadata.csv')
# comps <- read.csv('~/Dropbox/Result_from_Alex/deyoudata/hto_prostate/data/metadata/comps.csv')
# grouping_variable <- 'seurat_clusters'
# Pseudobulk_mode <- T
# outdir_int <- 'tests/de_module_test' ; dir.create(outdir_int, recursive = T)
# cluster_prefix = T
# # min.pct <- 0
# assay = 'RISC'
# slot = 'data'
# crossconditionDE_padj_thres = 0.1
# crossconditionDE_lfc_thres = 0
# crossconditionDE_min.pct = 0.1
#
#
# set.seed(2022)
#
#
# m_bycluster_crosscondition_de_comps <- de_across_conditions_module(
#   sobjint = sobjint,
#   sample_metadata = sample_metadata,
#   comps = comps,
#   outdir_int = outdir_int,
#   grouping_variable = 'seurat_clusters',
#   Pseudobulk_mode = T
#
# )
#
#
# m_bycluster_crosscondition_de_comps_WILCOX <- de_across_conditions_module(
#   sobjint = sobjint,
#   sample_metadata = sample_metadata,
#   comps = comps,
#   grouping_variable = 'seurat_clusters',
#   Pseudobulk_mode = T
#
# )
#
#
#
# library(Seurat)
# library(tidyverse)
# library(fgsea)
# library(foreach)
# library(doParallel)
# library(parallel)
#
# rm(sobj)
# rm(sobjint)
#
# sample_metadata <- read.csv('~/Dropbox/Result_from_Alex/deyoudata/hto_prostate/data/metadata/sample_metadata.csv')
# comps <- read.csv('~/Dropbox/Result_from_Alex/deyoudata/hto_prostate/data/metadata/comps.csv')
#
#
# outdir_int <- 'tests/de_module_test' ; dir.create(outdir_int, recursive = T)
#
# deg.weight = 'auto'
# pathway_padj_thres <- 0.1
# workernum <- 4
# cp.font.size <- 5
# pwaycats <- c("HALLMARK", "GO_BP", "GO_MF", "GO_CC", "CP_REACTOME", "CP_KEGG", "TFT_GTRD", "TFT_TFT_Legacy")
#
#
#
#
#
#
# pathways <- preppathways_pathwayanalysis_crosscondition_module(species = species,
#                                                                outdir_int = outdir_int)
#
#
#
#
# pways_output_list <- pathwayanalysis_crosscondition_module(
#   m_bycluster_crosscondition_de_comps = m_bycluster_crosscondition_de_comps,
#   pathways = pathways,
#   sample_metadata = sample_metadata,
#   comps = comps,
#   workernum = 6,
#   outdir_int = outdir_int
# )
#
# beepr::beep()




# pways_output_list <- pathwayanalysis_crosscondition_module(
#   m_bycluster_crosscondition_de_comps = m_bycluster_crosscondition_de_comps,
#   pathways = pathways,
#   sample_metadata = sample_metadata,
#   deg.weight = "pval",
#   comps = comps,
#   workernum = workernum,
#   outdir_int = outdir_int
# )
