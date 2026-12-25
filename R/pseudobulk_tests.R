# Pseudobulk DE for one cluster: fit the model once, then test each comparison that uses its formula.

# The same model without an intercept, so that each group of the first column gets its own
# coefficient. Dream and propeller use it. Condition comes first when the formula has it. A formula
# with only numbers keeps its intercept.
.cell_means_formula <- function(formula, sample_metadata) {
  labels <- attr(stats::terms(.fixed_effects_formula(formula)), "term.labels")
  labels <- union(intersect("Condition", labels), labels)
  has_groups <- any(vapply(intersect(labels, names(sample_metadata)), function(v) is.factor(sample_metadata[[v]]), NA))
  pairing <- .formula_random_effect_vars(formula)
  stats::as.formula(paste("~", paste(
    c(if (has_groups) "0", labels, if (length(pairing)) paste0("(1|", pairing, ")")), collapse = " + "
  )))
}

# gem: genes x samples counts of one cluster. coldata: its samples, with every group of the study as a
# factor level. rows: the comparisons that use this formula, from .resolve_comparisons().
# cores: workers for Dream, from .dream_bpparam(). NULL for none.
# n_samples: number of samples in the study. gem has fewer when some have too few cells in the cluster.
# Returns the fit and, for each comparison, its weights on the fitted columns (NULL if this cluster
# has no samples from a group that the comparison needs).
.fit_pseudobulk <- function(gem, coldata, rows, DE_test, cores = NULL, n_samples = ncol(gem)) {
  # Groups without samples in this cluster give empty or dependent columns. Those columns are left
  # out, and each comparison is checked, so that the names of the others keep their meaning.
  design <- stats::model.matrix(rows[[1]]$fixed, coldata)
  weights <- lapply(rows, function(row) .estimable_contrast(design, row$weights))
  used <- .independent_columns(design)
  # When samples are left out, two degrees of freedom must remain, as with two samples against two. With one,
  # the variability is estimated so badly that many genes look significant.
  left <- nrow(design) - length(used)
  if (left < 1L || (left < 2L && nrow(design) < n_samples)) {
    stop("too few samples are left to estimate variability", call. = FALSE)
  }
  reduced <- if (length(used) == ncol(design)) design else design[, used, drop = FALSE]
  gem <- as.matrix(gem)

  if (identical(DE_test, "Dream")) {
    coldata <- droplevels(coldata)
    formula <- .cell_means_formula(rows[[1]]$formula, coldata)
    columns <- stats::model.matrix(.fixed_effects_formula(formula), coldata)
    if (qr(columns)$rank < ncol(columns)) {
      stop("Dream needs samples from every combination of groups in the formula", call. = FALSE)
    }
    # In Dream, a comparison is part of the fit
    possible <- which(!vapply(weights, is.null, NA))
    if (!length(possible)) return(list(type = "none", weights = weights, raw = gem))
    contrasts <- vapply(rows[possible], function(row) .translate_contrast(row$weights, design, columns), numeric(ncol(columns)))
    contrasts <- matrix(contrasts, ncol(columns), dimnames = list(colnames(columns), paste0("contrast_", possible)))
    if (is.null(cores)) cores <- BiocParallel::SerialParam()
    # Dream takes its library sizes from this object, with the TMM factors. From a plain matrix it
    # would use only the totals, and a few strongly changed genes would shift all the others.
    y <- edgeR::calcNormFactors(edgeR::DGEList(counts = gem))
    counts <- variancePartition::voomWithDreamWeights(y, formula, coldata, BPPARAM = cores)
    fit <- variancePartition::eBayes(variancePartition::dream(counts, formula, coldata, L = contrasts, BPPARAM = cores))
    return(list(type = "dream", fit = fit, weights = weights, normalized = edgeR::cpm(y), raw = gem))
  }

  if (identical(DE_test, "DESeq2")) {
    # The usual size factors need one gene that is present in every sample, which a sparse cluster
    # may not have
    size_factors <- if (all(rowSums(gem == 0) > 0)) "poscounts" else "ratio"
    dds <- DESeq2::DESeqDataSetFromMatrix(gem, coldata, design = reduced)
    dds <- DESeq2::DESeq(dds, betaPrior = FALSE, sfType = size_factors)
    return(list(
      type = "deseq2", fit = dds, weights = weights,
      normalized = DESeq2::counts(dds, normalized = TRUE), raw = DESeq2::counts(dds, normalized = FALSE)
    ))
  }

  y <- edgeR::DGEList(counts = gem, samples = coldata, group = coldata$Condition)
  y <- edgeR::estimateDisp(edgeR::calcNormFactors(y), reduced)
  quasi <- identical(DE_test, "EdgeR-QLF")
  list(
    type = if (quasi) "edger_qlf" else "edger",
    fit = if (quasi) edgeR::glmQLFit(y, reduced) else edgeR::glmFit(y, reduced),
    weights = weights, normalized = edgeR::cpm(y), raw = gem
  )
}

# The result table of comparison i, with the test's own column names.
.test_pseudobulk <- function(fitted, i, padj_thres = 0.1) {
  weights <- fitted$weights[[i]]
  res <- switch(fitted$type,
    dream = {
      out <- variancePartition::topTable(fitted$fit, coef = paste0("contrast_", i), number = Inf, sort.by = "none")
      names(out)[names(out) == "P.Value"] <- "PValue"
      names(out)[names(out) == "adj.P.Val"] <- "FDR"
      out
    },
    edger = edgeR::topTags(edgeR::glmLRT(fitted$fit, contrast = weights), n = Inf),
    edger_qlf = edgeR::topTags(edgeR::glmQLFTest(fitted$fit, contrast = weights), n = Inf),
    deseq2 = {
      # alpha tunes DESeq2's filtering of low counts to the FDR cutoff in use
      alpha <- if (padj_thres > 0 && padj_thres < 1) padj_thres else 0.1
      DESeq2::results(fitted$fit, contrast = unname(weights), alpha = alpha)
    }
  )
  res <- as.data.frame(res)
  cbind(gene_symbol = rownames(res), res)
}

# Groups of a comparison with fewer than two samples in this cluster.
.groups_without_replicates <- function(view, codes) {
  n <- table(view$samples$group[view$samples$Code %in% codes])
  names(n)[n < 2L]
}

# For every cluster: the counts of each sample, how many of its cells express each gene, and its number of
# cells. From one matrix product per table, which is much faster than taking each sample out of the object.
# mat: genes x cells. codes, clusters: of the cells. Returns a list with one entry per cluster level.
.sum_by_sample <- function(mat, codes, clusters, samples, cluster_levels) {
  column <- (match(clusters, cluster_levels) - 1L) * length(samples) + match(codes, samples)
  known <- which(!is.na(column))
  n_columns <- length(cluster_levels) * length(samples)
  cells_to_columns <- Matrix::sparseMatrix(
    i = known, j = column[known], x = 1, dims = c(ncol(mat), n_columns)
  )
  counts <- as.matrix(mat %*% cells_to_columns)
  expressing <- as.matrix(((mat > 0) * 1) %*% cells_to_columns)
  n_cells <- tabulate(column[known], n_columns)
  lapply(stats::setNames(seq_along(cluster_levels), cluster_levels), function(i) {
    at <- (i - 1L) * length(samples) + seq_along(samples)
    named <- function(x) matrix(x[, at], nrow(mat), dimnames = list(rownames(mat), samples))
    list(counts = named(counts), expressing = named(expressing), n_cells = stats::setNames(n_cells[at], samples))
  })
}

# Share of cells that express each gene, in the groups that are compared.
# Two sides: pct.1 and pct.2, named as in Seurat. Otherwise only pct.max, the highest share in any
# one group. Averaging would dilute a gene that is expressed in one group only.
# sums: one cluster of .sum_by_sample().
.pct_by_group <- function(sums, view, genes) {
  pct <- vapply(levels(view$samples$group), function(g) {
    codes <- intersect(view$samples$Code[view$samples$group == g], names(sums$n_cells))
    n <- sum(sums$n_cells[codes])
    if (n) rowSums(sums$expressing[genes, codes, drop = FALSE]) / n else numeric(length(genes))
  }, numeric(length(genes)))
  pct <- matrix(pct, length(genes), dimnames = list(genes, levels(view$samples$group)))
  .pct_columns(
    if (view$two_sided) pct[, view$up], if (view$two_sided) pct[, view$down],
    apply(pct, 1, max), genes
  )
}

.pct_columns <- function(up, down, max, genes) {
  if (is.null(up)) up <- down <- rep(NA_real_, length(max))
  data.frame(gene = genes, pct.1 = unname(up), pct.2 = unname(down), pct.diff = unname(up - down), pct.max = unname(max))
}
