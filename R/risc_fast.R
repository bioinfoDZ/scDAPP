# ---- RISC_Fast: RPCI embedding and OLS correction without scMultiIntegrate ----
#
# RISC::scMultiIntegrate() builds the cell embedding (cell.pls) as the right
# singular vectors of V %*% P, where V (reference cells x e) has orthonormal
# columns from the reference SVD and P = D^-1 U^T scale(X) is e x all cells.
# Those right singular vectors are the right singular vectors of P alone, so the
# dense reference-cells x all-cells matrix and its SVD are not needed.
#
# Its OLS step fits gene ~ sample (sum contrasts) one gene at a time. The fitted
# sample effect is the sample's gene mean minus the mean of the sample means,
# and the correction subtracts it from each nonzero entry. Both are vectorized
# here. The stability sweep clusters on cell.pls only and skips OLS.
#
# RISC_Fast also turns off RISC's eigen adjustment, so the embedding width is the
# PC count asked for and clustering uses exactly that many real components.

#' RPCI embedding width (RISC's \code{eigen0}).
#'
#' With \code{adjust = TRUE}, RISC shrinks widths above 10 by
#' \code{ceiling(eigens / 10)}.
#' @keywords internal
.risc_eigen_width <- function(eigens, adjust = FALSE) {
  e <- as.integer(eigens)[1]
  if (isTRUE(adjust) && e / 10 > 1) {
    e <- e - as.integer(ceiling(e / 10))
  }
  e
}

#' Per-cell mean and sd over genes, as \code{scale()} uses on a genes x cells matrix.
#' @keywords internal
.risc_fast_cell_scale <- function(x) {
  n <- nrow(x)
  mu <- Matrix::colMeans(x)
  ss <- Matrix::colSums(x^2)
  sdv <- sqrt(pmax((ss - n * mu^2) / (n - 1), 0))
  sdv[sdv == 0] <- 1
  list(mu = as.numeric(mu), sd = as.numeric(sdv))
}

#' Combined coldata, cell names, and gene sets as \code{scMultiIntegrate()} builds them.
#' @keywords internal
.risc_fast_layout <- function(objects, add.Id = NULL) {
  nset <- length(objects)
  if (is.null(add.Id)) {
    add.Id <- paste0("Set", seq_len(nset))
  }
  type0 <- Reduce(intersect, lapply(objects, function(o) colnames(o@coldata)))
  gene_lists <- lapply(objects, function(o) rownames(o@assay$logcount))
  coldata <- lapply(seq_len(nset), function(l) {
    cd <- objects[[l]]@coldata[, type0, drop = FALSE]
    cd$Set <- add.Id[l]
    new_names <- paste0(add.Id[l], "_", colnames(objects[[l]]@assay$logcount))
    rownames(cd) <- new_names
    cd[, "Barcode"] <- new_names
    cd
  })
  list(
    add.Id = add.Id,
    coldata = coldata,
    cells = unlist(lapply(coldata, rownames), use.names = FALSE),
    genes_shared = Reduce(intersect, gene_lists),
    genes_all = unique(unlist(gene_lists, use.names = FALSE))
  )
}

#' Reference SVD and projected scores for every sample, shared across PC counts.
#'
#' The reference is \code{objects[[1]]}, as in \code{scMultiIntegrate()}.
#' \code{svd_nv} should be the largest embedding width that will be asked of
#' \code{.risc_fast_pls()}; leading singular vectors do not depend on how many
#' are computed, so one SVD serves every smaller width.
#' @param objects RISC objects, reference first.
#' @param var.gene Genes used for the embedding.
#' @param svd_nv Number of reference singular vectors to compute.
#' @param seed Seed set before the reference SVD (RISC default 123).
#' @return List with \code{P} (\code{svd_nv} x cells), \code{d}, \code{layout}.
#' @keywords internal
.risc_fast_prepare <- function(objects, var.gene, svd_nv, add.Id = NULL, seed = 123L) {
  layout <- .risc_fast_layout(objects, add.Id = add.Id)
  var.gene <- intersect(var.gene, layout$genes_all)
  svd_nv <- as.integer(svd_nv)[1]

  ref <- objects[[1]]@assay$logcount[var.gene, , drop = FALSE]
  ref_sc <- .risc_fast_cell_scale(ref)
  set.seed(as.numeric(seed))
  sv <- irlba::irlba(ref, nv = svd_nv, center = ref_sc$mu, scale = ref_sc$sd)
  rm(ref)

  ut1 <- colSums(sv$u)
  P <- do.call(cbind, lapply(objects, function(o) {
    x <- o@assay$logcount[var.gene, , drop = FALSE]
    sc <- .risc_fast_cell_scale(x)
    utx <- as.matrix(Matrix::crossprod(sv$u, x))
    utx <- utx - outer(ut1, sc$mu)
    utx <- sweep(utx, 2L, sc$sd, "/")
    utx / sv$d
  }))
  colnames(P) <- layout$cells
  list(P = P, d = sv$d, svd_nv = svd_nv, var.gene = var.gene, layout = layout)
}

#' Cell embedding at one width from \code{.risc_fast_prepare()} output.
#'
#' Same subspace as \code{scMultiIntegrate(..., adjust = FALSE)} \code{cell.pls}
#' columns \code{1:eigens}; column signs may differ, which does not change
#' neighbour distances.
#' @return Cells x \code{eigens} matrix, columns \code{PC1..}.
#' @keywords internal
.risc_fast_pls <- function(prepared, eigens) {
  e <- as.integer(eigens)[1]
  if (e > prepared$svd_nv) {
    stop("eigens (", e, ") exceeds the prepared SVD width (", prepared$svd_nv, ").", call. = FALSE)
  }
  Pe <- prepared$P[seq_len(e), , drop = FALSE]
  v <- svd(Pe, nu = 0L, nv = e)$v
  rownames(v) <- colnames(prepared$P)
  colnames(v) <- paste0("PC", seq_len(e))
  v
}

#' Louvain neighbour graph as \code{RISC::scCluster(method = "louvain")} builds it.
#'
#' Build once per embedding and pass to \code{.risc_fast_louvain()} for each
#' resolution; \code{scCluster} rebuilds it on every call.
#' @keywords internal
.risc_fast_knn_graph <- function(embedding, neighbor = 10L) {
  count <- as.matrix(embedding)
  neighbor <- as.integer(neighbor)
  n <- nrow(count)
  # Exact neighbors, the same as FNN::get.knn() in scCluster() finds, but several times faster from 20 PCs on
  knn <- BiocNeighbors::findKNN(count, k = neighbor, BNPARAM = BiocNeighbors::KmknnParam(), num.threads = 1L)
  g <- igraph::make_graph(rbind(rep(seq_len(n), neighbor), as.vector(knn$index)), n = n, directed = FALSE)
  igraph::E(g)$weight <- 1 / (1 + as.vector(knn$distance))
  igraph::simplify(g)
}

# The Louvain clusters of RISC::scCluster(), stored where it stores them.
.risc_fast_cluster <- function(object, npc, res, neighbor = 10L) {
  graph <- .risc_fast_knn_graph(object@DimReduction$cell.pls[, seq_len(npc), drop = FALSE], neighbor)
  clusters <- factor(.risc_fast_louvain(graph, res))
  names(clusters) <- rownames(object@coldata)
  object@cluster <- object@coldata$Cluster <- clusters
  object@metadata[["clustering"]] <- data.frame(Method = "louvain", PCs = npc, Neighbors = neighbor, stringsAsFactors = FALSE)
  object
}

#' Louvain clusters on a graph from \code{.risc_fast_knn_graph()}.
#'
#' Seeds as \code{RISC::scCluster} does (\code{random.seed = 123}).
#' @return Character cluster labels in cell order.
#' @keywords internal
.risc_fast_louvain <- function(graph, res, seed = 123L) {
  set.seed(as.integer(seed))
  cl <- igraph::cluster_louvain(graph, resolution = as.numeric(res)[1])
  as.character(as.factor(cl$membership))
}

#' OLS sample correction as \code{scMultiIntegrate(align = "OLS")} applies it.
#'
#' \code{lm(gene ~ Set)} with sum contrasts fits each sample's effect as its
#' gene mean minus the mean of the sample means. Each sample's nonzero entries
#' are shifted by that effect and clipped at 0.
#' @param logcounts List of genes x cells sparse matrices with identical rows.
#' @keywords internal
.risc_fast_ols <- function(logcounts) {
  means <- vapply(logcounts, function(x) as.numeric(Matrix::rowMeans(x)), numeric(nrow(logcounts[[1]])))
  means <- matrix(means, nrow = nrow(logcounts[[1]]))
  effect <- means - rowMeans(means)
  lapply(seq_along(logcounts), function(k) {
    x <- logcounts[[k]]
    pos <- x@x > 0
    x@x[pos] <- x@x[pos] - effect[x@i[pos] + 1L, k]
    x@x[x@x < 0] <- 0
    Matrix::drop0(x)
  })
}

#' Fast replacement for \code{RISC::scMultiIntegrate(align = "OLS")}.
#'
#' Returns a \code{RISCdata} object laid out like \code{scMultiIntegrate()}:
#' corrected logcounts per sample, combined coldata, rowdata, and \code{cell.pls}.
#' \code{cell.pls} has exactly the embedding width (\code{npc} is not used), so
#' cluster and UMAP with \code{npc} equal to that width.
#' @param objects RISC objects, reference first.
#' @param eigens Embedding width asked for.
#' @param var.gene Genes used for the embedding.
#' @param adjust RISC eigen adjustment; RISC_Fast uses \code{FALSE}.
#' @keywords internal
.risc_fast_multi_integrate <- function(
    objects,
    eigens,
    var.gene,
    adjust = FALSE,
    add.Id = NULL,
    seed = 123L
) {
  e <- .risc_eigen_width(eigens, adjust = adjust)
  prepared <- .risc_fast_prepare(objects, var.gene = var.gene, svd_nv = e, add.Id = add.Id, seed = seed)
  layout <- prepared$layout
  pls <- .risc_fast_pls(prepared, e)
  rm(prepared)

  gene0 <- layout$genes_all
  logcounts <- lapply(seq_along(objects), function(l) {
    x <- objects[[l]]@assay$logcount
    missing_genes <- setdiff(gene0, rownames(x))
    if (length(missing_genes)) {
      pad <- Matrix::sparseMatrix(
        i = integer(0), j = integer(0), x = numeric(0),
        dims = c(length(missing_genes), ncol(x)),
        dimnames = list(missing_genes, colnames(x))
      )
      x <- rbind(x, pad)
    }
    x <- x[gene0, , drop = FALSE]
    colnames(x) <- rownames(layout$coldata[[l]])
    methods::as(x, "CsparseMatrix")
  })
  logcounts <- .risc_fast_ols(logcounts)
  names(logcounts) <- layout$add.Id

  coldata <- do.call(rbind, layout$coldata)
  rownames(coldata) <- coldata[, "Barcode"]
  coldata$Set <- as.factor(coldata$Set)
  rowdata <- data.frame(
    Symbol = gene0, RNA = "Gene Expression", Shared_Exp = "False",
    stringsAsFactors = FALSE, row.names = gene0
  )
  rowdata$Shared_Exp[rowdata$Symbol %in% layout$genes_shared] <- "True"

  object <- methods::new(
    methods::getClassDef("RISCdata", package = "RISC"),
    assay = list(logcount = logcounts),
    coldata = coldata,
    rowdata = rowdata
  )
  object@metadata[["normalise"]] <- "Yes"
  object@metadata[["Integration"]] <- data.frame(
    eigens = e, npc = e, method = "RPCI", align = "OLS", fast = TRUE,
    stringsAsFactors = FALSE
  )
  object@vargene <- intersect(var.gene, gene0)
  object@DimReduction[["cell.pls"]] <- pls
  object
}

# ---- RISC_Fast stability sweep ----

#' Stability integrate/cluster closures for RISC_Fast.
#'
#' The reference SVD and projection are computed once (at \code{svd_nv}) and
#' reused for every PC count of this RISC object list. \code{integrate_at_pcs}
#' returns the embedding and its neighbour graph, so each resolution only
#' reruns Louvain. The RISC objects are not kept: remove them in the caller too,
#' because the neighbour search takes long and does not need them.
#' @param risclist RISC objects for this run (full data or one bootstrap).
#' @param svd_nv Largest PC count in the sweep grid.
#' @keywords internal
.risc_fast_stability_fns <- function(
    risclist,
    sample_metadata,
    risc_reference,
    svd_nv,
    RISC_louvain_neighbors = 10L
) {
  var0 <- Reduce(intersect, lapply(risclist, function(x) x@rowdata$Symbol))
  ref <- .risc_reference_index_in_list(risclist, sample_metadata, risc_reference)
  if (is.na(ref) || is.null(ref)) {
    stop(
      "RISC reference '", risc_reference,
      "' is not present in this RISC object list.",
      call. = FALSE
    )
  }
  data0 <- .risc_put_reference_first(risclist, ref)
  prepared <- .risc_fast_prepare(data0, var.gene = var0, svd_nv = as.integer(svd_nv)[1], add.Id = names(data0))
  rm(risclist, data0, var0)
  list(
    svd_nv = prepared$svd_nv,
    integrate_at_pcs = function(pcs) {
      list(
        graph = .risc_fast_knn_graph(.risc_fast_pls(prepared, pcs), neighbor = RISC_louvain_neighbors),
        barcodes = prepared$layout$cells
      )
    },
    cluster_at_integrated = function(state, pcs, res) {
      data.frame(
        barcode = state$barcodes,
        cluster = .risc_fast_louvain(state$graph, res),
        stringsAsFactors = FALSE
      )
    },
    embedding = function(state, pcs) .risc_fast_pls(prepared, pcs)
  )
}
