# Small simulated data sets with known answers

# Plots that a test prints without opening a file go nowhere, instead of to Rplots.pdf
options(device = function(...) grDevices::pdf(NULL))

# One row per sample. Every combination of the given columns gets `n` samples.
sim_metadata <- function(..., n = 3) {
  md <- expand.grid(rep = seq_len(n), ..., stringsAsFactors = FALSE)
  if (is.null(md$Condition)) md$Condition <- do.call(paste, c(md[setdiff(names(md), "rep")], sep = "_"))
  md$Code <- md$Sample <- paste0("s", seq_len(nrow(md)))
  md$rep <- NULL
  md
}

# Gene sets: genes 1-20, 21-40, 41-60 can be given an effect. The rest do not change.
sim_sets <- function() split(paste0("g", 1:160), rep(c("A", "B", "C", paste0("other", 1:5)), each = 20))

# A Seurat object from a sample table.
#   effect(row): log2 change of the sets A, B and C in that sample, for example c(A = 1, B = -1)
#   share(row):  chance that a cell of that sample is in clusters 1, 2 and 3, as relative numbers
sim_object <- function(md, effect = function(row) c(A = 0), share = function(row) c(1, 1, 1), cells = 66, seed = 1) {
  set.seed(seed)
  sets <- sim_sets(); genes <- unlist(sets, use.names = FALSE)
  base <- stats::setNames(stats::rlnorm(length(genes), 0.6, 0.6), genes)
  parts <- lapply(seq_len(nrow(md)), function(i) {
    e <- effect(md[i, ]); mu <- base * stats::rlnorm(length(base), 0, 0.1)
    for (s in names(e)) mu[sets[[s]]] <- mu[sets[[s]]] * 2^e[[s]]
    cluster <- rep(1:3, stats::rmultinom(1, cells, share(md[i, ])))
    counts <- matrix(stats::rnbinom(length(mu) * length(cluster), mu = mu, size = 4), length(mu),
                     dimnames = list(genes, paste(md$Code[i], seq_along(cluster), sep = "_")))
    list(counts = counts, meta = data.frame(Code = md$Code[i], cluster = cluster, row.names = colnames(counts)))
  })
  meta <- do.call(rbind, lapply(parts, `[[`, "meta"))
  counts <- methods::as(do.call(cbind, lapply(parts, `[[`, "counts")), "dgCMatrix")
  obj <- suppressWarnings(Seurat::CreateSeuratObject(counts, meta.data = meta))
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  row <- match(obj$Code, md$Code)
  obj$Code <- factor(obj$Code, levels = md$Code)
  obj$Condition <- factor(md$Condition[row], levels = unique(md$Condition))
  obj$seurat_clusters <- factor(obj$cluster); obj$cluster <- NULL
  centers <- matrix(c(0, 0, 0, 0, 8, 0, 4, 0, 0, 8, 0, 4), 3, byrow = TRUE)
  emb <- centers[as.integer(obj$seurat_clusters), ] + matrix(stats::rnorm(ncol(obj) * 4), ncol(obj))
  rownames(emb) <- colnames(obj)
  obj[["pca"]] <- suppressWarnings(Seurat::CreateDimReducObject(`colnames<-`(emb, paste0("PC_", 1:4)), key = "PC_", assay = "RNA"))
  obj[["umap"]] <- suppressWarnings(Seurat::CreateDimReducObject(`colnames<-`(emb[, 1:2], paste0("UMAP_", 1:2)), key = "UMAP_", assay = "RNA"))
  obj
}

# Run something without its messages. Warnings are collected in attr(, "warnings").
quiet <- function(expr) {
  w <- character()
  utils::capture.output(out <- withCallingHandlers(suppressMessages(expr), warning = function(e) {
    w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning")
  }))
  if (!is.null(out)) attr(out, "warnings") <- unique(w)
  out
}

run_de <- function(obj, md, comps, test = "EdgeR-LRT", pseudobulk = test != "wilcox", ...) quiet(de_across_conditions_module(
  sobjint = obj, sample_metadata = md, comps = comps, grouping_variable = "seurat_clusters", Pseudobulk_mode = pseudobulk,
  DE_test = test, assay = "RNA", slot = if (pseudobulk) "counts" else "data", cluster_prefix = TRUE, ...
))

# Mean logFC of each set, per comparison and cluster
set_lfc <- function(de, sets = c("A", "B", "C")) {
  s <- sim_sets()[sets]
  de$set <- names(s)[match(de$gene_symbol, unlist(s)) %/% 20.0001 + 1]
  stats::aggregate(logFC ~ label + cluster + set, de[!is.na(de$set), ], mean)
}

sim_pathways <- function() data.frame(gs_subcat = "SIM", gs_name = rep(names(sim_sets()), each = 20), gene_symbol = unlist(sim_sets(), use.names = FALSE))
out_dir <- function() { d <- tempfile("scdapp_test_"); dir.create(d); d }
