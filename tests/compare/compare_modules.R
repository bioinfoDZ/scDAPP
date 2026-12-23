# Compares two folders written by record_modules.R, table by table.
#   Rscript tests/compare/compare_modules.R <before> <after>
args <- commandArgs(trailingOnly = TRUE)
files <- intersect(list.files(args[1], "\\.rds$"), list.files(args[2], "\\.rds$"))
keys <- c("label", "cluster", "gene_symbol", "pathway_category", "pathway", "ID", "Direction", "Nhood")
for (f in files) {
  a <- readRDS(file.path(args[1], f)); b <- readRDS(file.path(args[2], f))
  for (tab in intersect(names(a), names(b))) {
    x <- as.data.frame(a[[tab]]); y <- as.data.frame(b[[tab]])
    # ORA names its two lists differently on Up / Down rows, so match them by gene list instead
    k <- setdiff(intersect(keys, intersect(names(x), names(y))), if ("geneID" %in% names(x)) "Direction")
    if ("geneID" %in% names(x)) k <- c(k, "geneID")
    id <- function(d) do.call(paste, c(lapply(d[k], as.character), sep = "|"))
    cat(sprintf("\n== %s / %s: %d rows before, %d after\n", sub("\\.rds$", "", f), tab, nrow(x), nrow(y)))
    for (lab in union(x$label, y$label)) {
      p <- x[x$label == lab, , drop = FALSE]; q <- y[y$label == lab, , drop = FALSE]
      m <- match(id(p), id(q)); both <- !is.na(m)
      cat(sprintf("  %-12s rows %d / %d, matched %d", lab, nrow(p), nrow(q), sum(both)))
      num <- Filter(function(v) is.numeric(p[[v]]) && is.numeric(q[[v]]), setdiff(intersect(names(p), names(q)), keys))
      d <- vapply(num, function(v) { u <- p[[v]][both]; w <- q[[v]][m[both]]; c(max(0, abs(u - w), na.rm = TRUE) + sum(is.na(u) != is.na(w)) * 1000) }, 0)
      d <- d[d > 1e-8]
      if (length(d)) {
        counts <- grepl("^(raw|norm)counts_", names(d)); if (sum(counts)) d <- c(d[!counts], counts = max(d[counts]))
        cat("\n      largest differences:", paste(names(d), signif(d, 3), sep = " ", collapse = ", "))
      } else cat(", numbers identical")
      chr <- Filter(function(v) !is.numeric(p[[v]]) && any(as.character(p[[v]][both]) != as.character(q[[v]][m[both]]), na.rm = TRUE), setdiff(intersect(names(p), names(q)), keys))
      if (length(chr)) cat("\n      text changed:", paste(chr, collapse = ", "))
      cat("\n")
    }
    new <- setdiff(names(y), names(x)); gone <- setdiff(names(x), names(y))
    if (length(new)) cat("  new columns:", paste(new, collapse = ", "), "\n")
    if (length(gone)) cat("  removed columns:", paste(gone, collapse = ", "), "\n")
  }
}
