# Result tables in separate files, with the file names and columns of scDAPP v1.3.1 (write_separate_tables = TRUE).
#
# Everything in them is also in the joined tables, which are always written. They are kept so that scripts made for
# v1.3.1 still work. Do not add columns to them.

# Old tables of this comparison would be mixed with the new ones, for example those of a cluster that is not there any
# more. pattern: must only match names that scDAPP gives.
.remove_old_tables <- function(folder, pattern) unlink(list.files(folder, pattern, recursive = TRUE, full.names = TRUE))

.write_plain_csv <- function(x, file) data.table::fwrite(x, file, quote = FALSE, na = "NA")

# DE: a table per cluster in <label>/, with the test's own column names and the counts of the compared samples, and
# <label>_numDEGs_summary.csv. results and counts: as in .write_de_tables(). numdegs: from .write_numdegs_summary().
.write_separate_de_tables <- function(results, counts, rows, numdegs, out_dir) {
  for (i in seq_along(results)) {
    label <- rows[[i]]$label
    view <- rows[[i]]$view
    folder <- file.path(out_dir, .file_name(label))
    .make_dir(folder)
    .remove_old_tables(folder, "^(cluster_)?[0-9]+[.]csv$")
    for (clust in names(results[[i]])) {
      out <- results[[i]][[clust]]
      out$pct.max <- NULL
      for (kind in names(counts[[clust]])) {
        x <- counts[[clust]][[kind]]
        x <- x[match(out$gene_symbol, rownames(x)), colnames(x) %in% view$samples$Code, drop = FALSE]
        colnames(x) <- paste0(kind, "_", colnames(x))
        out <- cbind(out, x)
      }
      .write_plain_csv(out, file.path(folder, paste0(.file_name(clust), ".csv")))
    }
    n <- numdegs[numdegs$label == label, c("cluster", "n_up", "n_down")]
    names(n) <- c("Cluster", view$up, view$down)
    rownames(n) <- NULL
    utils::write.csv(n, file.path(out_dir, paste0(.file_name(label), "_numDEGs_summary.csv")), quote = FALSE)
  }
}

# Composition: the columns of speckle::propeller() for two groups, or those of the test of two proportions.
.separate_composition_table <- function(compres) {
  if ("BaselineProp.clusters" %in% names(compres)) {
    first <- c("BaselineProp.clusters", "BaselineProp.Freq")
    return(compres[c(first, setdiff(names(compres), first))])
  }
  data.frame(
    compres[c("cluster", "c1prop")], c2prop = compres$c0prop,
    asin_ratio = stats::plogis(compres$c1prop) / stats::plogis(compres$c0prop), compres[c("difference", "p", "FDR")]
  )
}
