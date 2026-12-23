# Compares every CSV of two full pipeline runs, file by file.
#   Rscript tests/compare/compare_full.R <before> <after>
args <- commandArgs(trailingOnly = TRUE)
files <- function(d) list.files(d, "\\.csv$", recursive = TRUE)
a <- files(args[1]); b <- files(args[2]); both <- intersect(a, b)
cat(length(a), "files before,", length(b), "after,", length(both), "in both\n")
only <- function(x, y) { z <- setdiff(x, y); if (length(z)) print(table(dirname(z))) }
cat("only before:\n"); only(a, b); cat("only after:\n"); only(b, a)
same <- 0L; notes <- list()
for (f in both) {
  x <- tryCatch(utils::read.csv(file.path(args[1], f), check.names = FALSE), error = function(e) NULL); y <- tryCatch(utils::read.csv(file.path(args[2], f), check.names = FALSE), error = function(e) NULL)
  if (is.null(x) || is.null(y)) next
  names(x)[names(x) == ""] <- "row"; names(y)[names(y) == ""] <- "row"
  v <- intersect(names(x), names(y)); text <- v[!vapply(x[v], is.numeric, NA)]; num <- setdiff(v, text)
  key <- intersect(c("label", "cluster", "gene_symbol", "pathway_category", "pathway", "ID", "geneID", "Nhood", "BaselineProp.clusters"), v)
  sorted <- function(d) if (length(key)) d[do.call(order, c(lapply(d[key], as.character), list(method = "radix"))), , drop = FALSE] else d
  x <- sorted(x); y <- sorted(y); what <- character()
  if (nrow(x) != nrow(y)) what <- paste("rows", nrow(x), "->", nrow(y)) else {
    d <- vapply(num, function(k) isTRUE(all.equal(x[[k]], y[[k]], tolerance = 1e-7)), NA); s <- vapply(text, function(k) identical(as.character(x[[k]]), as.character(y[[k]])), NA)
    if (any(!d)) what <- c(what, paste("numbers:", paste(num[!d], collapse = ", "))); if (any(!s)) what <- c(what, paste("text:", paste(text[!s], collapse = ", ")))
  }
  new <- setdiff(names(y), names(x)); gone <- setdiff(names(x), names(y)); if (length(new)) what <- c(what, paste("new:", paste(new, collapse = ", "))); if (length(gone)) what <- c(what, paste("gone:", paste(gone, collapse = ", ")))
  if (length(what)) notes[[f]] <- paste(what, collapse = " | ") else same <- same + 1L
}
cat("\nidentical files:", same, "\n")
if (!length(notes)) quit(status = 0)
grouped <- split(names(notes), paste(sub("/(GO_|CP_|TFT_|HALLMARK).*", "/...", dirname(names(notes))), basename(names(notes)) |> sub(pattern = "_cluster_[0-9]+", replacement = "_cluster_N"), unlist(notes), sep = "\n     "))
for (g in names(grouped)) cat("\n", length(grouped[[g]]), "file(s):", g, "\n")
