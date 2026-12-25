# The sample table: read once, with one group order and one set of colors for the whole run.

# sample_metadata or comps, as a data frame or a CSV path.
.as_input_table <- function(x, what) {
  if (is.character(x) && length(x) == 1L && !is.na(x)) return(.read_user_csv(x))
  if (is.data.frame(x)) {
    names_of_groups <- intersect(c("Sample", "Code", "Condition", "c0", "c1", "label"), names(x))
    for (v in names_of_groups) {
      if (is.logical(x[[v]]) && !all(is.na(x[[v]]))) {
        stop(
          "The column ", v, " of ", what, " is TRUE and FALSE. R reads a column with only T and F that way. ",
          "Give the path of the CSV file instead, or read it with colClasses = \"character\".",
          call. = FALSE
        )
      }
    }
    return(as.data.frame(x, stringsAsFactors = FALSE))
  }
  stop(what, " must be a data.frame or a path to a CSV file.", call. = FALSE)
}

# Read and check sample_metadata. A missing Code becomes Condition_Sample.
# categorical: columns that are groups even when they are coded as numbers.
.read_sample_metadata <- function(sample_metadata, categorical = character()) {
  md <- .as_input_table(sample_metadata, "sample_metadata")
  if (!"Condition" %in% names(md) || !any(c("Sample", "Code") %in% names(md))) {
    stop("sample_metadata needs the columns Sample and Condition.", call. = FALSE)
  }
  if (!"Sample" %in% names(md)) md$Sample <- as.character(md$Code)
  md <- .set_metadata_levels(md, categorical)
  if (anyNA(md$Condition)) {
    stop("These samples have no Condition: ", paste(md$Sample[is.na(md$Condition)], collapse = ", "), call. = FALSE)
  }
  if (anyNA(md$Sample)) stop("sample_metadata has a row without a Sample.", call. = FALSE)
  if (!"Code" %in% names(md)) md$Code <- paste0(md$Condition, "_", md$Sample)
  if (anyNA(md$Code)) {
    stop("These samples have no Code: ", paste(md$Sample[is.na(md$Code)], collapse = ", "), call. = FALSE)
  }
  bad <- grepl("[/\\\\]", md$Code)
  if (any(bad)) {
    stop("Code is part of file names, so it cannot contain '/' or '\\': ", paste(md$Code[bad], collapse = ", "), call. = FALSE)
  }
  if (anyDuplicated(md$Code)) {
    stop("Each sample needs its own Code. Repeated: ", paste(unique(md$Code[duplicated(md$Code)]), collapse = ", "), call. = FALSE)
  }
  taken <- .pipeline_metadata_columns(names(md))
  if (length(taken)) {
    stop(
      "The pipeline makes its own column named ", paste0("'", taken, "'", collapse = ", "),
      ". Rename that column in sample_metadata.",
      call. = FALSE
    )
  }
  md
}

# Cell metadata columns that the pipeline creates. Every sample_metadata column is added to the
# Seurat object, so these names would be overwritten.
.pipeline_metadata_columns <- function(x) {
  own <- c(
    "orig.ident", "Barcode", "RawBarcode", "scBarcode", "barcodes", "UMI", "nGene", "mito", "percent.mito",
    "percent.hemoglobin", "sizefactor", "Set", "seurat_clusters", "top_celltype_call_seurat",
    "top_celltype_call_seurat_score", "top_celltype_thresholded", "celltype_cluster_prediction",
    "INT_celltype_cluster_prediction"
  )
  x[x %in% own | grepl("^(nCount_|nFeature_|RISC_Louvain_|RISC_subset_|pANN_|DF\\.classifications_)|_snn_res\\.", x)]
}

# Order of groups in every column.
#   Factor: the supplied order, without unused levels. Text: first appearance.
#   Numbers stay numbers, and are fitted as a trend. Condition and `categorical` are always groups.
# The first level is the baseline in models, and the order is used in plots and colors.
# A factor Code also sets the order of the samples.
.set_metadata_levels <- function(sample_metadata, categorical = character()) {
  md <- as.data.frame(sample_metadata, stringsAsFactors = FALSE)
  # Sorted at the end, so that first appearance means the table as it was given
  sample_order <- if (is.factor(md$Code)) order(md$Code)
  for (v in names(md)) {
    x <- md[[v]]
    if (is.numeric(x) && !v %in% c("Sample", "Code", "Condition", categorical)) next
    text <- trimws(as.character(x))
    text[!nzchar(text)] <- NA
    if (v %in% c("Sample", "Code")) {
      md[[v]] <- text
    } else {
      groups <- if (is.factor(x)) unique(trimws(levels(x))) else unique(text)
      md[[v]] <- factor(text, levels = groups[groups %in% text])
    }
  }
  if (!is.null(sample_order)) {
    md <- md[sample_order, , drop = FALSE]
    rownames(md) <- NULL
  }
  md
}

# Add every sample_metadata column to the cells of an integrated object, with its group order.
.apply_sample_metadata <- function(obj, sample_metadata) {
  md <- .set_metadata_levels(sample_metadata)
  row <- match(as.character(obj$Code), md$Code)
  if (anyNA(row)) {
    stop("sample_metadata has no row for: ", paste(unique(obj$Code[is.na(row)]), collapse = ", "), call. = FALSE)
  }
  for (v in setdiff(names(md), "Code")) {
    new <- md[[v]][row]
    old <- obj@meta.data[[v]]
    if (!is.null(old) && !v %in% c("Sample", "Condition") && !identical(as.character(old), as.character(new))) {
      message("Column '", v, "' in the Seurat object is replaced by the one in sample_metadata.")
    }
    obj@meta.data[[v]] <- new
  }
  obj@meta.data$Code <- factor(as.character(obj$Code), levels = md$Code)
  obj@misc$scDAPP_colors <- .metadata_colors(md, obj@misc$scDAPP_colors)
  obj
}

# ---- colors ----

# Blue and red are left out, because every plot uses them for down and up. The first four colors,
# and any two neighbors, can be told apart with the common forms of color blindness.
.group_palette <- c(
  "#6a4ce2", "#f47230", "#00b894", "#9b2f6e", "#f2a600", "#1aa7c4",
  "#7a8b00", "#ee7fac", "#008a17", "#d9a27c", "#5f6b7a"
)

# TRUE when two columns split the samples the same way, whatever their groups are called.
.same_groups <- function(x, y) {
  is.factor(x) && is.factor(y) && nlevels(x) == nlevels(y) && nrow(unique(data.frame(x, y))) == nlevels(x)
}

# One named set of colors per column, looked up by name in every plot.
#   Condition takes the first colors, then the other columns take the next unused ones.
#   A copy of an earlier column (Treatment = Condition) takes that column's colors.
#   More than 11 groups, such as patients, get evenly spaced hues. Numbers get a light-to-dark ramp.
# saved: colors already used by the main run, kept so that a subset looks the same.
.metadata_colors <- function(sample_metadata, saved = NULL) {
  md <- sample_metadata[setdiff(names(sample_metadata), c("Sample", "Code"))]
  free <- .group_palette
  out <- list()
  for (v in union(intersect("Condition", names(md)), names(md))) {
    x <- md[[v]]
    if (is.numeric(x)) {
      if (any(is.finite(x))) out[[v]] <- list(range = range(x[is.finite(x)]), colors = c("#F7F7F7", "#4A3AA7"))
      next
    }
    groups <- levels(x)
    if (!length(groups)) next
    twin <- Filter(function(u) .same_groups(x, md[[u]]), names(out))
    if (length(twin)) {
      pair <- unique(data.frame(x, u = as.character(md[[twin[1]]])))
      out[[v]] <- stats::setNames(out[[twin[1]]][pair$u[match(groups, pair$x)]], groups)
      next
    }
    n <- length(groups)
    if (n > length(.group_palette)) {
      picked <- grDevices::hcl(seq(15, 375, length.out = n + 1L)[seq_len(n)], 60, 65)
    } else {
      if (n > length(free)) free <- .group_palette
      picked <- free[seq_len(n)]
      free <- free[-seq_len(n)]
    }
    out[[v]] <- stats::setNames(picked, groups)
  }
  for (v in intersect(names(out), names(saved))) {
    if (all(names(out[[v]]) %in% names(saved[[v]]))) out[[v]] <- saved[[v]][names(out[[v]])]
  }
  out
}

# Colors of the two sides of a comparison: those of the column they differ in, or of Condition.
.side_colors <- function(view, colors) {
  sides <- c(view$up, view$down)
  for (v in c(view$differs, "Condition")) {
    if (is.character(colors[[v]]) && all(sides %in% names(colors[[v]]))) return(unname(colors[[v]][sides]))
  }
  c("firebrick", "steelblue")
}

# The same colors in the form that ComplexHeatmap annotations take, for the samples in md.
.annotation_colors <- function(colors, md, columns) {
  stats::setNames(lapply(columns, function(v) {
    col <- colors[[v]]
    if (!is.list(col)) return(col[levels(droplevels(md[[v]]))])
    limits <- if (diff(col$range) == 0) col$range + c(-1, 1) else col$range
    circlize::colorRamp2(limits, col$colors)
  }), columns)
}
