# One name for every cell: <Code>_<barcode>. It is set when a sample is read, and is the same in the objects of
# the samples, the integrated Seurat and RISC objects, and subsets of them.
#
# The barcode is used as it was supplied, and names are never split. Published data has barcodes of every form,
# and cutting them to the nucleotides can give two cells of a sample the same name. The columns Code and
# RawBarcode say which sample and which barcode a cell has.

# Cell metadata columns that scDAPP or RISC write. Input columns with these names are kept as input_<name>.
.reserved_cell_columns <- c(
  "Barcode", "RawBarcode", "Code", "Sample", "Condition",
  "scBarcode", "barcodes", "Set", "UMI", "nGene", "mito", "sizefactor", "Cluster"
)

# Those that RISC adds. They stay in the RISC object: the Seurat object has the same in other columns.
.risc_cell_columns <- c("scBarcode", "Set", "UMI", "nGene", "mito", "sizefactor")

# These come first in the metadata of every object. Barcode is the name of the cell.
.first_cell_columns <- c("Barcode", "RawBarcode", "Code", "Sample", "Condition", "orig.ident")

.first_columns_first <- function(md) {
  first <- intersect(.first_cell_columns, colnames(md))
  md[c(first, setdiff(colnames(md), first))]
}

# Do the cells of this sample have their names already?
.has_cell_names <- function(md, code) {
  !is.null(md$RawBarcode) && identical(rownames(md), paste0(code, "_", md$RawBarcode))
}

# Names the cells of one sample, and writes the first columns of its metadata. sample_row: its row of
# sample_metadata.
.name_cells <- function(sobj, sample_row) {
  md <- sobj@meta.data
  code <- as.character(sample_row$Code)
  barcodes <- if (.has_cell_names(md, code)) as.character(md$RawBarcode) else colnames(sobj)
  own <- data.frame(
    Barcode = paste0(code, "_", barcodes), RawBarcode = barcodes, Code = code,
    Sample = sample_row$Sample, Condition = sample_row$Condition, orig.ident = code
  )

  # Columns with the same values are simply replaced
  clash <- Filter(function(v) {
    is.null(own[[v]]) || !identical(as.character(md[[v]]), as.character(own[[v]]))
  }, intersect(.reserved_cell_columns, colnames(md)))
  if (length(clash)) {
    message(
      "In sample ", code, ", these metadata columns are kept with input_ in front, because scDAPP writes ",
      "columns with the same names: ", paste(clash, collapse = ", ")
    )
    at <- match(clash, colnames(md))
    colnames(md)[at] <- utils::tail(make.unique(c(colnames(md)[-at], paste0("input_", clash))), length(at))
  }

  if (!identical(colnames(sobj), own$Barcode)) sobj <- Seurat::RenameCells(sobj, new.names = own$Barcode)
  rownames(own) <- own$Barcode
  sobj@meta.data <- cbind(own, md[setdiff(colnames(md), colnames(own))])
  sobj
}

# Two samples can only share a name if one Code starts with the other: WT with the barcode 1_AAAC, and WT_1
# with AAAC. Seurat would then rename all cells. names_by_sample: a list named with the Codes.
.stop_if_shared_names <- function(names_by_sample) {
  all <- unlist(names_by_sample, use.names = FALSE)
  if (!anyDuplicated(all)) return(invisible())
  shared <- all[duplicated(all)][1]
  both <- names(names_by_sample)[vapply(names_by_sample, function(x) shared %in% x, NA)]
  stop(
    "The samples ", paste(both, collapse = " and "), " both have a cell called ", shared,
    ". Cells are named <Code>_<barcode>. Change one of the two Codes in sample_metadata.",
    call. = FALSE
  )
}

# The supplied barcodes of the cells of an integrated object. Objects of earlier versions have them in
# scBarcode (RISC) or in Barcode.
.supplied_barcodes <- function(md) {
  for (v in c("RawBarcode", "scBarcode", "Barcode")) {
    x <- as.character(md[[v]])
    if (length(x) && !anyNA(x) && !anyDuplicated(data.frame(as.character(md$Code), x))) return(x)
  }
  rownames(md)
}

# The RISC object of one sample. RISC puts the Code in front of the cell names when it integrates (add.Id), so
# it gets the supplied barcodes. mat: genes x cells, in the order of md.
.risc_sample <- function(mat, md) {
  colnames(mat) <- rownames(md) <- md$RawBarcode
  RISC::readsc(mat, md, data.frame(Symbol = rownames(mat), row.names = rownames(mat)), is.filter = FALSE)
}
