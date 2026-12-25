# Every cell has one name, <Code>_<barcode>, in every object, whatever its barcode looks like

sample_row <- function(code, condition = "WT") data.frame(Code = code, Sample = paste0("in_", code), Condition = factor(condition, levels = c("WT", "KO")))
small <- function(barcodes, meta = NULL, seed = 1) {
  set.seed(seed)
  m <- matrix(stats::rpois(60 * length(barcodes), 2) + 1, 60, dimnames = list(paste0("g", 1:60), barcodes))
  o <- suppressWarnings(Seurat::CreateSeuratObject(methods::as(m, "dgCMatrix")))
  for (v in names(meta)) o@meta.data[[v]] <- meta[[v]]
  o
}
name <- function(...) quiet(scDAPP:::.name_cells(...))
first_columns <- c("Barcode", "RawBarcode", "Code", "Sample", "Condition", "orig.ident")

# As seen in GEO tables, loom files, h5ad conversions, multiome and plate data, and in tables read by R or Excel
formats <- list(
  plain = c("AAACCTGA", "CCCAGGTT", "GGGTTTAA"), cell_ranger = c("AAAC-1", "CCCA-1", "GGGT-1"), geo = c("GSM4557327_AAAC-1", "GSM4557327_CCCA-1", "GSM4557327_GGGT-1"),
  merged = c("1_AAAC-1_2_1", "1_CCCA-1_2_1", "1_GGGT-1_2_1"), velocyto = c("possorted_bam_4X7Q:AAACx", "possorted_bam_4X7Q:CCCAx", "possorted_bam_4X7Q:GGGTx"),
  archr = c("PBMC#AAAC-1", "PBMC#CCCA-1", "PBMC#GGGT-1"), dots = c("AAAC.1", "CCCA.1", "GGGT.1"), scanpy = c("AAAC-1-0-1", "CCCA-1-0-1", "GGGT-1-0-1"),
  parse = c("01_05_93", "01_05_94", "02_11_08"), generic = c("cell_1", "cell_2", "cell_3"), numbers = c("1", "91000", "1e+05"), x_number = c("X1", "X2", "X3"),
  symbols = c('cell 1, plate (A) "q"', "cell 2, plate (A)", "cell 3; b"), regex = c("c[1]+*|$^", "c[2]+*|$^", "c.*"), not_ascii = c("c\u00e9lula_1", "c\u00e9lula_2", "c\u00e9lula_3"),
  spaces = c(" AAAC-1 ", "CCCA-1", "GGGT-1 "), has_code = c("HV_1_AAAC-1", "HV_1_CCCA-1", "HV_1_GGGT-1"), like_risc = c("Set2_AAAC-1", "Set2_CCCA-1", "Set2_GGGT-1")
)

test_that("barcodes of any form are kept as they are", {
  for (f in names(formats)) {
    o <- small(formats[[f]]); counts <- Seurat::GetAssayData(o, assay = "RNA", layer = "counts"); x <- name(o, sample_row("HV_1"))
    expect_identical(colnames(x), paste0("HV_1_", formats[[f]]), info = f); expect_identical(x$RawBarcode, stats::setNames(formats[[f]], colnames(x)), info = f)
    expect_identical(unname(x$Barcode), colnames(x), info = f); expect_identical(rownames(x@meta.data), colnames(x), info = f)
    expect_identical(names(x@meta.data)[1:6], first_columns, info = f)
    after <- Seurat::GetAssayData(x, assay = "RNA", layer = "counts"); expect_identical(colnames(after), colnames(x)); expect_equal(unname(as.matrix(after)), unname(as.matrix(counts)), info = f)
    attr(x, "warnings") <- NULL; again <- name(x, sample_row("HV_1")); attr(again, "warnings") <- NULL; expect_equal(again, x, info = f)   # naming twice changes nothing
  }
})

test_that("reductions, graphs and other assays get the names too", {
  o <- sim_object(sim_metadata(Condition = c("WT", "KO"), n = 1)[1, ], cells = 60); o[["HTO"]] <- Seurat::CreateAssayObject(matrix(1:120, 2, dimnames = list(c("a", "b"), colnames(o))))
  o <- quiet(Seurat::FindNeighbors(o, reduction = "pca", dims = 1:4, k.param = 5, verbose = FALSE)); attr(o, "warnings") <- NULL; x <- name(o, sample_row("new"))
  for (names in list(rownames(Seurat::Embeddings(x, "pca")), colnames(x[["HTO"]]), colnames(x@graphs[[1]]), rownames(x@graphs[[1]]))) expect_identical(unname(names), paste0("new_", colnames(o)))
})

test_that("input columns with the names of ours are kept as input_<name>, unless they say the same", {
  o <- small(c("a", "b"), list(Cluster = "mine", scBarcode = c("x", "y"), Barcode = c("old1", "old2"), Condition = "KO", Sample = "in_S", orig.ident = "theirs", cell_type = c("T", "B")))
  expect_message(x <- scDAPP:::.name_cells(o, sample_row("S")), "Barcode, Condition, scBarcode, Cluster"); md <- x@meta.data
  expect_equal(unique(md$input_Cluster), "mine"); expect_equal(md$input_scBarcode, c("x", "y")); expect_equal(md$input_Barcode, c("old1", "old2")); expect_equal(unique(md$input_Condition), "KO"); expect_equal(as.character(md$Condition), c("WT", "WT"))
  expect_false(any(c("input_Sample", "Cluster", "scBarcode", "input_orig.ident") %in% names(md))); expect_equal(unique(md$orig.ident), "S"); expect_equal(md$cell_type, c("T", "B")); expect_false(anyDuplicated(names(md)) > 0)
  o$input_Cluster <- "older"; md <- name(o, sample_row("S"))@meta.data; expect_equal(unique(md$input_Cluster), "older"); expect_equal(unique(md$input_Cluster.1), "mine")
})

test_that("two samples whose cells would get the same name stop the run", {
  d <- out_dir(); saveRDS(small(c("1_AAAC", "1_CCCA")), file.path(d, "in_WT.rds")); saveRDS(small(c("AAAC", "GGGT")), file.path(d, "in_WT_1.rds"))
  md <- rbind(sample_row("WT"), sample_row("WT_1", "KO")); files <- scDAPP:::.sample_input_files(d, stats::setNames(md$Sample, md$Code), TRUE)
  expect_error(quiet(scDAPP:::.import_samples(files, md, out_dir(), TRUE)), "samples WT and WT_1 both have a cell called WT_1_AAAC")
  md$Code <- c("WTa", "KOa"); names(files) <- md$Code; saved <- quiet(scDAPP:::.import_samples(files, md, out_dir(), TRUE)); one <- read_scdapp_object(saved[["KOa"]])
  expect_identical(colnames(one), c("KOa_AAAC", "KOa_GGGT")); expect_true(all(c("percent.mito", "Phase") %in% names(one@meta.data)) || "percent.mito" %in% names(one@meta.data)); expect_equal(one@project.name, "KOa")
})

test_that("counts of a 10x file are matched by the supplied barcodes", {
  file <- matrix(1:12, 3, dimnames = list(paste0("G", 1:3), c("AA-1", "CC-1", "GG-1", "TT-1"))); file <- methods::as(file, "dgCMatrix"); md <- sample_row("s"); cells <- data.frame(RawBarcode = c("GG-1", "AA-1"), row.names = c("s_GG-1", "s_AA-1"))
  local_mocked_bindings(.sample_input_files = function(...) "x.h5", .read_h5_counts = function(...) file, .package = "scDAPP"); m <- scDAPP:::.build_matlist_from_h5_mdlist(list(s = cells), md, "dir")$s
  expect_identical(colnames(m), rownames(cells)); expect_equal(unname(as.matrix(m)), unname(as.matrix(file[, cells$RawBarcode]))); cells$RawBarcode[1] <- "NN-1"; expect_error(scDAPP:::.build_matlist_from_h5_mdlist(list(s = cells), md, "dir"), "does not have 1 of the 2 cells of sample s")
})

# Three samples that share all their barcodes, and a Code with a hyphen
sim <- sim_metadata(Condition = c("WT", "KO"), n = 2); sim$Code <- c("a-1", "a_1", "b", "b_2"); whole <- sim_object(sim, function(row) c(A = 2 * (row$Condition == "KO")), cells = 90)
inputs <- function(old = FALSE) {
  parts <- lapply(stats::setNames(nm = sim$Code), function(code) { o <- whole[, whole$Code == code]; Seurat::CreateSeuratObject(`colnames<-`(Seurat::GetAssayData(o, assay = "RNA", layer = "counts"), paste0("cell_", seq_len(ncol(o)), "-1"))) })
  if (old) parts else lapply(parts, identity)
}
integrate <- function(method, d = out_dir(), pcs = 5L, parts = inputs(), ...) quiet({
  prep <- prepare_integration_inputs(parts, sim, file.path(d, "indi"), outdir_int = file.path(d, "int"), input_seurat_obj = TRUE)
  run_integration(method, sim, mdlist = prep$mdlist, tmpobjdir = prep$tmpobjdir, outdir_int = file.path(d, "int"), pcs_int = pcs, res_int = 0.3, input_seurat_obj = TRUE, risc_reference = "a_1", pipeline_outdir = d, ...)
})
expected_names <- unlist(lapply(sim$Code, function(code) paste0(code, "_cell_", seq_len(sum(whole$Code == code)), "-1")))

for (method in c("RISC_Fast", "HarmonyIntegration")) test_that(paste("the integrated objects have the same names, with the counts of the right cell:", method), {
  if (method == "RISC_Fast") skip_if_not_installed("RISC") else skip_if_not_installed("harmony")
  d <- out_dir(); o <- integrate(method, d)$sobjint; md <- o@meta.data
  expect_setequal(colnames(o), expected_names); expect_identical(rownames(md), colnames(o)); expect_identical(md$Barcode, colnames(o)); expect_identical(paste0(md$Code, "_", md$RawBarcode), colnames(o)); expect_identical(names(md)[1:6], first_columns)
  for (r in names(o@reductions)) expect_identical(rownames(Seurat::Embeddings(o, r)), colnames(o)); expect_false(any(c(scDAPP:::.risc_cell_columns, "barcodes") %in% names(md)))
  truth <- Seurat::GetAssayData(whole, assay = "RNA", layer = "counts"); counts <- Seurat::GetAssayData(o, assay = "RNA", layer = "counts")
  at <- match(colnames(o), expected_names); expect_equal(unname(as.matrix(counts)), unname(as.matrix(truth[rownames(counts), order(match(as.character(whole$Code), sim$Code))][, at])))
  if (method == "RISC_Fast") { risc <- read_scdapp_object(file.path(d, "int", "data_objects", "RISC-object_integrated")); expect_setequal(rownames(risc@coldata), expected_names); expect_setequal(unlist(lapply(risc@assay$logcount, colnames)), expected_names); expect_true("scBarcode" %in% names(risc@coldata)) }
})

test_that("a sweep on samples with the same barcodes compares the right cells", {
  skip_if_not_installed("RISC"); score <- function(parts) { d <- out_dir(); quiet({ prep <- prepare_integration_inputs(parts, sim, file.path(d, "i"), outdir_int = file.path(d, "o"), input_seurat_obj = TRUE)
    auto_integration_cluster_params("RISC_Fast", sim, "auto", 0.3, prep$tmpobjdir, prep$mdlist, prep$matlist_path, outdir = file.path(d, "s"), numreps = 2, sweep_maxPCs = c(3, 5), risc_reference = "a_1", input_seurat_obj = TRUE, verbose = FALSE) })$stability$perparam_meanscores }
  shared <- inputs(); own <- lapply(names(shared), function(code) Seurat::RenameCells(shared[[code]], new.names = paste0(colnames(shared[[code]]), ".", code))); names(own) <- names(shared)
  expect_equal(score(shared), score(own))
})

test_that("subset_module() renames the cells of older objects only when it integrates again", {
  skip_if_not_installed("harmony"); o <- integrate("HarmonyIntegration")$sobjint; keep <- colnames(o)[o$Code != "b_2"]
  split <- scDAPP:::.subset_split_samples(o, sim); expect_setequal(unlist(lapply(split$sobjlist, colnames)), expected_names)
  # as RISC objects were: Set1_ in front, the barcode in scBarcode
  old <- Seurat::RenameCells(o, new.names = paste0("Set", match(o$Code, sim$Code), "_", o$RawBarcode)); old$scBarcode <- old$RawBarcode; old$RawBarcode <- NULL; old$Barcode <- colnames(old); old$Set <- "Set1"
  expect_message(split <- scDAPP:::.subset_split_samples(old, sim), "is now a-1_cell_"); expect_setequal(unlist(lapply(split$sobjlist, colnames)), expected_names); expect_false(any(c("scBarcode", "Set") %in% names(split$sobjlist[[1]]@meta.data)))
  # as Harmony objects were: the barcode in Barcode
  old <- Seurat::RenameCells(o, new.names = paste0(o$RawBarcode, "_", match(o$Code, sim$Code))); old$Barcode <- old$RawBarcode; old$RawBarcode <- NULL; split <- quiet(scDAPP:::.subset_split_samples(old, sim)); expect_setequal(unlist(lapply(split$sobjlist, colnames)), expected_names)
  # cells can be chosen by name, or by a barcode that only one cell has
  pick <- function(cells, x = o) scDAPP:::.subset_select_cells(x, NULL, cells, "seurat_clusters"); expect_identical(pick(keep), keep); expect_error(pick("cell_1-1"), "match more than one cell"); expect_error(pick("nope"), "neither cell names nor barcodes")
  one <- o[, o$Code == "b"]; expect_identical(pick("cell_3-1", one), "b_cell_3-1")
})
