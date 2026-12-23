# Group order, colors, and the columns that reach the Seurat object

table_ <- function(...) data.frame(Sample = paste0("s", 1:4), ..., stringsAsFactors = FALSE)
read_md <- scDAPP:::.read_sample_metadata
colors_of <- scDAPP:::.metadata_colors

test_that("text follows first appearance, factors keep the supplied order", {
  md <- read_md(table_(Condition = c("WT", "WT", "KO", "KO"), Batch = factor(c("b2", "b1", "b2", "b1"), levels = c("b1", "unused", "b2")),
                       Dose = factor(c("low", "high", "low", "high"), levels = c("low", "high"), ordered = TRUE)))
  expect_equal(levels(md$Condition), c("WT", "KO"))
  expect_equal(levels(md$Batch), c("b1", "b2"))
  expect_false(is.ordered(md$Dose))
  expect_equal(colnames(model.matrix(~ Dose, md))[2], "Dosehigh")
  expect_equal(md$Code, paste0(md$Condition, "_s", 1:4))
})

test_that("numbers stay numbers, except Condition and (1|...) columns", {
  md <- table_(Condition = c(1, 1, 0, 0), Age = c(40, 50, 60, 70), Patient = c(3, 1, 3, 1))
  plain <- read_md(md)
  expect_equal(levels(plain$Condition), c("1", "0"))
  expect_type(plain$Age, "double"); expect_type(plain$Patient, "double")
  paired <- read_md(md, scDAPP:::.comps_random_effects(data.frame(formula = c(NA, "~ Condition + (1|Patient)"))))
  expect_equal(levels(paired$Patient), c("3", "1"))
  expect_equal(levels(scDAPP:::.prepare_pseudobulk_coldata(plain, ~ Condition + (1 | Patient))$Patient), c("3", "1"))
})

test_that("blank cells are missing values, and spaces around a name do not make a new group", {
  md <- read_md(table_(Condition = c("WT", "WT ", " KO", "KO"), Batch = c("b1", "", " ", "b2")))
  expect_equal(levels(md$Condition), c("WT", "KO"))
  expect_equal(is.na(md$Batch), c(FALSE, TRUE, TRUE, FALSE))
  expect_error(read_md(table_(Condition = c("WT", "", "KO", "KO"))), "no Condition: s2")
})

test_that("a factor Code sorts the samples; repeated Codes and reserved names stop", {
  md <- table_(Condition = c("WT", "WT", "KO", "KO"), Code = factor(c("a", "b", "c", "d"), levels = c("d", "b", "a", "c")))
  out <- read_md(md)
  expect_equal(out$Code, c("d", "b", "a", "c")); expect_type(out$Code, "character")
  expect_equal(out$Sample, c("s4", "s2", "s1", "s3"))
  expect_equal(levels(out$Condition), c("WT", "KO"))   # first appearance in the table as given, not as sorted
  expect_error(read_md(transform(md, Code = "a")), "own Code")
  expect_error(read_md(cbind(md, seurat_clusters = 1:4, nCount_RNA = 1:4)), "'seurat_clusters', 'nCount_RNA'")
})

test_that("a data frame and its CSV give the same table", {
  md <- table_(Condition = c("WT", "WT", "KO", "KO"), Batch = c("x", "y", "x", "y"), Age = c(1.5, 2, 3, 4))
  f <- tempfile(fileext = ".csv"); write.csv(md, f, row.names = FALSE)
  expect_equal(read_md(f), read_md(md))
})

test_that("each group has one color, and copies of a column share colors", {
  md <- sim_metadata(Treatment = c("Vehicle", "Drug"), Genotype = c("WT", "KO"), n = 2)
  md$Batch <- rep(c("b1", "b2"), 4); md$Age <- 1:8; md$Arm <- c(Vehicle = "placebo", Drug = "active")[md$Treatment]
  md <- read_md(md); col <- colors_of(md)
  for (v in c("Condition", "Treatment", "Genotype", "Batch")) expect_equal(names(col[[v]]), levels(md[[v]]))
  expect_false(anyDuplicated(unlist(col[c("Condition", "Treatment", "Genotype", "Batch")])) > 0)
  expect_equal(unname(col$Arm), unname(col$Treatment))
  expect_equal(col$Age$range, c(1, 8))
  expect_equal(colors_of(md[rev(names(md))])$Condition, col$Condition)
  same <- read_md(transform(md, Condition = Treatment)); expect_equal(colors_of(same)$Treatment, colors_of(same)$Condition)
  many <- read_md(data.frame(Sample = 1:40, Condition = c("a", "b"), Patient = paste0("P", 1:40)))
  expect_false(anyDuplicated(colors_of(many)$Patient) > 0)
})

test_that("a subset keeps the colors of the full object", {
  md <- read_md(table_(Condition = c("A", "B", "C", "C")))
  full <- colors_of(md)
  part <- colors_of(scDAPP:::.set_metadata_levels(md[2:4, ]), full)
  expect_equal(part$Condition, full$Condition[c("B", "C")])
})

test_that("every column reaches the cells with its order", {
  md <- sim_metadata(Condition = c("WT", "KO"), n = 2); md$Batch <- factor(c("b1", "b2", "b1", "b2"), levels = c("b2", "b1")); md$Age <- c(3, 1, 4, 1)
  obj <- sim_object(md, cells = 9); obj$Batch <- "old"
  expect_message(out <- scDAPP:::.apply_sample_metadata(obj, md), "'Batch' in the Seurat object is replaced")
  expect_equal(levels(out$Batch), c("b2", "b1"))
  expect_equal(as.character(out$Batch), as.character(md$Batch[match(out$Code, md$Code)]))
  expect_equal(unname(out$Age), md$Age[match(out$Code, md$Code)])
  expect_equal(levels(out$Code), md$Code)
  expect_equal(names(out@misc$scDAPP_colors$Condition), c("WT", "KO"))
  expect_error(scDAPP:::.apply_sample_metadata(obj, md[1:3, ]), "no row for: s4")
})

test_that("heatmaps use the supplied order and the run's colors, also when a group is missing", {
  md <- sim_metadata(Condition = c("WT", "HET", "KO"), n = 2); md$Batch <- rep(c("b1", "b2"), 3)
  md$Condition <- factor(md$Condition, levels = c("KO", "WT", "HET"))
  de <- data.frame(gene_symbol = paste0("g", 1:4), logFC = c(2, 1, -1, -2), PValue = 0.01)
  for (s in md$Code) de[[paste0("rawcounts_", s)]] <- 1:4 + as.integer(sub("s", "", s))
  drawn <- function(formula, de) {
    h <- plot_crosscondition_design_heatmaps(de, md, formula)$all
    list(order = as.character(h@top_annotation@anno_list$Condition@fun@var_env$value), col = h@top_annotation@anno_list$Condition@color_mapping@colors)
  }
  a <- drawn("~ Condition", de); b <- drawn("~ Batch + Condition", de); c <- drawn("~ Condition", de[!names(de) %in% c("rawcounts_s1", "rawcounts_s2")])
  expect_equal(unique(a$order), c("KO", "WT", "HET"))
  expect_equal(b$col[names(a$col)], a$col)
  expect_equal(c$col[c("KO", "HET")], a$col[c("KO", "HET")])
  expect_equal(toupper(substr(unname(a$col), 1, 7)), toupper(unname(colors_of(scDAPP:::.set_metadata_levels(md))$Condition)))
})
