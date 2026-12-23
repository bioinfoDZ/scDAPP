# The samples, group order and names behind the comparison plots, for one row of each kind of formula,
# with first-appearance order and with a supplied order

base <- sim_metadata(Treatment = c("Vehicle", "Drug"), Genotype = c("WT", "KO"), n = 3); base$Batch <- rep(c("b1", "b2", "b1"), 4); base$Age <- c(41, 50, 63, 55, 39, 60, 44, 52, 58, 47, 61, 36)
supplied <- base; supplied$Treatment <- factor(base$Treatment, c("Drug", "Vehicle")); supplied$Condition <- factor(base$Condition, c("Drug_KO", "Vehicle_KO", "Drug_WT", "Vehicle_WT")); supplied$Code <- factor(base$Code, rev(base$Code))
obj <- sim_object(base, function(row) c(A = 2 * (row$Treatment == "Drug")), cells = 60)
comps <- data.frame(
  formula = c("~ Condition", "~ Condition + Batch", "~ Condition + Batch", "~ Treatment + Genotype", "~ Treatment * Genotype", "~ Treatment * Genotype", "~ Condition", "~ Condition + Age"),
  contrast = c("Drug_KO - Vehicle_KO", "Drug_WT - Vehicle_WT", "b2 - b1", "Drug - Vehicle", "KO - WT", "TreatmentDrug:GenotypeKO", "(Drug_KO + Drug_WT)/2 - Vehicle_WT", "Age"),
  label = c("two", "two_batch", "batch", "additive", "baseline", "interaction", "average", "age")
)
rows_of <- function(md) { k <- comps; if (is.factor(md$Treatment)) k$contrast[6] <- "Vehicle:KO"   # the baseline is Drug here
    suppressMessages(scDAPP:::.resolve_comparisons(k, md)) }

for (kind in c("first appearance", "supplied")) test_that(paste("dot plot and composition heatmap show the compared samples in order:", kind), {
  md <- if (kind == "supplied") supplied else base; got <- rows_of(md)
  comp <- quiet(compositional_analysis_module(obj, got$comps, md, out_dir(), "seurat_clusters", "propeller"))$composition_plots
  for (lab in comps$label) {
    v <- got$rows[[lab]]$view
    expect_equal(as.character(v$samples$group), as.character(sort(v$samples$group)))
    p <- plot_crosscondition_deg_dotplot(obj, paste0("g", 1:4), samples = v$samples, c0 = v$down, c1 = v$up, assay = "RNA")
    expect_equal(levels(p$data$id), v$samples$Code, info = lab)
    expect_equal(colnames(comp[[lab]]@matrix), v$samples$Code, info = lab)
    split <- comp[[lab]]@matrix_param$column_split
    if (nlevels(v$samples$group) > 1) expect_equal(as.character(split[[1]]), as.character(v$samples$group), info = lab) else expect_null(split)
  }
})

test_that("each group keeps its color in every plot", {
  md <- scDAPP:::.read_sample_metadata(base); col <- scDAPP:::.metadata_colors(md); rows <- rows_of(base)$rows
  expect_equal(scDAPP:::.side_colors(rows$two$view, col), unname(col$Condition[c("Drug_KO", "Vehicle_KO")]))
  expect_equal(scDAPP:::.side_colors(rows$baseline$view, col), unname(col$Genotype[c("KO", "WT")]))
  expect_equal(scDAPP:::.side_colors(rows$batch$view, col), unname(col$Batch[c("b2", "b1")]))
  umap <- scDAPP:::.subset_dimplots(scDAPP:::.apply_sample_metadata(obj, base), "seurat_clusters", "umap")$condition
  drawn <- unique(ggplot2::layer_data(umap)$colour); expect_setequal(toupper(drawn), toupper(unname(col$Condition)))
})

test_that("the pseudobulk heatmap shows all samples, with a Condition bar unless a column is a copy of it", {
  de <- data.frame(gene_symbol = paste0("g", 1:4), logFC = c(2, 1, -1, -2), PValue = 0.01); for (s in base$Code) de[[paste0("rawcounts_", s)]] <- 1:4 * nchar(s) + as.integer(sub("s", "", s))
  bars <- function(f, md = base) { h <- plot_crosscondition_design_heatmaps(de, md, f)$all; expect_equal(ncol(h@matrix), nrow(md)); names(h@top_annotation@anno_list) }
  expect_equal(bars("~ Treatment * Genotype"), c("Treatment", "Genotype", "Condition")); expect_equal(bars("~ Condition + Batch"), c("Condition", "Batch"))
  expect_equal(bars("~ Treatment", transform(base, Condition = Treatment)), "Treatment")
})

test_that("the DEG bar plot names groups, or Up and Down", {
  n <- function(a, b) matrix(c(3L, 5L), 1, dimnames = list("cluster_1", c(a, b)))
  two <- plot_crosscondition_deg_barplot(n("WT", "KO"), "WT", "KO"); ud <- plot_crosscondition_deg_barplot(n("Down", "Up"), "Down", "Up")
  expect_equal(two$labels$caption, "Left (negative): higher in WT  |  Right (positive): higher in KO"); expect_equal(ud$labels$caption, "Left (negative): Down  |  Right (positive): Up")
  expect_equal(ggplot2::layer_data(ud)$fill, ggplot2::layer_data(two)$fill)
})

test_that("the report says what positive and negative mean", {
  say <- vapply(rows_of(base)$rows, scDAPP:::.direction_text, "")
  expect_match(say[["two"]], "higher expression in \\*\\*Drug_KO\\*\\*, and negative means higher expression in \\*\\*Vehicle_KO\\*\\*\\.$")
  expect_match(say[["baseline"]], "\\*\\*KO\\*\\*.*\\(in Treatment = Vehicle \\(baseline\\)\\)")
  expect_match(say[["interaction"]], "not one group against another.*`` TreatmentDrug:GenotypeKO `` is above zero")
  expect_match(say[["age"]], "trend.*goes up with Age")
})

test_that("large heatmaps draw evenly spaced cells of every group and sample", {
  group <- factor(rep(c("a", "b", "c"), c(5000, 30, 900)), levels = c("a", "b", "c", "unused")); pick <- scDAPP:::.cells_to_draw(group)
  expect_equal(as.integer(table(group[pick])), c(667, 30, 667, 0)); expect_false(is.unsorted(pick)); expect_false(anyDuplicated(pick) > 0)
  sample <- rep(1:10, each = 500); expect_setequal(sample[pick[pick <= 5000]], 1:10)
  expect_equal(scDAPP:::.cells_to_draw(group[4990:5030]), 1:41)
})
