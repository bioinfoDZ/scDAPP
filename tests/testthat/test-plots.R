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
  axis <- function(down, up) { x <- ggplot2::ggplot_build(plot_crosscondition_deg_barplot(matrix(c(down, up), 1, dimnames = list("cluster_1", c("Down", "Up"))), "Down", "Up"))$layout$panel_params[[1]]$x$breaks; x[!is.na(x)] }
  for (n in list(c(0, 0), c(0, 1), c(2, 1), c(140, 30))) { x <- axis(n[1], n[2]); expect_gt(length(x), 1); expect_equal(x, round(x)); expect_true(0 %in% x) }   # whole genes, also when there are none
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

test_that("long titles and names break into lines instead of being cut off, and nothing is lost", {
  wrap <- scDAPP:::.wrap_text; long <- "MILD_vs_SEV_in_Ja001E__formula_Severity_by_Batch"; contrast <- "contrast: (MILD_Ja001E - SEV_Ja001E) - (MILD_Ja005E - SEV_Ja005E)"
  expect_equal(wrap(c("short", contrast), 40), c("short", "contrast: (MILD_Ja001E - SEV_Ja001E) -", "(MILD_Ja005E - SEV_Ja005E)"))   # at spaces, never inside a name that fits
  expect_equal(paste(wrap(long, 40), collapse = ""), long); expect_lte(max(nchar(wrap(long, 40))), 41)
  expect_equal(wrap(c("", "NoPlaceToBreakThisName"), 10), c("", "NoPlaceToBreakThisName")); expect_null(scDAPP:::.wrap_title(NULL, 10)); expect_equal(scDAPP:::.wrap_title(c("a b", "c"), 2), "a\nb\nc")
  title <- function(p) max(nchar(strsplit(p, "\n")[[1]]))
  de <- data.frame(gene_symbol = paste0("g", 1:4), logFC = c(2, 1, -1, -2), PValue = 0.01); for (s in base$Code) de[[paste0("rawcounts_", s)]] <- 1:4
  expect_lte(title(plot_crosscondition_design_heatmaps(de, base, "~ Condition", contrast, long, "cluster_1")$all@column_title), 56)
  dots <- plot_crosscondition_deg_dotplot(obj, paste0("g", 1:4), c0 = "Vehicle_WT", c1 = "Drug_KO", assay = "RNA", title = paste0(long, ": cluster_1"))
  expect_lte(title(dots$labels$title), 51); expect_equal(gsub("\n", " ", dots$labels$title), paste0(long, ": cluster_1"))
})

test_that("group names tilt only when they would run into each other", {
  rot <- function(...) { n <- c(...); scDAPP:::.group_name_rot(factor(rep(names(n), n), levels = c(names(n), "unused"))) }
  expect_equal(rot(SEV_Ja005E = 300, MILD_Ja005E = 180, SEV_Ja001E = 340, MILD_Ja001E = 160), 45); expect_equal(rot("KO / Drug" = 2, "WT / Drug" = 2, "KO / Vehicle" = 2, "WT / Vehicle" = 2), 45)
  expect_equal(rot(COVID_SEV = 700, COVID_MILD = 400), 0); expect_equal(rot(A = 5, B = 5, C = 5, D = 5), 0); expect_equal(rot(All = 5), 0)
})

test_that("heatmaps are white at zero, also when most values have the same sign", {
  mostly_low <- matrix(c(rep(-0.5, 95), rep(4, 5)), 1); col <- scDAPP:::.colors_around_zero(mostly_low)
  expect_equal(substr(col(0), 1, 7), "#EEEEEE"); expect_equal(substr(col(c(-9, 9)), 1, 7), c("#0000FF", "#FF0000")); expect_null(scDAPP:::.colors_around_zero(matrix(0, 2, 2)))
  sparse <- matrix(c(rep(-0.05, 19800), seq(1, 5, length.out = 200)), 2); red <- function(x) col2rgb(scDAPP:::.colors_around_zero(sparse)(x))["red", 1]; expect_gt(red(-0.05), 220)   # the background stays pale
  set.seed(1); even <- matrix(rnorm(500), 10); expect_equal(scDAPP:::.colors_around_zero(even)(even), ComplexHeatmap::Heatmap(even)@matrix_color_mapping@col_fun(even))   # as before for the others
})

test_that("pathway names keep their row, and get smaller when there are too many for the page", {
  rows <- function(n) data.frame(pathway_id = sprintf("REACTOME_PATHWAY_%02d_WITH_A_LONG_NAME_THAT_TAKES_MORE_THAN_ONE_LINE", seq_len(n)), pathway = "old", NES = seq(2, -2, length.out = n), padj = 0.01, cluster = "cluster_1")
  few <- scDAPP:::.pathway_summary_dotplot(rows(5), "R", "label\nformula: ~ Condition"); many <- scDAPP:::.pathway_summary_dotplot(rows(45), "R", "label")
  size <- function(p) p$theme$axis.text.y$size; expect_equal(size(few), 8); expect_lt(size(many), 7); expect_equal(few$labels$subtitle, "label\nformula: ~ Condition")
  for (p in list(few, many)) { expect_equal(gsub("[ \n]", "_", as.character(p$data$pathway)), p$data$pathway_id); expect_equal(rev(levels(p$data$pathway)), as.character(p$data$pathway)) }   # highest NES on top
})

test_that("composition heatmaps grow with the number of clusters and long sample names, and numbers fit their cells", {
  tab <- function(clusters, letters) matrix(0.25, clusters, 24, dimnames = list(NULL, paste0(strrep("s", letters - 2), 10:33))); h <- scDAPP:::.composition_fig_height
  expect_equal(h(tab(7, 10)), 7); expect_equal(h(NULL), 7); expect_gt(h(tab(30, 10)), 8); expect_gt(h(tab(18, 42)), h(tab(18, 10)) + 2); expect_equal(h(tab(200, 42)), 20)
  size <- function(w, h) { grDevices::pdf(NULL, 7, 7); on.exit(grDevices::dev.off()); scDAPP:::.write_in_cells(matrix(0.25))(1, 1, grid::unit(0.5, "npc"), grid::unit(0.5, "npc"), grid::unit(w, "points"), grid::unit(h, "points"), "white")$gp$fontsize }
  expect_equal(size(50, 30), 10); expect_equal(size(14.7, 30), 7); expect_equal(size(50, 5.5), 5)
})
