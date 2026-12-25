# Milo: any contrast, pairing for every comparison, and log2 fold changes in both kinds of model.
# Paired models need the fixed miloR. Point MILO_LIB at a library that has it.
skip_if_not_installed("miloR")

md <- sim_metadata(Treatment = c("Vehicle", "Drug"), Genotype = c("WT", "KO"), n = 4)
md$Patient <- paste0("P", (as.integer(sub("s", "", md$Code)) - 1) %% 4 + 1 + 4 * (md$Genotype == "KO"))   # each patient has one Vehicle and one Drug sample
# The drug triples cluster 1 in KO and does nothing in WT
obj <- sim_object(md, share = function(row) c(if (row$Condition == "Drug_KO") 3 else 1, 1, 1), cells = 120)
run <- function(comps, k = 20) quiet(milo_neighbourhood_da_module(obj, comps, md, out_dir(), "seurat_clusters", "pca", "umap", milo_k = k))$comparisons
in_cluster_1 <- function(one) mean(one$da$logFC[one$da$cluster == "1" & one$da$cluster_fraction > 0.9], na.rm = TRUE)
TG <- "~ Treatment * Genotype"
comps <- data.frame(formula = c("~ Condition", TG, TG, TG, "~ Condition"),
                    contrast = c("Drug_KO - Vehicle_KO", "Drug - Vehicle", "Drug:KO", "Drug - Vehicle + 0.5*Drug:KO", "(Drug_KO - Vehicle_KO) - (Drug_WT - Vehicle_WT)"),
                    label = c("drug_KO", "drug_WT", "interaction", "average", "interaction_C"))
truth <- c(drug_KO = log2(0.6 * 3), drug_WT = 0, interaction = log2(0.6 * 3), average = log2(0.6 * 3) / 2, interaction_C = log2(0.6 * 3))

test_that("every contrast is tested, in the right direction and in log2", {
  got <- run(comps)
  expect_false(any(vapply(got, `[[`, NA, "skipped")))
  expect_equal(vapply(got, in_cluster_1, 0), truth, tolerance = 0.35)
  expect_equal(got$interaction$da$PValue, got$interaction_C$da$PValue, tolerance = 1e-3)
  expect_equal(got$drug_WT$description, "Drug vs Vehicle, in Genotype = WT (baseline)")
  expect_equal(unique(got$interaction$da[c("up_label", "down_label")]), data.frame(up_label = "Up", down_label = "Down"), check.attributes = FALSE)
  # An increase has the same color in both plots
  color <- function(plot, kind) plot$scales$get_scales(kind)$map(c(-1, 1), limits = c(-1, 1))
  expect_equal(color(got$drug_KO$graph, "fill"), color(got$drug_KO$beeswarm, "colour")); expect_equal(color(got$drug_KO$graph, "fill"), c("#2166AC", "#B2182B"))
})

test_that("Milo starts from 10% of the cells, or 5% from 30,000 cells on, and says so", {
  expect_equal(vapply(c(100, 29999, 30000, 250000), scDAPP:::.milo_prop, 0), c(0.1, 0.1, 0.05, 0.05))
  info <- function() quiet(milo_neighbourhood_da_module(obj, comps[1, ], md, out_dir(), "seurat_clusters", "pca", "umap", milo_k = 20))$run_info
  small <- info(); expect_equal(small$prop, 0.1)
  local_mocked_bindings(.milo_prop = function(n_cells) 0.05, .package = "scDAPP"); large <- info()
  expect_equal(large$prop, 0.05); expect_lt(large$n_nhoods, small$n_nhoods)
})

test_that("weights are written out for limma", {
  text <- scDAPP:::.milo_contrast_string
  expect_equal(text(c(0, 1, 0), c("i", "a", "b")), "a"); expect_equal(text(c(0, 1, -1), c("i", "a", "b")), "a - b")
  expect_equal(text(c(0, -1, 0.5), c("i", "a", "b")), "- a + 0.5*b")
  w <- c(0, 0.5, -1 / 3, 1); x <- c("i", "a", "b", "c")
  expect_equal(unname(limma::makeContrasts(contrasts = text(w, x), levels = x)[, 1]), w)
})

test_that("a formula can be rewritten so that its last term is the comparison", {
  d <- scDAPP:::.read_sample_metadata(md); X <- model.matrix(~ Treatment * Genotype, d); set.seed(1); y <- rnorm(nrow(d)); b <- qr.coef(qr(X), y)
  for (w in list(c(0, 1, 0, 0), c(0, 1, 0, 0.5), c(0, 0, 0, 1), c(0, 1, -1, 0))) {
    Z <- scDAPP:::.design_with_contrast_last(X, w); expect_equal(unname(Z[, 1]), rep(1, nrow(Z)))
    expect_equal(unname(qr.coef(qr(Z), y)[4]), sum(w * b))
  }
})

test_that("paired rows stop when miloR cannot fit them, before anything runs", {
  local_mocked_bindings(.milo_can_pair = function() FALSE, .package = "scDAPP")
  paired <- data.frame(contrast = "Drug_KO - Vehicle_KO", formula = "~ Condition + (1|Patient)", label = "p")
  expect_error(run(paired), "'p' is paired. Install the fixed version")
  expect_error(suppressMessages(preflight_comparisons(md, paired, DE_test = "Dream", run_MILO = TRUE)), "install_github\\(\"MarioniLab/miloR@350cb64\"\\)")
  expect_message(preflight_comparisons(md, paired, DE_test = "Dream"), "Drug_KO vs Vehicle_KO")
  expect_message(preflight_comparisons(md, comps, run_MILO = TRUE), "Baselines")
  # the standalone modules decide before anything else runs: skip unless Milo was asked for
  decide <- function(x, rows = paired, pb = TRUE) scDAPP:::.decide_milo(x, rows, md, pb)
  expect_warning(expect_false(decide(NULL)), "Milo is skipped. .*is paired"); expect_error(decide(TRUE), "is paired")
  expect_true(decide(NULL, comps)); expect_false(decide(FALSE)); expect_warning(expect_false(decide(TRUE, comps, FALSE)), "Pseudobulk_mode is FALSE")
})

test_that("paired: every contrast keeps the pairing and is in log2", {
  skip_if_not(scDAPP:::.milo_can_pair(), "a miloR with the paired-model fix")
  got <- run(transform(comps, formula = paste(formula, "+ (1|Patient)"))[1:4, ])
  expect_equal(unname(vapply(got, `[[`, "", "pairing_status")), rep("glmm", 4))
  expect_equal(vapply(got, in_cluster_1, 0), truth[1:4], tolerance = 0.4)
  # A stronger effect, which 16 samples are enough to call: found in KO, not in WT
  obj <<- sim_object(md, share = function(row) c(if (row$Condition == "Drug_KO") 8 else 1, 1, 1), cells = 250)
  got <- run(data.frame(contrast = c("Drug_KO - Vehicle_KO", "Drug_WT - Vehicle_WT"), label = c("KO", "WT"), formula = "~ Condition + (1|Patient)"), k = 30)
  expect_gt(mean(got$KO$da$significant), 0.3); expect_equal(sum(got$WT$da$significant), 0)
})
