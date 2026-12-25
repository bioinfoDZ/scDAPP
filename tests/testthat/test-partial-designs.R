# Formulas in which not every effect can be separated. A comparison still works if its own samples can answer it.

# Responders and non-responders, before and after. A patient is in one of the two groups, so the groups cannot be compared
# after adjusting for patient, but their changes can. Truth: A goes up by 0.5 in NR and by 2 in R.
md <- sim_metadata(Time = c("Before", "After"), Patient = paste0("P", 1:8), n = 1)
md$Response <- ifelse(md$Patient %in% paste0("P", 1:4), "NR", "R"); md$Condition <- paste(md$Response, md$Time, sep = "_")
own <- stats::setNames(c(-1, 1, 0.5, -0.5, 1, -1, -0.5, 0.5), paste0("P", 1:8))   # patients differ a lot
obj <- sim_object(md, function(row) c(A = (row$Time == "After") * (if (row$Response == "R") 2 else 0.5) + own[[row$Patient]]), cells = 90,
                  share = function(row) c(1, 1, 1 + 3 * (row$Condition == "R_After")))
f <- "~ Condition + Patient"
comps <- data.frame(formula = f, contrast = c("(R_After - R_Before) - (NR_After - NR_Before)", "R_After - R_Before"), label = c("change", "in_R"))

test_that("preflight accepts what can be answered, and names the problem otherwise", {
  expect_silent(suppressMessages(preflight_comparisons(md, comps, DE_test = "EdgeR-QLF")))
  expect_error(suppressMessages(preflight_comparisons(md, data.frame(formula = f, contrast = "R_Before - NR_Before", label = "x"))), "cannot be separated from the effect of Patient")
  three <- data.frame(Sample = paste0("s", 1:10), Condition = rep(c("A", "B", "C"), c(4, 4, 2)), Batch = c("b1", "b1", "b2", "b2", "b1", "b1", "b2", "b2", "b3", "b3"))   # C is all of batch 3
  row <- function(c0, c1, formula = "~ Condition + Batch") data.frame(c0 = c0, c1 = c1, formula = formula)
  expect_silent(suppressMessages(preflight_comparisons(three, row("A", "B"))))
  expect_error(suppressMessages(preflight_comparisons(three, row("A", "C"))), "cannot be separated from the effect of Batch")
  # Dream fits every effect, so it needs all of them
  three$Patient <- rep(paste0("p", 1:5), 2)
  expect_error(suppressMessages(preflight_comparisons(three, row("A", "B", "~ Condition + Batch + (1|Patient)"), DE_test = "Dream")), "cannot be separated from the rest of the formula")
})

for (test in c("EdgeR-LRT", "EdgeR-QLF", "DESeq2")) test_that(paste("differential expression is right:", test), {
  de <- run_de(obj, md, comps, test)
  lfc <- set_lfc(de, c("A", "B")); want <- c(change = 1.5, in_R = 2)
  expect_equal(nrow(lfc), 2 * 3 * 2)
  expect_lt(max(abs(lfc$logFC[lfc$set == "A"] - want[lfc$label[lfc$set == "A"]])), 0.45)
  expect_lt(max(abs(lfc$logFC[lfc$set == "B"])), 0.45)
})

test_that("composition and Milo are right", {
  comp <- quiet(compositional_analysis_module(obj, comps, md, out_dir(), "seurat_clusters", "propeller"))$composition_results
  three <- comp[grepl("3", comp$cluster), ]
  expect_equal(nrow(three), 2); expect_true(all(three$Tstatistic > 0)); expect_true(all(three$P.Value < 0.05))
  skip_if_not_installed("miloR")
  milo <- quiet(milo_neighbourhood_da_module(obj, comps, md, out_dir(), "seurat_clusters", "pca", "umap", milo_k = 20))
  da <- milo$comparisons$change$da
  expect_gt(mean(da$logFC[da$cluster == "3"]), 0.5); expect_lt(mean(da$logFC[da$cluster != "3"]), 0)
})
