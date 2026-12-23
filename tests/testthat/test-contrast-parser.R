# The parser: names, arithmetic, errors, and the same answer on every way of writing the model

md <- sim_metadata(Treatment = c("Vehicle", "Drug"), Genotype = c("WT", "KO"), n = 2)
md$Batch <- rep(c("b1", "b2"), 4); md$Age <- c(3, 5, 4, 6, 2, 7, 5, 4)
md <- scDAPP:::.read_sample_metadata(md)
frame <- function(f, d = md) stats::model.frame(f, d)
weights_of <- function(k, f, d = md) scDAPP:::.contrast_weights(k, model.matrix(f, d), frame(f, d))
m <- c(Vehicle_WT = 0.3, Drug_WT = 1.7, Vehicle_KO = -0.4, Drug_KO = 0.9); y <- unname(m[as.character(md$Condition)])
effect <- function(k, f, y, d = md) { X <- model.matrix(f, d); sum(weights_of(k, f, d) * qr.coef(qr(X), y)) }
TG <- ~ Treatment * Genotype
int <- (m[["Drug_KO"]] - m[["Vehicle_KO"]]) - (m[["Drug_WT"]] - m[["Vehicle_WT"]])

test_that("weights give the known answer", {
  expect_equal(effect("Drug - Vehicle", TG, y), m[["Drug_WT"]] - m[["Vehicle_WT"]])
  expect_equal(effect("TreatmentDrug - TreatmentVehicle", TG, y), m[["Drug_WT"]] - m[["Vehicle_WT"]])
  expect_equal(effect("KO - WT", TG, y), m[["Vehicle_KO"]] - m[["Vehicle_WT"]])
  expect_equal(effect("TreatmentDrug:GenotypeKO", TG, y), int)
  expect_equal(effect("Drug - Vehicle + TreatmentDrug:GenotypeKO", TG, y), m[["Drug_KO"]] - m[["Vehicle_KO"]])
  expect_equal(effect("Drug - Vehicle + 0.5*TreatmentDrug:GenotypeKO", TG, y), mean(m[c("Drug_WT", "Drug_KO")]) - mean(m[c("Vehicle_WT", "Vehicle_KO")]))
  expect_equal(effect("(Drug_KO - Vehicle_KO) - (Drug_WT - Vehicle_WT)", ~ Condition, y), int)
  expect_equal(effect("(Drug_KO + Drug_WT)/2 - (Vehicle_KO + Vehicle_WT)/2", ~ Condition, y), effect("Drug - Vehicle + 0.5*TreatmentDrug:GenotypeKO", TG, y))
  expect_equal(effect("-(Vehicle_KO - Drug_KO)", ~ Condition, y), m[["Drug_KO"]] - m[["Vehicle_KO"]])
  expect_equal(effect("Age", ~ Treatment + Age, 2 * (md$Treatment == "Drug") + 0.4 * md$Age), 0.4)
})

test_that("interactions can be written in any order, with or without column names", {
  w <- weights_of("TreatmentDrug:GenotypeKO", TG)
  expect_equal(weights_of("GenotypeKO:TreatmentDrug", TG), w)
  expect_equal(weights_of("Drug:KO", TG), w)
  expect_equal(weights_of("KO:TreatmentDrug", TG), w)
  expect_error(weights_of("Vehicle:KO", TG), "cannot be baselines")
  expect_error(weights_of("Drug:KO", ~ Treatment + Genotype), "not a term of this formula")
})

test_that("unusual names", {
  h <- scDAPP:::.read_sample_metadata(data.frame(Sample = 1:8, Condition = rep(c("Mock", "SARS-CoV-2"), each = 4), Batch = rep(c("A", "B 2"), 4), Time = factor(rep(c(3, 10), each = 2, times = 2))))
  expect_equal(unname(weights_of("`SARS-CoV-2` - Mock", ~ Condition, h)), c(0, 1))
  expect_equal(weights_of("`ConditionSARS-CoV-2`:`BatchB 2`", ~ Condition * Batch, h), weights_of("`SARS-CoV-2`:`B 2`", ~ Condition * Batch, h))
  expect_equal(unname(weights_of("Time10 - Time3", ~ Time, h)), c(0, 1))
  expect_equal(weights_of("`SARS-CoV-2` \u2013 Mock", ~ Condition, h), weights_of("`SARS-CoV-2` - Mock", ~ Condition, h))
  expect_error(weights_of("SARS-CoV-2 - Mock", ~ Condition, h), "needs backticks")
  expect_error(weights_of("10 - 3", ~ Time, h), "names no groups")
  text <- function(a, b, col, f) scDAPP:::.difference_text(a, b, col, frame(f, h))
  expect_equal(text("SARS-CoV-2", "Mock", "Condition", ~ Condition), "`SARS-CoV-2` - Mock")
  expect_equal(text("10", "3", "Time", ~ Time), "Time10 - Time3")
  for (p in list(c("SARS-CoV-2", "Mock", "Condition"), c("10", "3", "Time"), c("B 2", "A", "Batch"))) {
    f <- as.formula(paste("~", p[3])); expect_equal(unname(weights_of(text(p[1], p[2], p[3], f), f, h)), c(0, 1))
  }
})

test_that("mistakes stop with a useful message", {
  expect_error(weights_of("Drugg - Vehicle", TG), "'Drugg' was not found. Names that can be used: Vehicle, Drug, WT, KO, TreatmentDrug:GenotypeKO")
  expect_error(weights_of("GenotypeKO", TG), "add up to 1, not 0. Write a difference, such as 'KO - WT'")
  expect_error(weights_of("(Drug_KO + Drug_WT) - Vehicle_KO", ~ Condition), "add up to 1")
  expect_error(weights_of("Drug - Vehicle + ", TG), "Check the signs")
  expect_error(weights_of("(Drug - Vehicle", TG), "Check the signs")
  expect_error(weights_of("Drug * Vehicle", TG), "can only add")
  expect_error(weights_of("Drug - Vehicle + 1", TG), "can only add")
  expect_error(weights_of("Drug - Drug", TG), "cancels out")
  expect_error(weights_of("system('ls')", TG), "cannot be used|not found")
  expect_error(weights_of("Treatment;Drug;Vehicle", TG), "DESeq2-style.*'Drug - Vehicle'")
  expect_error(weights_of("name=TreatmentDrug.GenotypeKO", TG), "'TreatmentDrug:GenotypeKO'")
  two <- scDAPP:::.read_sample_metadata(data.frame(Sample = 1:4, Condition = c("KO", "KO", "WT", "WT"), Genotype = c("WT", "KO", "WT", "KO")))
  expect_error(weights_of("KO - WT", ~ Condition + Genotype, two), "more than one column. Use one of: ConditionKO, GenotypeKO")
  expect_equal(unname(weights_of("ConditionKO - ConditionWT", ~ Condition + Genotype, two)), c(0, -1, 0))
})

test_that("the same comparison on a design without an intercept", {
  for (f in list(~ Condition, ~ Condition + Batch, TG, ~ Treatment + Age)) {
    X <- model.matrix(f, md); terms <- attr(terms(f), "term.labels"); C <- model.matrix(as.formula(paste("~ 0 +", paste(terms, collapse = " + "))), md)
    set.seed(1); y <- rnorm(nrow(md))
    for (k in colnames(X)[-1]) { w <- setNames(as.numeric(colnames(X) == k), colnames(X))
      expect_equal(sum(scDAPP:::.translate_contrast(w, X, C) * qr.coef(qr(C), y)), qr.coef(qr(X), y)[[k]]) }
  }
})

test_that("missing groups: right answer or none", {
  w <- weights_of("(Drug_KO - Vehicle_KO) - (Drug_WT - Vehicle_WT)", ~ Condition)
  check <- function(k, f, drop, truth) {
    keep <- md$Condition != drop; X <- model.matrix(f, md[keep, ]); e <- scDAPP:::.estimable_contrast(X, weights_of(k, f))
    if (is.null(e)) return(expect_true(is.na(truth)))
    expect_equal(sum(e * qr.coef(qr(X[, names(e)]), y[keep])), truth)
  }
  # the baseline is missing: comparisons between the others keep their meaning
  check("Drug_KO - Vehicle_KO", ~ Condition, "Vehicle_WT", m[["Drug_KO"]] - m[["Vehicle_KO"]])
  check("Drug_WT - Vehicle_WT", ~ Condition, "Vehicle_WT", NA)
  check("(Drug_KO - Vehicle_KO) - (Drug_WT - Vehicle_WT)", ~ Condition, "Drug_KO", NA)
  check("Drug - Vehicle", TG, "Drug_KO", m[["Drug_WT"]] - m[["Vehicle_WT"]])
  check("TreatmentDrug:GenotypeKO", TG, "Drug_KO", NA)
  check("Drug - Vehicle", TG, "Vehicle_WT", NA)
  check("Drug - Vehicle + TreatmentDrug:GenotypeKO", TG, "Vehicle_WT", m[["Drug_KO"]] - m[["Vehicle_KO"]])
})
