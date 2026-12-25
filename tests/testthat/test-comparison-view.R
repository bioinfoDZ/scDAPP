# Which samples a comparison shows, and what its directions are called

md <- sim_metadata(Treatment = c("Vehicle", "Drug"), Genotype = c("WT", "KO"), n = 2)
md$Batch <- rep(c("b1", "b2"), 4); md$Age <- c(3, 5, 4, 6, 2, 7, 5, 4)
md <- scDAPP:::.read_sample_metadata(md)
view <- function(k, f, d = md) { fr <- model.frame(f, d); scDAPP:::.comparison_view(scDAPP:::.contrast_weights(k, model.matrix(f, d), fr), fr, d) }
sees <- function(v, ...) { want <- list(...); expect_equal(sort(v$samples$Code), sort(want$codes)); expect_equal(c(v$up, v$down), want$names); if (!is.null(want$within)) expect_equal(v$within, want$within) }
codes <- function(cond) md$Code[eval(substitute(cond), md)]
TG <- ~ Treatment * Genotype

# The table of formulas in the plan, one row each
test_that("two-sided comparisons show their two sides", {
  sees(view("Drug_KO - Vehicle_KO", ~ Condition), codes = codes(Genotype == "KO"), names = c("Drug_KO", "Vehicle_KO"))
  sees(view("Drug_KO - Vehicle_KO", ~ Condition + Batch), codes = codes(Genotype == "KO"), names = c("Drug_KO", "Vehicle_KO"))
  sees(view("b2 - b1", ~ Condition + Batch), codes = md$Code, names = c("b2", "b1"))
  sees(view("Drug - Vehicle", ~ Treatment + Genotype), codes = md$Code, names = c("Drug", "Vehicle"), within = character())
  sees(view("Drug - Vehicle", TG), codes = codes(Genotype == "WT"), names = c("Drug", "Vehicle"), within = c(Genotype = "WT"))
  sees(view("Drug - Vehicle + TreatmentDrug:GenotypeKO", TG), codes = codes(Genotype == "KO"), names = c("Drug", "Vehicle"), within = c(Genotype = "KO"))
  sees(view("Drug - Vehicle", ~ Treatment * Age), codes = md$Code, names = c("Drug", "Vehicle"), within = c(Age = "0"))
  sees(view("Drug - Vehicle + KO - WT + Drug:KO", TG), codes = codes(Condition %in% c("Drug_KO", "Vehicle_WT")), names = c("Drug_KO", "Vehicle_WT"))
})

test_that("other comparisons show every group they use, as Up and Down", {
  ud <- c("Up", "Down")
  sees(view("TreatmentDrug:GenotypeKO", TG), codes = md$Code, names = ud)
  sees(view("Drug - Vehicle + 0.5*TreatmentDrug:GenotypeKO", TG), codes = md$Code, names = ud)
  sees(view("(Drug_KO + Drug_WT)/2 - Vehicle_WT", ~ Condition), codes = codes(Condition != "Vehicle_KO"), names = ud)
  a <- view("Age", ~ Condition + Age); sees(a, codes = md$Code, names = ud)
  expect_equal(md$Age[match(a$samples$Code, md$Code)], sort(md$Age))
  sees(view("Age", ~ Treatment * Age), codes = codes(Treatment == "Vehicle"), names = ud, within = c(Treatment = "Vehicle"))
  expect_equal(view("(Drug_KO - Vehicle_KO) - (Drug_WT - Vehicle_WT)", ~ Condition)$samples, view("Drug:KO", TG)$samples)
  expect_equal(levels(view("Drug:KO", TG)$samples$group), levels(md$Condition))
})

test_that("a third column that interacts is held at its baseline", {
  big <- sim_metadata(Treatment = c("Vehicle", "Drug"), Genotype = c("WT", "KO"), Time = c("D3", "D10"), n = 2)
  big <- scDAPP:::.read_sample_metadata(big)
  v <- view("TreatmentDrug:GenotypeKO", ~ Treatment * Genotype * Time, big)
  expect_equal(v$within, c(Time = "D3")); expect_setequal(v$samples$Code, big$Code[big$Time == "D3"])
  expect_equal(levels(v$samples$group), c("Vehicle_WT_D3", "Drug_WT_D3", "Vehicle_KO_D3", "Drug_KO_D3"))
})

test_that("samples come out in plotting order: first side first, supplied order within", {
  d <- md; d$Condition <- factor(d$Condition, levels = c("Drug_KO", "Vehicle_WT", "Drug_WT", "Vehicle_KO"))
  v <- view("(Drug_KO + Drug_WT)/2 - (Vehicle_KO + Vehicle_WT)/2", ~ Condition, d)
  expect_equal(levels(v$samples$group), levels(d$Condition))
  expect_equal(as.character(view("Vehicle_WT - Drug_KO", ~ Condition, d)$samples$group), rep(c("Vehicle_WT", "Drug_KO"), each = 2))
})

test_that("functions of a number work", {
  sees(view("Drug - Vehicle", ~ Treatment + log(Age)), codes = md$Code, names = c("Drug", "Vehicle"))
  sees(view("`log(Age)`", ~ Treatment + log(Age)), codes = md$Code, names = c("Up", "Down"))
  sees(view("Drug - Vehicle", ~ Treatment + poly(Age, 2)), codes = md$Code, names = c("Drug", "Vehicle"))
})

test_that("a number that the contrast sets is held at that value, not at 0", {
  held <- function(k, f) view(k, f)$within
  two <- c("Drug", "Vehicle")
  sees(view("Drug - Vehicle + 7*Drug:Age", ~ Treatment * Age), codes = md$Code, names = two, within = c(Age = "7"))
  sees(view("Drug - Vehicle + KO - WT + Drug:KO + 2.5*Drug:Age", ~ Treatment * Genotype + Treatment * Age), codes = codes(Condition %in% c("Drug_KO", "Vehicle_WT")), names = c("Drug_KO", "Vehicle_WT"), within = c(Age = "2.5"))
  sees(view("(Drug - Vehicle)/2 + 2*Drug:Age", ~ Treatment * Age), codes = md$Code, names = c("Up", "Down"), within = c(Age = "4"))
  sees(view("Drug - Vehicle + 7*Drug:Age + 7*Age", ~ Treatment * Age), codes = md$Code, names = c("Up", "Down"), within = character())   # Drug at 7, Vehicle at 0
  sees(view("Drug:Age", ~ Treatment * Age), codes = md$Code, names = c("Up", "Down"), within = character())
  b <- transform(md, BMI = c(21, 25, 24, 30, 22, 27, 26, 23))
  expect_equal(view("Drug - Vehicle + 7*Drug:Age", ~ Treatment * Age + Treatment * BMI, b)$within, c(Age = "7", BMI = "0"))
  curve <- view("`poly(Age, 2)2`", ~ Treatment + poly(Age, 2))
  sees(curve, codes = md$Code, names = c("Up", "Down")); expect_equal(md$Age[match(curve$samples$Code, md$Code)], sort(md$Age))
})

test_that("bars above heatmaps", {
  bars <- scDAPP:::.annotation_columns
  expect_equal(bars("~ Condition + Batch", md), c("Condition", "Batch"))
  expect_equal(bars("~ Treatment * Genotype", md), c("Treatment", "Genotype", "Condition"))
  expect_equal(bars("~ Condition + (1|Batch)", md), c("Batch", "Condition"))
  expect_equal(bars("~ Treatment", scDAPP:::.read_sample_metadata(transform(md, Condition = Treatment))), "Treatment")
})

# Many contrasts on many formulas, against facts that the rule does not use:
#   enough: the contrast can be estimated from the shown samples alone
#   needed: it can no longer be estimated without any one of the shown groups. Contrasts that add up effects of
#           columns that do not interact ("treatment plus batch") fit many sets of groups, so they are not counted.
#   names:  on two-sided rows, the mean of the first side minus the second equals the contrast
test_that("the rule holds for any formula and contrast", {
  set.seed(3)
  d <- sim_metadata(Batch = c("b1", "b2"), Time = c("D3", "D10"), Genotype = c("WT", "KO", "Het"), Treatment = c("Vehicle", "Drug", "Other"), n = 2)
  d$Condition <- paste(d$Treatment, d$Genotype, d$Time, sep = "_"); d$Age <- round(rnorm(nrow(d), 50, 10)); d$BMI <- round(rnorm(nrow(d), 25, 3), 1)
  d <- scDAPP:::.read_sample_metadata(d); rank <- function(m) qr(m, tol = 1e-9)$rank
  formulas <- list(~ Condition, ~ Condition + Batch + Age, ~ Treatment + Genotype, ~ Treatment + Genotype + Batch + Age, ~ Treatment * Genotype,
    ~ Treatment * Genotype + Batch + Age, ~ Treatment * Genotype * Time, ~ Treatment * Genotype * Time + Batch, ~ (Treatment + Genotype + Time)^2,
    ~ Treatment * Time + Genotype * Time, ~ Treatment + Treatment:Genotype, ~ Treatment * Age, ~ Treatment * Genotype + Treatment:Age,
    ~ Treatment * Genotype * Age, ~ Treatment * Age + Treatment * BMI, ~ Batch * Condition)
  tally <- c(contrasts = 0, not_enough = 0, extra = 0, wrong_name = 0)
  for (f in formulas) {
    X <- model.matrix(f, d); fr <- model.frame(f, d); p <- ncol(X); term <- attr(X, "assign"); beta <- rnorm(p)
    vars <- c(list(character()), lapply(attr(terms(f), "term.labels"), function(t) all.vars(str2lang(t))))[term + 1]
    one <- function(j, s = 1) replace(numeric(p), j, s); row <- function() X[sample(nrow(X), 1), ]
    W <- c(lapply(2:p, one), replicate(12, row() - row(), FALSE), replicate(12, (row() - row()) - (row() - row()), FALSE))
    for (t in unique(term[term > 0])) { j <- which(term == t); if (length(j) > 1) W <- c(W, list(one(j[1]) - one(j[2]), (one(j[1]) + one(j[2])) / 2)) }
    added <- vapply(vars, function(v) any(v %in% c("Batch", "Age", "BMI")), NA)
    for (w in Filter(function(w) any(abs(w) > 1e-10), W)) {
      names(w) <- colnames(X); v <- scDAPP:::.comparison_view(w, fr, d); k <- match(v$samples$Code, d$Code)
      can <- function(i) rank(rbind(X[i, , drop = FALSE], w)) == rank(X[i, , drop = FALSE])
      mixed <- !any(vapply(vars, function(t) all(unlist(vars[w != 0]) %in% t), NA))
      tally["contrasts"] <- tally["contrasts"] + 1
      tally["not_enough"] <- tally["not_enough"] + !can(k)
      if (!mixed && nlevels(v$samples$group) > 1) tally["extra"] <- tally["extra"] + any(vapply(levels(v$samples$group), function(g) can(k[v$samples$group != g]), NA))
      if (v$two_sided && !any(added[w != 0])) {
        y <- drop(X[, !added, drop = FALSE] %*% beta[!added]); side <- function(g) mean(y[k[v$samples$group == g]])
        tally["wrong_name"] <- tally["wrong_name"] + (abs(side(v$up) - side(v$down) - sum(w * beta)) > 1e-8)
      }
    }
  }
  message(paste(names(tally), tally, collapse = ", "))
  expect_gt(tally[["contrasts"]], 500)
  expect_equal(unname(tally[c("not_enough", "wrong_name")]), c(0, 0))
  expect_lte(tally[["extra"]], 2)
})
