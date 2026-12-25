# Rules for the comps table, and what preflight says

md <- sim_metadata(Treatment = c("Vehicle", "Drug"), Genotype = c("WT", "KO"), n = 3)
md$Batch <- rep(c("b1", "b2", "b1"), 4); md$Age <- c(41, 50, 63, 55, 39, 60, 44, 52, 58, 47, 61, 36)
fill <- function(..., d = md, pb = TRUE) normalize_comps(data.frame(..., stringsAsFactors = FALSE), d, pb)
TG <- "~ Treatment * Genotype"

test_that("c0/c1 and a plain contrast mean the same", {
  a <- fill(c0 = "Vehicle_WT", c1 = "Drug_WT"); b <- fill(contrast = "Drug_WT - Vehicle_WT"); c <- fill(c0 = "Vehicle_WT", c1 = "Drug_WT", contrast = "ConditionDrug_WT - ConditionVehicle_WT")
  expect_equal(a, b)
  expect_equal(a$label, "Drug_WT_vs_Vehicle_WT"); expect_equal(a$contrast, "Drug_WT - Vehicle_WT")
  expect_equal(c[c("c0", "c1", "label")], a[c("c0", "c1", "label")])
  expect_warning(old <- fill(c1 = "Drug_WT", c2 = "Vehicle_WT"), "renamed to 'c0'"); expect_equal(old$label, a$label)
})

test_that("resolving twice changes nothing, and says nothing", {
  raw <- data.frame(c0 = c("Vehicle_WT", NA, "Vehicle_WT", NA), c1 = c("Drug_WT", NA, "Drug_WT", ""), formula = c(NA, TG, "~ Condition + Batch", "~ Condition"),
                    contrast = c("", "TreatmentDrug:GenotypeKO", NA, "(Drug_KO + Drug_WT)/2 - Vehicle_WT"), label = c("", "x", "", "avg"))
  once <- normalize_comps(raw, md)
  expect_silent(twice <- normalize_comps(once, md))
  expect_equal(once, twice)
  expect_equal(once$c1, c("Drug_WT", NA, "Drug_WT", NA))
  expect_equal(normalize_comps(transform(raw, c0 = factor(c0), c1 = factor(c1)), md), once)
})

test_that("automatic labels say what is compared, and stay unique", {
  x <- fill(formula = TG, contrast = c("Drug - Vehicle", "KO - WT", "Drug - Vehicle + Drug:KO", "Drug - Vehicle + KO - WT + Drug:KO"))
  expect_equal(x$label, paste0(c("Drug_vs_Vehicle_in_WT", "KO_vs_WT_in_Vehicle", "Drug_vs_Vehicle_in_KO", "Drug_KO_vs_Vehicle_WT"), "__formula_Treatment_by_Genotype"))
  expect_true(all(is.na(x$c0)))
  expect_equal(fill(formula = "~ Treatment * Age", contrast = "Drug - Vehicle")$label, "Drug_vs_Vehicle_at_Age_0__formula_Treatment_by_Age")
  expect_error(fill(formula = TG, contrast = "Drug:KO"), "Give this row a label")
  # a table from before c0/c1 were optional
  expect_message(o <- fill(c0 = "Vehicle_WT", c1 = "Drug_WT", formula = "~ Condition + Batch", contrast = "b2 - b1", label = "batch"), "c0 and c1 are not used for 'batch'")
  expect_equal(c(o$c0, o$c1), c(NA_character_, NA_character_))
  expect_error(fill(contrast = rep("Drug_WT - Vehicle_WT", 2)), "Duplicate comps labels: rows 1 and 2")
  expect_error(fill(c0 = "Vehicle_WT", c1 = "Drug_WT", label = "a/b"), "folder name")
})

test_that("unclear rows stop, with the row named", {
  expect_error(fill(c0 = c("Vehicle_WT", "Vehicle_WT"), c1 = c("Drug_WT", NA)), "comps row 2: Fill in both c0 and c1")
  expect_error(fill(formula = "~ Condition", label = "z"), "comps row 1 \\(z\\): Fill in c0 and c1, or write a contrast")
  expect_error(fill(c0 = "Vehicle_WT", c1 = "Drug"), "'Drug' is not in the Condition column.*Vehicle_WT, Drug_WT")
  expect_error(fill(c0 = "Vehicle_WT", c1 = "Vehicle_WT"), "same group")
  expect_error(fill(c0 = "Vehicle_WT", c1 = "Drug_WT", contrast = "Vehicle_WT - Drug_WT"), "compares 'Vehicle_WT' with 'Drug_WT'")
  expect_error(fill(c0 = "Vehicle_WT", c1 = "Drug_WT", formula = TG), "does not use Condition.*'Drug - Vehicle'")
})

test_that("formulas that cannot work stop before the run", {
  one <- list(c0 = "Vehicle_WT", c1 = "Drug_WT")
  expect_error(do.call(fill, c(one, formula = "~ Condition + Sex")), "not in sample_metadata: Sex")
  expect_error(do.call(fill, c(one, formula = "~ Condition + Age", list(d = transform(md, Age = replace(Age, c(2, 5), NA))))), "Age, which has no value for: s2, s5")
  expect_error(do.call(fill, c(one, formula = "~ Condition + Batch", list(d = transform(md, Batch = replace(Batch, 2, ""))))), "Batch, which has no value for: s2")
  expect_silent(do.call(fill, c(one, list(d = transform(md, Age = NA)))))
  expect_error(do.call(fill, c(one, formula = "~ Condition + Batch", list(d = transform(md, Batch = Condition)))), "cannot be separated from the effect of Batch.*no Batch has samples on both sides")
  no_drug_ko <- md[md$Condition != "Drug_KO", ]
  expect_error(fill(formula = TG, contrast = "Drug:KO", label = "x", d = no_drug_ko), "every combination of Treatment and Genotype. There are none for Drug \\+ KO")
  expect_equal(fill(formula = TG, contrast = "Drug - Vehicle", d = no_drug_ko)$label, "Drug_vs_Vehicle_in_WT__formula_Treatment_by_Genotype")   # does not need it
  expect_error(fill(c0 = "Vehicle_WT", c1 = "Drug_WT", d = md[!duplicated(md$Condition), ]), "4 terms for 4 samples")
})

test_that("random effects other than (1|column) are named in the message", {
  p <- function(f) preflight_comparisons(md, data.frame(c0 = "Vehicle_WT", c1 = "Drug_WT", formula = f), DE_test = "Dream")
  expect_error(p("~ Condition + (Age|Batch)"), "\\(Age \\| Batch\\) is a random slope.*Use \\(1\\|Batch\\)")
  expect_error(p("~ Condition + (1 + Age | Batch)"), "random slope")
  expect_error(p("~ Condition + (1|Batch) + (0 + Age|Batch)"), "random slope")
  expect_error(p("~ Condition + (1|Genotype/Batch)"), "more than one column.*Use \\(1\\|Batch\\)")
  expect_error(p("~ Condition + 1|Batch"), "needs parentheses: \\(1\\|Batch\\)")
  expect_error(p("~ Condition + (1|`My batch`)"), "Rename it")
})

test_that("single-cell tests need two Condition groups, and ignore the rest", {
  two <- md[c(1, 4), ]
  expect_equal(fill(c0 = "Vehicle_WT", c1 = "Drug_WT", d = two, pb = FALSE)$label, "Drug_WT_vs_Vehicle_WT")
  expect_equal(fill(contrast = "Drug_WT - Vehicle_WT", d = two, pb = FALSE)$c0, "Vehicle_WT")
  expect_equal(fill(c0 = "Vehicle_WT", c1 = "Drug_WT", formula = "~ Condition + Batch", contrast = "b2 - b1", label = "x", pb = FALSE)$contrast, "Drug_WT - Vehicle_WT")
  expect_error(fill(contrast = "(Drug_KO + Drug_WT)/2 - Vehicle_WT", label = "x", pb = FALSE), "two Condition groups")
})

test_that("names with hyphens, spaces and numbers work in c0/c1", {
  h <- data.frame(Sample = 1:6, Condition = rep(c("SARS-CoV-2", "Mock 24h"), each = 3)); n <- data.frame(Sample = 1:6, Condition = rep(0:1, each = 3))
  expect_equal(fill(c0 = "Mock 24h", c1 = "SARS-CoV-2", d = h)[c("label", "contrast")], data.frame(label = "SARS-CoV-2_vs_Mock_24h", contrast = "`SARS-CoV-2` - `Mock 24h`"))
  expect_equal(fill(c0 = 0, c1 = 1, d = n)[c("label", "contrast", "c0")], data.frame(label = "1_vs_0", contrast = "Condition1 - Condition0", c0 = "0"))
})

test_that("preflight explains each row", {
  text <- paste(capture_messages(preflight_comparisons(md, data.frame(
    formula = c(TG, TG, TG, "~ Condition + Age", rep("~ Treatment * Age", 3)), contrast = c("Drug - Vehicle", "Drug:KO", "Drug - Vehicle + Drug:KO", "Age", "Drug - Vehicle", "Drug - Vehicle + 50*Drug:Age", "Drug - Vehicle + 50*Drug:Age + 50*Age"), label = c("a", "b", "c", "d", "e", "f", "g")
  ))), collapse = "\n")
  for (line in c("Baselines: Condition = Vehicle_WT, Treatment = Vehicle, Genotype = WT", "Numbers, fitted as a straight-line trend: Age",
                 "a  Drug vs Vehicle, in Genotype = WT (baseline)", "b  Drug:KO (Up / Down)", "c  Drug vs Vehicle, in Genotype = KO\n", "d  Age (Up / Down)", "e  Drug vs Vehicle, at Age = 0", "f  Drug vs Vehicle, at Age = 50\n", "g  Drug - Vehicle + 50*Drug:Age + 50*Age (Up / Down)\n"))
    expect_true(grepl(line, paste0(text, "\n"), fixed = TRUE), info = line)
  expect_warning(quiet_msg <- suppressMessages(preflight_comparisons(md[-(1:2), ], data.frame(c0 = "Vehicle_WT", c1 = "Drug_WT"))), "fewer than two samples in Vehicle_WT")
  expect_error(suppressMessages(preflight_comparisons(md, data.frame(c0 = "Vehicle_WT", c1 = "Drug_WT", formula = "~ Condition + (1|Batch)"))), "Dream")
})
