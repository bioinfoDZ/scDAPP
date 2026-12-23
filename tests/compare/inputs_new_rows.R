# One row for each kind of comparison, as data frames, with a group order that is not alphabetical.
# Used by run_full_pipeline.R.
sample_metadata <- utils::read.csv(sample_metadata)
sample_metadata$Severity <- factor(sub("COVID_", "", sample_metadata$Condition), levels = c("SEV", "MILD"))
sample_metadata$Batch <- factor(sample_metadata$Batch, levels = c("Ja005E", "Ja001E"))
sample_metadata$Condition <- factor(
  paste(sample_metadata$Severity, sample_metadata$Batch, sep = "_"),
  levels = c("SEV_Ja005E", "MILD_Ja005E", "SEV_Ja001E", "MILD_Ja001E")
)
sample_metadata$Age <- c(41, 66, 52, 38, 70, 59, 47, 63)   # made up
comps <- data.frame(
  c0 = c("MILD_Ja005E", rep(NA, 8)), c1 = c("SEV_Ja005E", rep(NA, 8)),
  formula = c("~ Condition", "~ Condition", "~ Condition", "~ Severity * Batch", "~ Severity * Batch", "~ Severity * Batch",
              "~ Severity + Batch", "~ Severity + Batch", "~ Severity + Age"),
  contrast = c(NA, "(MILD_Ja001E - SEV_Ja001E) - (MILD_Ja005E - SEV_Ja005E)", "(MILD_Ja001E + MILD_Ja005E)/2 - (SEV_Ja001E + SEV_Ja005E)/2",
               "MILD - SEV", "MILD - SEV + MILD:Ja001E", "MILD:Ja001E", "MILD - SEV", "Ja001E - Ja005E", "Age"),
  label = c("", "interaction_C", "average", "", "", "interaction", "", "", "age")
)
