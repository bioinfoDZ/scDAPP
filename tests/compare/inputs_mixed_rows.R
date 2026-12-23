# Two groups, a covariate, and an interaction, for tests other than the default.
# Used by run_full_pipeline.R. Condition is as in the fixture, so a saved integration can be reused.
sample_metadata <- utils::read.csv(sample_metadata)
comps <- data.frame(
  c0 = c("COVID_MILD", NA, NA), c1 = c("COVID_SEV", NA, NA),
  formula = c("~ Condition + Batch", "~ Condition + Batch", "~ Condition * Batch"),
  contrast = c(NA, "Ja005E - Ja001E", "COVID_SEV:Ja005E"), label = c("", "", "interaction")
)
