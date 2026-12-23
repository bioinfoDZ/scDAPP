# Paired samples, for Dream and paired Milo. The pairs are made up: one MILD and one SEV sample of each batch.
# Used by run_full_pipeline.R. Condition is as in the fixture, so a saved integration can be reused.
sample_metadata <- utils::read.csv(sample_metadata)
sample_metadata$Patient <- ave(seq_len(nrow(sample_metadata)), sample_metadata$Condition, FUN = seq_along)   # numbers on purpose
comps <- data.frame(
  c0 = c("COVID_MILD", NA), c1 = c("COVID_SEV", NA),
  formula = c("~ Condition + (1|Patient)", "~ Condition * Batch + (1|Patient)"),
  contrast = c(NA, "ConditionCOVID_SEV:BatchJa005E"), label = c("paired", "paired_interaction")
)
