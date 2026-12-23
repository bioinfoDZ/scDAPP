# Single-cell mode: two groups of Condition, once as c0/c1 and once as a contrast the other way round.
# Used by run_full_pipeline.R. Condition is as in the fixture, so a saved integration can be reused.
sample_metadata <- utils::read.csv(sample_metadata)
comps <- data.frame(c0 = c("COVID_MILD", NA), c1 = c("COVID_SEV", NA), contrast = c(NA, "COVID_MILD - COVID_SEV"), label = c("", "reversed"))
