test_that("Dream directions", check_directions("Dream", transform(dir_comps, formula = "~ Condition + (1|Patient)")))
