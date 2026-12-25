# Every comps table in the cookbook, read from the document itself, so that the two cannot drift apart.
# Each row is compared with arithmetic on known group means, and its directions with the text.

doc <- Filter(file.exists, c(
  Sys.getenv("SCDAPP_COOKBOOK"),
  test_path("../../Documentation/Comparative_Designs.md")
))[1]
lines <- if (is.na(doc)) character() else readLines(doc)
cells <- function(x) {
  x <- gsub("\\|", "\001", x, fixed = TRUE)
  x <- strsplit(sub("^\\s*\\|", "", sub("\\|\\s*$", "", x)), "|", fixed = TRUE)[[1]]
  trimws(gsub("`", "", gsub("\001", "|", x, fixed = TRUE)))
}
tables <- list(); section <- ""; i <- 1
while (i <= length(lines)) {
  if (grepl("^#{2,3} [0-9]", lines[i])) section <- sub("^#+ ([0-9]+[ab]?).*", "\\1", lines[i])
  if (grepl("^\\|", lines[i])) {
    end <- i; while (end < length(lines) && grepl("^\\|", lines[end + 1])) end <- end + 1
    head <- cells(lines[i]); body <- lapply(lines[(i + 2):end], function(z) { z <- cells(paste0(z, " ")); length(z) <- length(head); replace(z, is.na(z), "") })
    kind <- if ("Sample" %in% head) "samples" else if (any(c("c0", "contrast") %in% head) && !"Problem" %in% head) "comps"
    if (nzchar(section) && !is.null(kind)) tables[[paste(section, kind)]] <- stats::setNames(as.data.frame(do.call(rbind, body)), head)
    i <- end
  }
  i <- i + 1
}
means <- function(x) { set.seed(11); u <- unique(x); stats::setNames(round(stats::rnorm(length(u)), 2), u) }
check <- function(section, samples, y, truth, directions, comps = tables[[paste(section, "comps")]]) {
  if ("Age" %in% names(samples)) samples$Age <- as.numeric(samples$Age)
  got <- suppressMessages(scDAPP:::.resolve_comparisons(comps, samples))
  expect_equal(length(got$rows), length(truth))
  for (i in seq_along(truth)) {
    row <- got$rows[[i]]
    w <- scDAPP:::.estimable_contrast(row$design, row$weights)
    expect_equal(sum(w * qr.coef(qr(row$design[, names(w)]), y)), truth[i], tolerance = 1e-8, info = paste(section, row$label))
    expect_equal(paste(row$view$up, row$view$down, sep = " / "), directions[i], info = paste(section, row$label))
  }
}
ready <- function() { skip_if(is.na(doc)); skip_if_not("8b comps" %in% names(tables), "the cookbook for this version") }
ud <- "Up / Down"

test_that("sections 2 to 4", {
  ready()
  s <- tables[["2 samples"]]; m <- means(s$Condition); check("2", s, m[s$Condition], m[["Treatment"]] - m[["Control"]], "Treatment / Control")
  s <- tables[["3 samples"]]; m <- means(s$Condition)
  check("3", s, m[s$Condition], c(m[["Treatment"]] - m[["Control"]], m[["Other"]] - m[["Control"]], m[["Other"]] - m[["Treatment"]]), c("Treatment / Control", "Other / Control", "Other / Treatment"))
  s <- tables[["4 samples"]]; comps <- tables[["4 comps"]]; tc <- "Treatment / Control"
  group <- c(Control = 0, Treatment = 1.3)[s$Condition]; batch <- c(BatchA = 0, BatchB = -0.8)[s$Batch]; age <- 0.03 * (as.numeric(s$Age) - 50)
  check("4", s, group + batch, c(1.3, -0.8), c(tc, "BatchB / BatchA"), comps[c(1, 4), ])
  check("4", s, group + age, c(1.3, 0.03), c(tc, ud), comps[c(2, 5), ])
  check("4", s, group + batch + age, 1.3, tc, comps[3, ])
})

test_that("section 5: both ways of writing an interaction agree", {
  ready()
  s <- tables[["5 samples"]]; m <- means(s$Condition); y <- m[s$Condition]; e <- function(g) m[[paste0("Drug_", g)]] - m[[paste0("Vehicle_", g)]]
  check("5a", s, y, c(e("WT"), e("KO"), e("KO") - e("WT"), (e("KO") + e("WT")) / 2), c("Drug_WT / Vehicle_WT", "Drug_KO / Vehicle_KO", ud, ud))
  check("5b", s, y, c(e("WT"), m[["Vehicle_KO"]] - m[["Vehicle_WT"]], e("KO") - e("WT"), e("KO"), (e("KO") + e("WT")) / 2), c("Drug / Vehicle", "KO / WT", ud, "Drug / Vehicle", ud))
})

test_that("sections 6 and 7", {
  ready()
  s <- tables[["6a samples"]]; check("6a", s, c(Before = 0, After = 1.1)[s$Condition], 1.1, "After / Before")
  s <- tables[["6b samples"]]; m <- means(s$Condition); q <- function(r) m[[paste0(r, "_After")]] - m[[paste0(r, "_Before")]]
  check("6b", s, m[s$Condition], c(q("NonResponder"), q("Responder"), q("Responder") - q("NonResponder")), c("NonResponder_After / NonResponder_Before", "Responder_After / Responder_Before", ud))
  s <- tables[["7 samples"]]; m <- means(s$Condition)
  check("7", s, m[s$Condition], mean(m[c("Treatment_D3", "Treatment_D10")]) - mean(m[c("Control_D3", "Control_D10")]), ud)
})

test_that("section 8: three factors, both ways", {
  ready()
  s <- tables[["8 samples"]]; m <- means(s$Condition); y <- m[s$Condition]
  g <- function(type, day) m[[paste(type, "Treated", day, sep = "_")]] - m[[paste(type, "Untreated", day, sep = "_")]]; x <- function(day) g("KO", day) - g("WT", day)
  truth <- c(g("WT", "D3"), g("KO", "D3"), x("D3"), x("D10"), (g("KO", "D3") + g("KO", "D10")) / 2, x("D10") - x("D3"))
  check("8a", s, y, truth, c("WT_Treated_D3 / WT_Untreated_D3", "KO_Treated_D3 / KO_Untreated_D3", rep(ud, 4)))
  check("8b", s, y, truth, c("Treated / Untreated", "Treated / Untreated", rep(ud, 4)))
  before <- transform(s[s$Treatment == "Untreated" & s$Time == "D3", ], Time = "D0", Sample = paste0(Sample, "_0"), Code = paste0(Code, "_0"), Condition = sub("D3", "D0", Condition))
  # with D0 listed first, the plain treatment effect would be the one on D0
  expect_error(check("8b", rbind(before, s), 1, 1, ud), "every combination of .*Time.*D0")
  check("8b", rbind(s, before), c(y, stats::rnorm(nrow(before))), truth, c("Treated / Untreated", "Treated / Untreated", rep(ud, 4)))
})
