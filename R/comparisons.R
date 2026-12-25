# The comps table: what each row compares.

# Standard columns, as text, with blanks as NA. c2 is the old name of c0.
.normalize_comps <- function(comps) {
  comps <- as.data.frame(comps, stringsAsFactors = FALSE)
  if (!nrow(comps)) stop("comps has no rows.", call. = FALSE)
  # Factor columns would pick the wrong columns downstream
  comps[] <- lapply(comps, function(x) {
    x <- trimws(as.character(x))
    replace(x, !nzchar(x), NA)
  })
  if ("c2" %in% names(comps) && !"c0" %in% names(comps)) {
    .warn("comps column 'c2' is deprecated; renamed to 'c0' (reference level).", call. = FALSE)
    names(comps)[names(comps) == "c2"] <- "c0"
  }
  columns <- c("c0", "c1", "formula", "contrast", "label")
  for (v in setdiff(columns, names(comps))) comps[[v]] <- NA_character_
  comps <- comps[union(columns, names(comps))]
  comps$formula[is.na(comps$formula)] <- "~ Condition"
  tilde <- startsWith(comps$formula, "~")
  comps$formula[!tilde] <- paste("~", comps$formula[!tilde])
  comps
}

# Read comps next to the sample table. Every module starts here, so they all test and show the same
# thing. Running it on its own output changes nothing.
# Returns comps, with c0/c1, contrast and label filled in where they follow from the rest;
# sample_metadata, with its group order; and rows, one list per comparison (see .resolve_comparison()).
.resolve_comparisons <- function(comps, sample_metadata, Pseudobulk_mode = TRUE) {
  comps <- .normalize_comps(comps)
  md <- .read_sample_metadata(sample_metadata, .comps_random_effects(comps))
  rows <- lapply(seq_len(nrow(comps)), function(i) {
    where <- paste0("comps row ", i, if (!is.na(comps$label[i])) paste0(" (", comps$label[i], ")"), ": ")
    tryCatch(
      .resolve_comparison(as.list(comps[i, , drop = FALSE]), md, Pseudobulk_mode),
      error = function(e) stop(where, conditionMessage(e), call. = FALSE)
    )
  })
  for (v in c("c0", "c1", "contrast", "label")) comps[[v]] <- vapply(rows, `[[`, "", v)
  comps$labels <- comps$label
  .assert_unique_comp_labels(comps)
  names(rows) <- comps$label
  list(comps = comps, sample_metadata = md, rows = rows)
}

# One row: its model, its contrast as weights on the design (which has an intercept), and its view.
.resolve_comparison <- function(row, md, Pseudobulk_mode) {
  has_pair <- !is.na(row$c0) && !is.na(row$c1)
  if (is.na(row$c0) != is.na(row$c1)) stop("Fill in both c0 and c1, or leave both blank.", call. = FALSE)
  if (!has_pair && is.na(row$contrast)) stop("Fill in c0 and c1, or write a contrast.", call. = FALSE)
  if (has_pair) {
    unknown <- setdiff(c(row$c0, row$c1), levels(md$Condition))
    if (length(unknown)) {
      stop(
        "'", paste(unknown, collapse = "', '"), "' is not in the Condition column of sample_metadata. ",
        "Its groups are: ", paste(levels(md$Condition), collapse = ", "), ".",
        call. = FALSE
      )
    }
    if (row$c0 == row$c1) stop("c0 and c1 are the same group.", call. = FALSE)
  }

  # Single-cell tests compare the cells of two groups, without a model
  formula <- if (Pseudobulk_mode) .parse_comp_formula(row$formula) else stats::as.formula("~ Condition")
  contrast <- if (!Pseudobulk_mode && has_pair) NA else row$contrast
  fixed <- .fixed_effects_formula(formula)
  .check_formula_columns(formula, md)
  frame <- stats::model.frame(fixed, md)
  design <- stats::model.matrix(fixed, frame)
  random <- .formula_random_effect_vars(formula)

  if (is.na(contrast)) {
    if (!"Condition" %in% names(frame)) {
      stop(
        "c0 and c1 are groups of Condition, but the formula does not use Condition. ",
        "Write the comparison as a contrast instead, such as '", .example_contrast(frame), "'.",
        call. = FALSE
      )
    }
    contrast <- .difference_text(row$c1, row$c0, "Condition", frame)
  }
  weights <- .contrast_weights(contrast, design, frame)
  if (Pseudobulk_mode) .check_design(design, frame, weights, paired = length(random) > 0L)
  view <- .comparison_view(weights, frame, md)

  of_condition <- view$two_sided && identical(view$differs, "Condition")
  if (has_pair && of_condition && !identical(c(view$up, view$down), c(row$c1, row$c0))) {
    stop(
      "c1 is '", row$c1, "' and c0 is '", row$c0, "', but the contrast '", contrast, "' compares '",
      view$up, "' with '", view$down, "'. Clear c0 and c1, or change them to match.",
      call. = FALSE
    )
  }
  if (!Pseudobulk_mode && !of_condition) {
    stop("Single-cell tests compare two Condition groups. Fill in c0 and c1.", call. = FALSE)
  }
  label <- if (is.na(row$label)) .comparison_label(view, row, frame) else row$label
  if (has_pair && !of_condition) {
    message("c0 and c1 are not used for '", label, "', because its contrast does not compare those two groups.")
  }
  list(
    label = label,
    c0 = if (of_condition) view$down else NA_character_,
    c1 = if (of_condition) view$up else NA_character_,
    contrast = contrast,
    formula = formula, fixed = fixed, random = random,
    frame = frame, design = design, weights = weights, view = view
  )
}

.check_formula_columns <- function(formula, md) {
  columns <- all.vars(formula)
  missing <- setdiff(columns, names(md))
  if (length(missing)) {
    stop("The formula uses columns that are not in sample_metadata: ", paste(missing, collapse = ", "), ".", call. = FALSE)
  }
  if (!length(columns)) stop("The formula has no columns to compare.", call. = FALSE)
  for (v in columns) {
    blank <- md$Code[is.na(md[[v]])]
    if (length(blank)) {
      stop(
        "The formula uses ", v, ", which has no value for: ", paste(blank, collapse = ", "),
        ". Fill it in, or take ", v, " out of the formula.",
        call. = FALSE
      )
    }
  }
}

# Can these samples answer the comparison? Other effects in the formula may be impossible to separate. For
# example, C can be measured in batch 3 only, and A can still be compared with B in ~ Condition + Batch.
# paired: the formula has (1|...). Dream then needs every effect.
.check_design <- function(design, frame, weights, paired) {
  used <- .independent_columns(design)
  if (nrow(design) <= length(used)) {
    stop(
      "The formula has ", length(used), " terms for ", nrow(design), " samples, which leaves nothing to ",
      "estimate variability from. Remove a covariate, or add samples.",
      call. = FALSE
    )
  }
  if (length(used) == ncol(design)) return(invisible())
  if (!paired && !is.null(.estimable_contrast(design, weights))) return(invisible())
  # Which combination of groups has no samples?
  in_term <- attr(attr(frame, "terms"), "factors") > 0
  for (j in seq_len(ncol(in_term))) {
    columns <- Filter(function(v) is.factor(frame[[v]]), rownames(in_term)[in_term[, j]])
    if (length(columns) < 2L) next
    counts <- as.data.frame(table(frame[columns]), stringsAsFactors = FALSE)
    empty <- counts[counts$Freq == 0, columns, drop = FALSE]
    if (nrow(empty)) {
      stop(
        "The formula needs samples in every combination of ", paste(columns, collapse = " and "),
        ". There are none for ", paste(utils::head(do.call(paste, c(empty, sep = " + ")), 3), collapse = ", "),
        ". Compare the combined groups instead: put each combination in the Condition column, and use the formula ~ Condition.",
        call. = FALSE
      )
    }
  }
  # Which column is mixed up with the comparison?
  labels <- attr(attr(frame, "terms"), "term.labels")
  mixed <- Filter(function(j) {
    rest <- design[, attr(design, "assign") != j, drop = FALSE]
    all(abs(weights[attr(design, "assign") == j]) < 1e-10) && !is.null(.estimable_contrast(rest, weights))
  }, seq_along(labels))
  if (!paired && length(mixed)) {
    v <- labels[mixed[1]]
    stop(
      "This comparison cannot be separated from the effect of ", v, ". ",
      "This happens when, for example, no ", v, " has samples on both sides of the comparison.",
      call. = FALSE
    )
  }
  stop(
    "The effect of ", paste(colnames(design)[-used], collapse = ", "), " cannot be separated from the rest of the formula. ",
    "This happens when, for example, all samples of one batch are in the same Condition.",
    call. = FALSE
  )
}

# Any two groups that the formula can compare, for error messages.
.example_contrast <- function(frame) {
  v <- Filter(function(v) nlevels(frame[[v]]) > 1L, names(frame))[1]
  if (is.na(v)) return("Treatment - Control")
  .difference_text(levels(frame[[v]])[2], levels(frame[[v]])[1], v, frame)
}

# ---- labels ----

# Filesystem-safe token for condition levels. Hyphens stay; they are legal in folder names.
.comp_level_slug <- function(x) {
  x <- trimws(as.character(x)[1])
  x <- gsub("[^A-Za-z0-9._-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  if (!nzchar(x)) "level" else x
}

# Formula or contrast text for an automatic label. Operators stay distinct.
.comp_expr_slug <- function(x) {
  x <- trimws(as.character(x)[1])
  x <- gsub(
    "\\(\\s*1\\s*\\|\\s*([A-Za-z.][A-Za-z0-9_.]*)\\s*\\)",
    " re_\\1 ",
    x,
    perl = TRUE
  )
  x <- gsub("*", " by ", x, fixed = TRUE)
  x <- gsub(":", " int ", x, fixed = TRUE)
  x <- gsub("+", " plus ", x, fixed = TRUE)
  x <- gsub("-", " minus ", x, fixed = TRUE)
  x <- gsub("=", " ", x, fixed = TRUE)
  x <- gsub(";", " ", x, fixed = TRUE)
  x <- gsub("~", " ", x, fixed = TRUE)
  x <- gsub("[^A-Za-z0-9._-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  if (!nzchar(x)) "term" else x
}

# A blank label is made from the two sides: Drug_vs_Vehicle, or Drug_vs_Vehicle_in_WT when the
# effect is for one group of another column. The formula is added unless it is ~ Condition.
.comparison_label <- function(view, row, frame) {
  extra <- if (!.is_default_comp_formula(row$formula)) paste0("__formula_", .comp_expr_slug(row$formula))
  if (view$two_sided) {
    groups <- vapply(names(view$within), function(v) is.factor(frame[[v]]), NA)
    held <- vapply(view$within[groups], .comp_level_slug, "")
    at <- vapply(names(view$within)[!groups], function(v) {
      paste0(.comp_expr_slug(v), "_", .comp_level_slug(view$within[[v]]))
    }, "")
    return(paste0(
      .comp_level_slug(view$up), "_vs_", .comp_level_slug(view$down),
      if (length(held)) paste0("_in_", paste(held, collapse = "_")),
      if (length(at)) paste0("_at_", paste(at, collapse = "_")),
      extra
    ))
  }
  # Tables from before c0 and c1 were optional: named after them, plus what is tested
  if (!is.na(row$c1)) {
    return(paste0(.comp_level_slug(row$c1), "_vs_", .comp_level_slug(row$c0), extra, "__contrast_", .comp_expr_slug(row$contrast)))
  }
  stop("Give this row a label. Only comparisons of two groups are named automatically.", call. = FALSE)
}

# TRUE for ~ Condition only. A random effect or any other term is not the default.
.is_default_comp_formula <- function(formula_entry) {
  f <- .parse_comp_formula(formula_entry)
  if (.formula_has_random_effect(f)) return(FALSE)
  .is_simple_condition_design(f)
}

# Labels name folders and result tables. They are not model inputs.
# Stop on duplicate names, path characters, or Milo directory-stub collisions.
.assert_unique_comp_labels <- function(comps) {
  labs <- comps$label
  bad_path <- grepl("[/\\\\]", labs) | labs %in% c(".", "..")
  if (any(bad_path)) {
    idx <- which(bad_path)
    stop(
      "comps$label is an output folder name, so it cannot contain '/' or '\\' ",
      "and cannot be '.' or '..'. ",
      paste0("row ", idx, ": '", labs[idx], "'", collapse = "; "),
      call. = FALSE
    )
  }
  same_as <- function(x, what) {
    for (d in unique(x[duplicated(x)])) {
      rows <- which(x == d)
      stop(
        what, ": rows ", paste(rows, collapse = " and "), " are ", paste0("'", labs[rows], "'", collapse = " and "),
        ". Give each row its own label.",
        call. = FALSE
      )
    }
  }
  too_long <- nchar(labs, type = "bytes") > 200
  if (any(too_long)) {
    stop(
      "comps$label is an output folder name, and can have at most 200 characters. Shorten the label of row ",
      paste(which(too_long), collapse = ", "), ".",
      call. = FALSE
    )
  }
  same_as(labs, "Duplicate comps labels")
  same_as(vapply(labs, .milo_file_stub, character(1)), "comps labels that become the same folder name")
  invisible(TRUE)
}

# ---- preflight ----

# What each row tests, in words. The easiest way to notice a baseline that was not intended.
.describe_comparisons <- function(resolved) {
  frames <- lapply(resolved$rows, `[[`, "frame")
  columns <- unique(c("Condition", unlist(lapply(frames, names))))
  columns <- columns[columns %in% names(resolved$sample_metadata)]
  is_group <- vapply(columns, function(v) is.factor(resolved$sample_metadata[[v]]), NA)
  first <- vapply(columns[is_group], function(v) levels(resolved$sample_metadata[[v]])[1], "")
  text <- vapply(resolved$rows, .describe_comparison, "")
  c(
    paste0("Baselines: ", paste(names(first), "=", first, collapse = ", ")),
    if (any(!is_group)) paste0("Numbers, fitted as a straight-line trend: ", paste(columns[!is_group], collapse = ", ")),
    "",
    paste0(formatC(names(text), width = -max(nchar(names(text)))), "  ", text)
  )
}

.describe_comparison <- function(row) {
  what <- if (row$view$two_sided) paste(row$view$up, "vs", row$view$down) else paste(row$contrast, "(Up / Down)")
  paste0(what, .within_text(row$view$within, row$frame))
}

# One row per comparison, for the reports.
.comparison_table <- function(resolved) {
  data.frame(
    Label = names(resolved$rows),
    Compares = vapply(resolved$rows, .describe_comparison, ""),
    Formula = resolved$comps$formula,
    Contrast = paste0("`` ", resolved$comps$contrast, " ``"),
    Positive = vapply(resolved$rows, function(row) row$view$up, ""),
    Negative = vapply(resolved$rows, function(row) row$view$down, ""),
    row.names = NULL
  )
}

.within_text <- function(within, frame) {
  if (!length(within)) return("")
  parts <- vapply(names(within), function(v) {
    if (!is.factor(frame[[v]])) return(paste0("at ", v, " = ", within[[v]]))
    paste0("in ", v, " = ", within[[v]], if (within[[v]] == levels(frame[[v]])[1]) " (baseline)")
  }, "")
  paste0(", ", paste(parts, collapse = ", "))
}

# A group with one sample gives no DE for that row. Other rows are not affected, so this only warns.
.warn_few_replicates <- function(resolved) {
  for (row in resolved$rows) {
    n <- table(row$view$samples$group)
    if (any(n < 2L)) {
      .warn(
        "'", row$label, "' has fewer than two samples in ", paste(names(n)[n < 2L], collapse = ", "),
        ". It will have no differential expression results.",
        call. = FALSE
      )
    }
  }
}

# Propeller and Milo take one pairing column.
.check_pairing <- function(resolved) {
  for (row in resolved$rows) {
    if (length(row$random) > 1L) {
      stop(
        "'", row$label, "' has more than one (1|...) term: ", paste(row$random, collapse = ", "),
        ". Use one column for pairing.",
        call. = FALSE
      )
    }
  }
}

#' Check comparison setup before running the pipeline
#'
#' Runs the same checks [scRNAseq_pipeline_runner()] runs before integration, and
#' prints what each row of `comps` tests. It takes seconds, and stops at the
#' first problem.
#'
#' A cluster that is too sparse for a comparison is still skipped later, during
#' differential expression. This function does not load counts. Integration
#' packages are checked separately by [check_integration_dependencies()].
#'
#' @param sample_metadata data.frame, or a path to `sample_metadata.csv`, with
#'   `Sample` and `Condition`. `Code` is filled as `Condition_Sample` when omitted.
#'   Text columns are ordered by first appearance, and factors keep their levels.
#' @param comps data.frame, or a path to `comps.csv`. Each row has `c0` and `c1`
#'   (reference and test group of Condition), or a `contrast`. `formula` and
#'   `label` are optional.
#' @param Pseudobulk_mode logical. `TRUE` checks formulas and contrasts for the
#'   pseudobulk tests, propeller and Milo. `FALSE` compares two Condition groups.
#' @param DE_test DE method. `NULL` uses `EdgeR-LRT` when `Pseudobulk_mode` is
#'   `TRUE` and `wilcox` when it is `FALSE`.
#' @param run_MILO logical. `TRUE` also checks that the installed miloR can test
#'   paired comparisons, if there are any.
#' @return The comps data.frame with labels and contrasts filled in, invisibly.
#' @export
#' @examples
#' \dontrun{
#' comps <- preflight_comparisons(
#'   sample_metadata = "path/to/sample_metadata.csv",
#'   comps = "path/to/comps.csv",
#'   Pseudobulk_mode = TRUE,
#'   DE_test = "EdgeR-LRT"
#' )
#' }
preflight_comparisons <- function(sample_metadata, comps,
                                   Pseudobulk_mode = TRUE, DE_test = NULL, run_MILO = FALSE) {
  if (is.null(DE_test)) {
    DE_test <- if (isTRUE(Pseudobulk_mode)) "EdgeR-LRT" else "wilcox"
  }
  .check_de_test_and_packages(DE_test, Pseudobulk_mode)
  if (is.null(comps)) {
    stop("Please set comps, a data frame or a path to a csv file that lists the comparisons to make.", call. = FALSE)
  }
  resolved <- .resolve_comparisons(.as_input_table(comps, "comps"), sample_metadata, isTRUE(Pseudobulk_mode))
  samples <- resolved$sample_metadata$Sample
  if (anyDuplicated(samples)) {
    stop(
      "Sample names the input of each row in sample_metadata, so it cannot repeat: ",
      paste(unique(samples[duplicated(samples)]), collapse = ", "),
      call. = FALSE
    )
  }
  if (isTRUE(Pseudobulk_mode)) {
    .validate_comps_de_formulas(resolved$comps, DE_test)
    .check_pairing(resolved)
    if (isTRUE(run_MILO)) {
      .milo_require()
      .check_milo_pairing(resolved)
    }
    .warn_few_replicates(resolved)
  }
  message(paste(.describe_comparisons(resolved), collapse = "\n"))
  invisible(resolved$comps)
}

#' Fill in a comps table
#'
#' Adds what follows from the rest of the row: a blank `formula` becomes
#' `~ Condition`, `c0`/`c1` and `contrast` are filled in from each other, and a
#' blank `label` is made from the two groups. The label names outputs only and is
#' not used in the model.
#'
#' @param comps,sample_metadata,Pseudobulk_mode See [preflight_comparisons()].
#' @return comps data.frame
#' @export
normalize_comps <- function(comps, sample_metadata, Pseudobulk_mode = TRUE) {
  .resolve_comparisons(.as_input_table(comps, "comps"), sample_metadata, Pseudobulk_mode)$comps
}
