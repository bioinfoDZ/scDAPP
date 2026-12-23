# What a comparison is made of: which samples to show, how to group them, and what to call each
# direction. Every plot, filter and table uses this instead of looking up c0 and c1.
#
# One rule for every formula and contrast: show the groups that the contrast is made of.
#   1. The columns that matter are those named in the contrast, and those that interact with them in
#      the formula. Columns that are only added, such as Batch, are ignored.
#   2. Every combination of groups in those columns is a group. It is shown if the contrast gives it
#      weight.
#   3. If the contrast is exactly one group minus another, the comparison has two sides, named after
#      them, however it is written. Otherwise the directions are Up and Down.
#   4. Numbers such as Age have no groups, so every sample the trend is estimated from is shown.
#
# weights: from .contrast_weights(). frame: model frame of the fixed effects, one row per sample, in
# the order of sample_metadata.
# Returns two_sided, up, down (names of the directions), differs (the columns the two sides differ
# in), within (what the shown samples share, such as Genotype = WT), and samples (Code and group of
# the shown samples, in plotting order).
.comparison_view <- function(weights, frame, sample_metadata) {
  model <- attr(frame, "terms")
  design <- stats::model.matrix(model, frame)
  weights <- weights[colnames(design)]
  is_group <- vapply(frame, is.factor, NA)
  numbers_in <- function(v) v[!is_group[v]]

  in_term <- attr(model, "factors") > 0
  term_columns <- lapply(seq_len(ncol(in_term)), function(j) rownames(in_term)[in_term[, j]])
  coef_columns <- c(list(character()), term_columns)[attr(design, "assign") + 1L]
  # Coefficients of Age, and of Treatment:Age, are per unit of Age. They are handled apart from the rest.
  number_part <- vapply(coef_columns, function(v) paste(sort(numbers_in(v)), collapse = ":"), "")
  used <- which(abs(weights) > 1e-10)

  shown <- rep(FALSE, nrow(frame))
  columns_used <- at_zero <- numbers_used <- character()
  sides <- NULL
  for (part in unique(number_part[used])) {
    w <- replace(weights, number_part != part, 0)
    named <- unique(coef_columns[used[number_part[used] == part]])
    numbers <- numbers_in(named[[1]])
    larger <- Filter(function(term) any(vapply(named, function(v) all(v %in% term) && length(term) > length(v), NA)), term_columns)
    interacting <- Filter(function(term) setequal(numbers_in(term), numbers), larger)
    columns <- intersect(names(frame)[is_group], unlist(c(named, interacting)))
    at_zero <- union(at_zero, setdiff(numbers_in(unique(unlist(larger))), numbers))

    groups <- if (length(columns)) unique(frame[columns]) else frame[1L, 0L, drop = FALSE]
    rows <- .design_at_groups(frame, groups, numbers)
    rows[, number_part != part] <- 0
    in_groups <- function(i) .group_key(frame[columns]) %in% .group_key(groups[i, , drop = FALSE])

    if (!length(numbers) && length(unique(number_part[used])) == 1L) {
      pairs <- .rows_that_differ_by(rows, w)
      if (nrow(pairs)) {
        name <- function(i) vapply(groups[i, , drop = FALSE], as.character, "")
        up <- name(pairs[1, 1]); down <- name(pairs[1, 2])
        sides <- list(columns = columns[up != down], up = up[up != down], down = down[up != down])
        shown <- in_groups(unique(c(pairs)))
        columns_used <- columns
        break
      }
    }
    # Prefer the baseline of the columns that only interact, because that is what the contrast means
    baseline <- rep(TRUE, nrow(groups))
    for (v in setdiff(columns, unlist(named))) baseline <- baseline & groups[[v]] == levels(frame[[v]])[1]
    share <- if (any(baseline)) .rows_adding_to(rows[baseline, , drop = FALSE], w)
    if (is.null(share)) {
      baseline[] <- TRUE
      share <- .rows_adding_to(rows, w)
    }
    if (is.null(share)) stop("This contrast needs a combination of groups that has no samples.", call. = FALSE)
    shown <- shown | in_groups(which(baseline)[abs(share) > 1e-8])
    columns_used <- union(columns_used, columns)
    numbers_used <- union(numbers_used, numbers)
  }

  cells <- frame[shown, , drop = FALSE]
  varying <- Filter(function(v) length(unique(cells[[v]])) > 1L, columns_used)
  shared <- setdiff(columns_used, varying)
  within <- c(
    vapply(shared, function(v) as.character(cells[[v]][1]), ""),
    stats::setNames(rep("0", length(at_zero)), at_zero)
  )

  if (length(varying)) {
    group <- do.call(paste, c(lapply(cells[varying], as.character), sep = " / "))
    order <- do.call(base::order, unname(as.list(cells[varying])))
    # If Condition already holds these combinations, its names are the ones people know
    condition <- droplevels(sample_metadata$Condition[shown])
    if (length(varying) > 1L && .same_groups(factor(group), condition)) {
      group <- as.character(condition)
      order <- base::order(condition)
    }
  } else {
    group <- rep("All samples", nrow(cells))
    by_number <- length(numbers_used) == 1L && is.null(dim(cells[[numbers_used]]))
    order <- if (by_number) base::order(cells[[numbers_used]]) else seq_len(nrow(cells))
  }
  up <- "Up"; down <- "Down"
  if (!is.null(sides)) {
    if (length(sides$columns) == 1L) group <- as.character(cells[[sides$columns]])
    of_side <- function(side) unique(group[Reduce(`&`, Map(function(v, g) cells[[v]] == g, sides$columns, side))])
    up <- of_side(sides$up)
    down <- of_side(sides$down)
  }
  levels <- if (is.null(sides)) unique(group[order]) else c(up, down)
  samples <- data.frame(Code = as.character(sample_metadata$Code[shown]), group = factor(group, levels = levels))[order, ]
  samples <- samples[base::order(samples$group), ]
  rownames(samples) <- NULL
  list(two_sided = !is.null(sides), up = up, down = down, differs = sides$columns, within = within, samples = samples)
}

.group_key <- function(x) {
  if (!ncol(x)) return(rep("", nrow(x)))
  do.call(paste, c(lapply(x, as.character), sep = "\r"))
}

# The row of the design for each combination of groups. Other columns are at their baseline. A number
# is 1 if the contrast is about it, and 0 if not.
.design_at_groups <- function(frame, groups, numbers) {
  at <- frame[rep(1L, nrow(groups)), , drop = FALSE]
  for (v in names(frame)) {
    if (v %in% names(groups)) {
      at[[v]] <- groups[[v]]
    } else if (is.factor(frame[[v]])) {
      at[[v]] <- factor(rep(levels(frame[[v]])[1], nrow(groups)), levels = levels(frame[[v]]))
    } else {
      at[[v]][] <- as.numeric(v %in% numbers)
    }
  }
  attr(at, "terms") <- attr(frame, "terms")
  stats::model.matrix(attr(frame, "terms"), at)
}

# Pairs of rows (a, b) of x with a - b = w.
.rows_that_differ_by <- function(x, w) {
  hits <- lapply(seq_len(nrow(x)), function(a) {
    b <- which(apply(abs(sweep(-x, 2, x[a, ] - w, `+`)), 1, max) < 1e-8)
    cbind(rep(a, length(b)), b)
  })
  do.call(rbind, hits)
}

# Columns to draw above a heatmap: the pairing column first, then the formula, then Condition, which
# links the heatmap to the UMAPs. No second bar if another column is a copy of Condition.
.annotation_columns <- function(formula, sample_metadata) {
  f <- .parse_comp_formula(formula)
  used <- unique(c(.formula_random_effect_vars(f), all.vars(.fixed_effects_formula(f))))
  used <- used[used %in% names(sample_metadata)]
  copy <- vapply(used, function(v) .same_groups(sample_metadata[[v]], sample_metadata$Condition), NA)
  if (any(copy)) used else union(used, "Condition")
}

# Cells to draw in a heatmap of a comparison without two sides. It can show many groups, and a page
# cannot show tens of thousands of columns. Evenly spaced within each group, so every sample is
# included and the result does not depend on a random seed. Returns positions in `group`.
.cells_to_draw <- function(group, per_group = max(500, 2000 / nlevels(droplevels(group)))) {
  pick <- lapply(split(seq_along(group), group, drop = TRUE), function(i) {
    i[unique(round(seq(1, length(i), length.out = min(per_group, length(i)))))]
  })
  sort(unlist(pick, use.names = FALSE))
}

# Break long text into more lines so that a plot does not cut it off. Lines break at spaces, or after
# "_" when one name is longer than a line. Returns the lines of all of x.
.wrap_text <- function(x, width) {
  break_after <- function(text, end) {
    lines <- character()
    for (piece in regmatches(text, gregexpr(paste0("[^", end, "]*", end, "+|[^", end, "]+$"), text))[[1]]) {
      last <- length(lines)
      if (last && nchar(trimws(paste0(lines[last], piece))) <= width) lines[last] <- paste0(lines[last], piece) else lines <- c(lines, piece)
    }
    trimws(lines)
  }
  for (end in c(" ", "_")) x <- unlist(lapply(as.character(x), function(line) if (nchar(line) > width) break_after(line, end) else line))
  x
}

# The same as one string, for a title. NULL stays NULL: no title.
.wrap_title <- function(x, width) if (length(x)) paste(.wrap_text(x, width), collapse = "\n")

# The angle for group names above the columns of a heatmap: 0 if they fit side by side, otherwise 45,
# as in the other heatmaps. inches is the width of the heatmap, about 4 on a page of 7 with gene names and a legend.
# A letter is about a tenth of an inch wide.
.group_name_rot <- function(group, inches = 4) {
  n <- table(factor(group))
  middle <- (cumsum(n) - n / 2) / sum(n) * inches
  half <- (nchar(names(n)) + 1) / 20
  if (any(diff(middle) < half[-1] + half[-length(half)])) 45 else 0
}

# Colors for a heatmap of scaled values, with white at zero. By default the white point moves when most
# values have the same sign. If nearly all values are close to zero, colors still reach at least 2.
.colors_around_zero <- function(mat) {
  size <- abs(mat)
  limit <- if (length(unique(c(mat))) < 100) max(size) else max(stats::quantile(size, 0.99), min(2, max(size)))
  if (limit > 0) circlize::colorRamp2(c(-limit, 0, limit), c("blue", "#EEEEEE", "red"))
}

# Height in inches of a composition heatmap: a line for each cluster, and the sample names below, at
# about 11 letters to an inch. At least 7.
.composition_fig_height <- function(proportions) {
  min(20, max(7, 2.2 + 0.2 * nrow(proportions) + max(0, nchar(colnames(proportions))) / 11))
}

# Writes the value in each cell of a heatmap, small enough to fit the cell. For cell_fun.
.write_in_cells <- function(values) {
  function(j, i, x, y, width, height, fill) {
    size <- min(10, grid::convertWidth(width, "points", TRUE) / 2.1, grid::convertHeight(height, "points", TRUE) / 1.1)
    grid::grid.text(sprintf("%.2f", values[i, j]), x, y, gp = grid::gpar(fontsize = size))
  }
}

# What positive and negative mean in this comparison, as a sentence for the report.
.direction_text <- function(row, what = "expression") {
  view <- row$view
  if (view$two_sided) {
    held <- sub("^, ", "", .within_text(view$within, row$frame))
    return(paste0(
      "Positive means higher ", what, " in **", view$up, "**, and negative means higher ", what, " in **", view$down, "**",
      if (nzchar(held)) paste0(" (", held, ")"), "."
    ))
  }
  if (nlevels(view$samples$group) == 1L) {
    return(paste0("This comparison is a trend. Positive (Up) means that ", what, " goes up with ", row$contrast, ", and negative (Down) that it goes down."))
  }
  paste0(
    "This comparison is not one group against another, so its directions are called Up and Down. Positive (Up) means that `` ",
    row$contrast, " `` is above zero. It does not mean that ", what, " is higher in any one group."
  )
}
