# One contrast language for every test.
#
# A contrast is arithmetic on group names, such as
#   (Drug_KO - Vehicle_KO) - (Drug_WT - Vehicle_WT)
# .contrast_weights() turns it into one number per column of the design matrix. Every test uses
# those numbers, and .comparison_view() reads the same numbers to choose what plots show, so a plot
# cannot show something other than what was tested. The text is never run as R code.
#
# `frame` is the model frame of the fixed effects: one row per sample, one column per variable in
# the formula, with every group present as a factor level.

# Split a contrast into operators, numbers and names. Backticks allow any character in a name, and
# part of a name can be quoted: `ConditionSARS-CoV-2`:BatchB.
.contrast_tokens <- function(contrast) {
  rest <- trimws(contrast)
  out <- list()
  while (nzchar(rest)) {
    # Spreadsheets and documents can turn a minus into a dash (\u2212, \u2013, \u2014)
    op <- regmatches(rest, regexpr("^[-+*/()\u2212\u2013\u2014]", rest))
    word <- regmatches(rest, regexpr("^(`[^`]+`|[[:alnum:]_.:]+)+", rest))
    if (length(op)) {
      token <- list(type = "op", value = if (op %in% c("+", "*", "/", "(", ")")) op else "-")
    } else if (length(word) && grepl("^([0-9]+[.]?[0-9]*|[.][0-9]+)$", word)) {
      token <- list(type = "number", value = as.numeric(word))
    } else if (length(word)) {
      token <- list(type = "name", value = gsub("`", "", word, fixed = TRUE))
    } else {
      stop(
        "'", substr(rest, 1L, 1L), "' cannot be used in a contrast. If it is part of a group name, ",
        "put the whole name in backticks.",
        call. = FALSE
      )
    }
    out[[length(out) + 1L]] <- token
    rest <- trimws(substring(rest, nchar(c(op, word)[1]) + 1L), "left")
  }
  out
}

# Every group in the model: its column, its name, and the two together (Treatment, Drug, TreatmentDrug).
.contrast_groups <- function(frame) {
  columns <- names(frame)[vapply(frame, is.factor, NA)]
  groups <- lapply(columns, function(v) {
    data.frame(column = v, group = levels(frame[[v]]), full = paste0(v, levels(frame[[v]])))
  })
  do.call(rbind, c(list(data.frame(column = character(), group = character(), full = character())), groups))
}

# Backticks for names that would not be read as one name.
.quote_group <- function(x) {
  plain <- grepl("^[[:alnum:]_.:]+$", x) & !grepl("^[0-9.]+$", x)
  ifelse(plain, x, paste0("`", x, "`"))
}

# The contrast "a - b" for two groups of one column. The names alone are enough unless another
# column has the same name, or the name is a number.
.difference_text <- function(a, b, column, frame) {
  known <- .contrast_groups(frame)
  alone <- vapply(c(a, b), function(x) sum(known$group == x) == 1L && !x %in% names(frame) && !grepl("^[0-9.]+$", x), NA)
  names <- if (all(alone)) c(a, b) else paste0(column, c(a, b))
  paste(.quote_group(names), collapse = " - ")
}

# DESeq2 had its own style. Show the same comparison in the style that every test uses.
.stop_if_deseq2_contrast <- function(contrast) {
  parts <- trimws(strsplit(contrast, ";", fixed = TRUE)[[1]])
  new <- if (length(parts) == 3L) {
    paste(.quote_group(parts[2:3]), collapse = " - ")
  } else if (grepl("^name\\s*=.*[.]", contrast)) {
    gsub(".", ":", trimws(sub("^name\\s*=", "", contrast)), fixed = TRUE)
  } else if (grepl("^name\\s*=", contrast)) {
    "Treatment - Control"
  }
  if (is.null(new)) return(invisible())
  stop(
    "'", contrast, "' is a DESeq2-style contrast. Every test now reads contrasts the same way, ",
    "as a difference of groups: '", new, "'.",
    call. = FALSE
  )
}

# Find what a name in a contrast refers to. Returns the name of a design column, or of a baseline
# group, which has no column of its own.
.find_contrast_name <- function(name, design_columns, groups) {
  if (name %in% c(design_columns, groups$full)) return(name)
  full <- groups$full[groups$group == name]
  if (length(full) == 1L) return(full)
  if (length(full) > 1L) {
    stop("'", name, "' is a group in more than one column. Use one of: ", paste(full, collapse = ", "), ".", call. = FALSE)
  }
  # An interaction, in any order, with or without the column names: KO:Drug is TreatmentDrug:GenotypeKO
  parts <- strsplit(name, ":", fixed = TRUE)[[1]]
  if (length(parts) > 1L && all(parts %in% c(groups$group, groups$full, design_columns))) {
    parts <- vapply(parts, .find_contrast_name, "", design_columns, groups)
    same <- vapply(strsplit(design_columns, ":", fixed = TRUE), setequal, NA, parts)
    if (sum(same) == 1L) return(design_columns[same])
    stop(
      "'", name, "' is not a term of this formula. An interaction needs `*` or `:` between the columns, ",
      "and its groups cannot be baselines.",
      call. = FALSE
    )
  }
  needs_quotes <- groups$group[.quote_group(groups$group) != groups$group]
  stop(
    "'", name, "' was not found. Names that can be used: ",
    paste(.quote_group(unique(c(groups$group, setdiff(design_columns, c(groups$full, "(Intercept)"))))), collapse = ", "), ".",
    if (length(needs_quotes)) " A name with a hyphen, a space or only digits needs backticks, or its column name in front.",
    call. = FALSE
  )
}

# One weight per design column. A baseline group has no column, so its weight is only checked.
.contrast_weights <- function(contrast, design, frame) {
  contrast <- trimws(as.character(contrast)[1])
  .stop_if_deseq2_contrast(contrast)
  tokens <- .contrast_tokens(contrast)
  groups <- .contrast_groups(frame)
  all_names <- unique(c(colnames(design), groups$full))

  # Each name becomes a placeholder (n1, n2, ...), so that only checked pieces are parsed
  text <- vapply(seq_along(tokens), function(i) {
    if (tokens[[i]]$type == "name") paste0("n", i) else format(tokens[[i]]$value, digits = 15)
  }, "")
  found <- lapply(tokens, function(t) if (t$type == "name") .find_contrast_name(t$value, colnames(design), groups))
  expr <- tryCatch(str2lang(paste(text, collapse = " ")), error = function(e) {
    stop("Could not read the contrast '", contrast, "'. Check the signs and parentheses.", call. = FALSE)
  })
  value <- function(x) {
    if (is.numeric(x)) return(x)
    if (is.symbol(x)) return(as.numeric(all_names == found[[as.integer(substring(as.character(x), 2L))]]))
    op <- as.character(x[[1]])
    args <- lapply(as.list(x)[-1], value)
    number <- lengths(args) == 1L
    if (op == "(") return(args[[1]])
    if (op == "+" && length(args) == 1L) return(args[[1]])
    if (op == "-" && length(args) == 1L) return(-args[[1]])
    if (op == "+" && number[1] == number[2]) return(args[[1]] + args[[2]])
    if (op == "-" && number[1] == number[2]) return(args[[1]] - args[[2]])
    if (op == "*" && any(number)) return(args[[1]] * args[[2]])
    if (op == "/" && number[2]) return(args[[1]] / args[[2]])
    stop("The contrast '", contrast, "' can only add, subtract, and multiply or divide by a number.", call. = FALSE)
  }
  weights <- value(expr)
  if (length(weights) == 1L) stop("The contrast '", contrast, "' names no groups.", call. = FALSE)
  names(weights) <- all_names

  for (column in unique(groups$column)) {
    total <- sum(weights[groups$full[groups$column == column]])
    if (abs(total) > 1e-8) {
      example <- .difference_text(groups$group[groups$column == column][2], groups$group[groups$column == column][1], column, frame)
      stop(
        "The weights of the ", column, " groups in '", contrast, "' add up to ", signif(total, 4), ", not 0. ",
        "Write a difference, such as '", example, "'.",
        call. = FALSE
      )
    }
  }
  weights <- weights[colnames(design)]
  if (all(abs(weights) < 1e-12)) stop("The contrast '", contrast, "' cancels out to nothing.", call. = FALSE)
  weights
}

# The smallest combination of the rows of x that adds up to w, or NULL if there is none.
.rows_adding_to <- function(x, w) {
  s <- svd(x)
  used <- s$d > max(s$d) * 1e-9
  a <- s$u[, used, drop = FALSE] %*% (crossprod(s$v[, used, drop = FALSE], w) / s$d[used])
  if (max(abs(crossprod(x, a) - w)) > 1e-7 * max(1, abs(w))) return(NULL)
  drop(a)
}

# Can the comparison be made from the samples in `design`? A cluster may have no samples from some
# groups. If the comparison does not need them, this gives the columns to fit and their weights;
# otherwise NULL. Refitting with droplevels() is not an alternative: without the baseline group, R
# picks another one, and the same name then means something else.
.estimable_contrast <- function(design, weights) {
  weights <- weights[colnames(design)]
  if (is.null(.rows_adding_to(design, weights))) return(NULL)
  weights[.independent_columns(design)]
}

.independent_columns <- function(design) {
  q <- qr(design)
  sort(q$pivot[seq_len(q$rank)])
}

# The same comparison for another design matrix of the same model, such as one without an intercept.
.translate_contrast <- function(weights, from, to) {
  a <- .rows_adding_to(from, weights[colnames(from)])
  if (is.null(a)) return(NULL)
  out <- drop(crossprod(to, a))
  out[abs(out) < 1e-10] <- 0
  stats::setNames(out, colnames(to))
}

# The same model, written so that its last coefficient is the comparison. The intercept, which has no
# weight in any comparison, stays first.
.design_with_contrast_last <- function(design, weights) {
  if (!identical(colnames(design)[1], "(Intercept)")) stop("The formula needs an intercept: leave out `0 +`.", call. = FALSE)
  k <- max(which(abs(weights) > 1e-10))
  change <- diag(length(weights))[c(setdiff(seq_along(weights), k), k), , drop = FALSE]
  change[nrow(change), ] <- weights
  design %*% solve(change)
}
