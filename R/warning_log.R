# Warnings for the Warnings section at the end of the reports. A report does not show the warnings of its
# code, because most of them are notes of other packages that nobody can act on.

.warning_log <- new.env(parent = emptyenv())

.start_warning_log <- function() {
  .warning_log$entries <- character()
  invisible(NULL)
}

# As warning(..., call. = FALSE), and the text is kept for the report.
.warn <- function(..., call. = FALSE) {
  text <- paste0(...)
  .warning_log$entries <- unique(c(.warning_log$entries, text))
  warning(text, call. = FALSE)
}

.recorded_warnings <- function() .warning_log$entries

# Warnings as a markdown list. Signs that markdown reads as formatting, such as the ~ in a path, are escaped.
.warnings_as_list <- function(x) {
  x <- gsub("\\s*\n\\s*", " ", x)
  paste0("* ", gsub("([~*<>$`\\\\])", "\\\\\\1", x), "\n")
}
