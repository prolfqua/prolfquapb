valid_name <- function(x) {
  is.character(x) && length(x) == 1L && grepl("^[A-Za-z0-9_][A-Za-z0-9_.-]{0,79}$", x)
}

validate_samples <- function(rows, root) {
  runs <- vapply(jsonlite::read_json(file.path(root, "original.json")), function(row) row$file, "")
  ids <- vapply(rows, function(row) row$file, "")
  if (!length(ids) || anyDuplicated(ids) || !all(ids %in% runs)) {
    stop("Each included file must match one APB run exactly.")
  }
  for (row in rows) {
    if (
      !all(nzchar(names(row))) ||
        !all(vapply(row, is.character, logical(1))) ||
        any(lengths(row) != 1L) ||
        any(grepl("[\r\n\t]", c(names(row), unlist(row))))
    ) {
      stop("Invalid annotation cell.")
    }
  }
}

validate_contrasts <- function(contrasts) {
  ids <- vapply(contrasts, function(item) item$name, "")
  if (!length(ids) || anyDuplicated(ids) || !all(vapply(ids, valid_name, logical(1)))) {
    stop("Add contrasts with unique names.")
  }
  # A submitted expression can refer to groups or earlier contrasts. Never execute R calls.
  arithmetic <- function(node) {
    if (is.name(node) || is.numeric(node)) {
      return(TRUE)
    }
    is.call(node) &&
      is.name(node[[1L]]) &&
      as.character(node[[1L]]) %in% c("(", "+", "-", "*", "/") &&
      all(vapply(as.list(node)[-1L], arithmetic, logical(1)))
  }
  for (item in contrasts) {
    expr <- item$expression
    if (
      !is.character(expr) ||
        length(expr) != 1L ||
        !grepl("^[A-Za-z0-9_ .()+*/-]+$", expr) ||
        !arithmetic(str2lang(expr))
    ) {
      stop("Use group names and arithmetic in a contrast.")
    }
  }
}

normalization_labels <- c(
  list(vsn = "VSN", robscale = "Robust scaling", robscale_lowcv = "Robust scaling · low CV", log2 = "Log₂ only"),
  lapply(prolfquanormalization::normalization_methods(), `[[`, "label")
)
# On raw APB input "none" duplicates log2. Reference and offset corrections need extra inputs.
normalizations <- setdiff(prolfqua::list_normalization_methods(), c("none", "center_to_reference", "subtract_offsets"))
normalizations <- normalizations[order(normalizations != "vsn")]

validate_preview <- function(input, root) {
  validate_samples(input$samples, root)
  groups <- vapply(input$samples, function(row) row$group, "")
  if (any(!nzchar(trimws(groups))) || length(unique(groups)) < 2L) {
    stop("Assign at least two groups in Overview.")
  }
  if (
    anyDuplicated(names(input)) ||
      !setequal(names(input), c("samples", "values", "normalization", "calibration")) ||
      !is.character(input$values) ||
      length(input$values) != 1L ||
      !input$values %in% c("protein", "peptide") ||
      !is.character(input$normalization) ||
      length(input$normalization) != 1L ||
      !input$normalization %in% normalizations ||
      !(isTRUE(input$calibration) || isFALSE(input$calibration))
  ) {
    stop("Unknown normalization setting.")
  }
  if (input$calibration && any(table(groups) < 2L)) {
    stop("Null splits require two runs in each group.")
  }
  input
}

validate_fit <- function(input, root, methods) {
  validate_samples(input$samples, root)
  groups <- trimws(vapply(input$samples, function(row) row$group, ""))
  if (any(!nzchar(groups)) || length(unique(groups)) < 2L) {
    stop("Assign every included run to a group.")
  }
  validate_contrasts(input$contrasts)
  settings <- input$settings
  if (
    !setequal(names(settings), c("level", "values", "normalization", "method")) ||
      anyDuplicated(names(settings)) ||
      !is.character(settings$normalization) ||
      length(settings$normalization) != 1L ||
      !settings$normalization %in% normalizations
  ) {
    stop("Unknown analysis setting.")
  }
  method <- settings$method
  if (!is.list(method) || anyDuplicated(names(method)) || !is.character(method$name) || length(method$name) != 1L) {
    stop("Invalid method settings.")
  }
  entry <- methods[[method$name]]
  if (is.null(entry)) {
    stop("Unknown method.")
  }
  modes <- input_modes(jsonlite::read_json(file.path(root, "info.json")), methods)
  compatible <- function(mode) {
    identical(mode$level, settings$level) && identical(mode$values, settings$values) && method$name %in% mode$methods
  }
  if (!any(vapply(modes, compatible, logical(1)))) {
    stop("Method unavailable for this report and input.")
  }
  schema <- jsonlite::toJSON(entry$schema, auto_unbox = TRUE, null = "null")
  options <- jsonlite::toJSON(method, auto_unbox = TRUE, null = "null")
  if (!jsonvalidate::json_validate(options, schema, engine = "ajv")) {
    stop("Invalid method settings.")
  }
  input[c("samples", "contrasts", "settings")]
}
