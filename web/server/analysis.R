index_contrasts <- function(data, folder, result) {
  data <- prolfquapb:::.annotate_proteins(data, result)
  arrow::write_parquet(data, file.path(folder, "contrasts.parquet"))
  list(rows = nrow(data), hits = sum(data$significant))
}

restore <- function(dir, result, root) {
  name <- basename(dir)
  if (!valid_name(name)) {
    stop("Invalid analysis name")
  }
  folder <- file.path(root, "jobs", name)
  dir.create(folder)
  settings <- yaml::read_yaml(file.path(dir, "settings.yaml"), eval.expr = FALSE)
  if (is.character(settings$method)) {
    settings$method <- list(name = settings$method)
  }
  if (!settings$level %in% c("peptide", "protein")) {
    stop("Invalid saved level")
  }
  runs <- rownames(result$levels[[1]]$obs)
  design <- read_apb_annotation(file.path(dir, "annotation.tsv"), runs)
  samples <- design$samples
  if (is.null(samples$subject)) {
    samples$subject <- ""
  }
  samples$CONTROL <- ""
  samples[is.na(samples)] <- ""
  contrasts <- unname(Map(
    function(id, expr) list(name = id, expression = expr),
    names(design$contrasts),
    design$contrasts
  ))
  storage <- prolfquapb:::.storage_level(settings)
  settings$input_level <- settings$assignment <- NULL
  request <- list(settings = settings, samples = samples, contrasts = contrasts)
  save_json(request, file.path(folder, "request.json"))
  stats <- prolfquapb:::.saved_contrasts(result$levels[[storage]], name)
  summary <- index_contrasts(stats, folder, result)
  state <- c(list(name = name, state = "done", settings = settings), summary)
  save_json(state, file.path(folder, "state.json"))
}

remove_analysis <- function(root, name) {
  path <- file.path(root, "result.parquet")
  job <- file.path(root, "jobs", name)
  if (!dir.exists(job)) {
    fail(404L, "Analysis not found.")
  }

  folder <- file.path(path, "prolfquapb", name)
  if (dir.exists(folder)) {
    settings <- yaml::read_yaml(file.path(folder, "settings.yaml"), eval.expr = FALSE)
    level <- prolfquapb:::.storage_level(settings)
    values <- prolfquapb:::.storage_level(settings, settings$values)
    output <- apbCatalogR::read_parsed_levels(path)$levels[[level]]
    keys <- names(output$varm)
    prefix <- paste0(name, "_contrast_")
    contrasts <- keys[startsWith(keys, prefix) & grepl("^[0-9]+$", substring(keys, nchar(prefix) + 1L))]
    drop <- list()
    drop[[values]] <- list(layers = paste0(name, "_normalized"))
    if (level != values) {
      drop[[level]] <- list(layers = paste0(name, "_aggregated"))
    }
    drop[[level]]$varm <- contrasts
    apbCatalogR::remove_parquet_tables(path, drop)
    unlink(folder, recursive = TRUE)
  }
  unlink(job, recursive = TRUE)
}

comparison <- function(root, analyses) {
  if (length(analyses) < 2L || !all(vapply(analyses, valid_name, logical(1)))) {
    stop("Select analyses to compare.")
  }
  comp <- compare_deas(file.path(root, "result.parquet"), analyses)
  list(aligned = comp$aligned(), coverage = comp$coverage(), conflicts = comp$conflicts())
}

method_catalog <- function() {
  facades <- Filter(function(x) x$standard_contrasts && !x$needs_saint_annotation, prolfqua::list_facades())
  ids <- sort(names(facades), method = "radix")
  stats::setNames(
    lapply(ids, function(id) {
      entry <- facades[[id]]
      list(
        name = id,
        label = entry$label,
        description = entry$description,
        package = entry$package,
        needs = entry$needs,
        needs_log = entry$needs_log,
        schema = prolfqua::facade_schema(id)
      )
    }),
    ids
  )
}

input_modes <- function(info, methods) {
  mode <- function(id, label, level, values, needs = "aggregated") {
    ids <- names(Filter(function(x) x$needs == needs, methods))
    if (!length(ids)) {
      return(NULL)
    }
    preferred <- if (needs == "nested") "ropeca_nested" else "lm_impute"
    list(
      id = id,
      label = label,
      level = level,
      values = values,
      methods = as.list(ids),
      defaultMethod = if (preferred %in% ids) preferred else ids[[1L]]
    )
  }
  levels <- names(info$levels)
  protein <- if (is.null(info$inference)) "Proteins" else "Prozor groups"
  peptides <- any(c("peptide", "peptidoform_ion") %in% levels)
  Filter(
    Negate(is.null),
    list(
      if (peptides) mode("aggregate", paste(protein, "· median polish"), "protein", "peptide"),
      if (peptides) mode("nested", paste(protein, "· nested model"), "protein", "peptide", "nested"),
      if (peptides) mode("peptide", "Peptides", "peptide", "peptide"),
      if ("protein" %in% levels) mode("software", "Proteins · software values", "protein", "protein")
    )
  )
}
