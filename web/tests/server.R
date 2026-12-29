library(testthat)
source("server/archive.R")
source("server/store.R")

test_that("manifest paths stay inside an uploaded APB directory", {
  levels <- list(protein = list(obs = list(file = "../outside")))
  expect_error(check_manifest(list(format = "apb2-parsed-levels-parquet", levels = levels)), "path")
})

test_that("unused workspaces expire after 30 days", {
  dir <- withr::local_tempdir()
  old <- file.path(dir, token())
  recent <- token()
  dir.create(old)
  dir.create(file.path(dir, recent))
  Sys.setFileTime(old, Sys.time() - 30 * 86400 - 1)
  sweep_workspaces(dir, function(root) FALSE)
  expect_identical(workspace_ids(dir), recent)
})

test_that("an APB ZIP retains rerun files only in the analysis folder", {
  root <- withr::local_tempdir()
  dir <- file.path(root, "x.parquet", "prolfquapb", "one")
  dir.create(dir, recursive = TRUE)
  meta <- list(format = "apb2-parsed-levels-parquet", levels = list(protein = list(directory = "protein")))
  jsonlite::write_json(meta, file.path(root, "x.parquet", "manifest.json"), auto_unbox = TRUE)
  files <- c("annotation.tsv", "settings.yaml", "record.json")
  for (file in files) {
    writeLines(file, file.path(dir, file))
  }
  writeLines("extra", file.path(root, "x.parquet", "settings.yaml"))
  zip::zip(file.path(root, "upload.zip"), "x.parquet", root = root, mode = "mirror")
  unpack(root)
  result <- file.path(root, "result.parquet")
  for (file in files) {
    expect_identical(readLines(file.path(result, "prolfquapb", "one", file)), file)
  }
  expect_false(file.exists(file.path(result, "settings.yaml")))
})

source("inspect.R")
source("server/normalization.R")

test_that("mean vs SD uses the report LOESS on the displayed points", {
  x <- seq(1, 12, length.out = 2150)
  points <- mean_sd(cbind(x, x + sin(x), x + 1))
  line <- smooth_sd(points)
  expect_equal(nrow(points), 2000L)
  expect_equal(range(line$x), range(points[, 1]))
  expect_true(all(diff(line$x) > 0))
  fit <- loess(sd ~ intensity, data.frame(intensity = points[, 1], sd = points[, 2]))
  expect_equal(line$y, unname(predict(fit, line$x)))
  expect_null(smooth_sd(points[1:2, ]))
  expect_null(smooth_sd(cbind(rep(3, 50), 1:50)))
})

test_that("the heatmap keeps one row per incomplete feature and the original sample indices", {
  x <- rbind(c(1, 2, NA, 1, NA, 4), c(2, NA, 1, NA, NA, 3), c(NA, 4, 7, 3, NA, 2))
  colnames(x) <- letters[1:6]
  map <- missing_heatmap(x)
  expect_equal(sort(unlist(map$runs)), 1:3)
  expect_equal(sort(unlist(map$rows)), c("001", "010", "010", "100", "111"))
  expect_equal(unlist(map$labels)[unlist(map$rows) == "111"], "e")
  expect_equal(unlist(map$runs), hclust(dist(is.na(x[, 1:5]), method = "binary"))$order)
  expect_length(missing_heatmap(matrix(1, 3, 4))$rows, 0L)
  expect_length(missing_heatmap(x[, 1, drop = FALSE])$rows, 1L)
  expect_length(missing_heatmap(x[, rep(1:4, 3000)])$rows, 10000L)
})

test_that("group summaries include features absent in one group but omit those without a mean from densities", {
  x <- rbind(c(2, 4, NA, 1), c(6, NA, NA, 7), c(NA, 4, 7, 3))
  summary <- missing_by_group(x, c(1, 1, 2))
  expect_equal(summary[[1]]$counts, c(2, 1, 1))
  expect_equal(summary[[2]]$counts, c(3, 1))
  expect_length(summary[[1]]$density, 2)
  expect_null(summary[[1]]$density[[2]])
  expect_equal(summary[[1]]$density[[1]]$x, signif(density(log10(c(4, 4)), n = 160)$x, 6))
})

test_that("sample filling uses each column's own first percentile and leaves the observations intact", {
  x <- cbind(c(1, NA, 5), c(NA, 2, 12), c(7, 4, 6))
  rownames(x) <- letters[1:3]
  filled <- sample_fill(x)
  expect_equal(filled[!is.na(x)], x[!is.na(x)])
  expect_equal(as.numeric(filled[is.na(x)]), c(1.04, 2.1))
  views <- sample_views(x, x)
  expect_equal(sum(is.na(x)), 2)
  expect_equal(views$missing, c(1, 1, 0))
  expect_equal(sum(is.na(views$observed)), 2)
  expect_false(anyNA(views$imputed))
  expect_null(views$pca)
  expect_equal(views$filledPca$features, 3)
  expected <- t(scale(t(x[unlist(views$features), ])))
  expect_equal(as.vector(views$observed), as.vector(round(expected, 3)))
})

test_that("abundance orders rows and shows a complete-linkage sample tree on row z-scores", {
  x <- rbind(a = c(1, 5, NA, NA), b = c(NA, NA, 4, 7), c = c(1, 3, 9, 4), d = c(4, 2, 1, 8))
  views <- sample_views(x, 2^x)
  ids <- unlist(views$features)
  row_ref <- hclust(dist(t(scale(t(sample_fill(x)[ids, ])))))
  expect_true(views$rowsFilled)
  expect_equal(unlist(views$rowOrder), row_ref$order)
  ref <- hclust(dist(scale(t(x[ids, ]))), method = "complete")
  expect_false(views$columnTree$filled)
  expect_equal(views$columnTree$order, ref$order)
  expect_equal(views$columnTree$merge, ref$merge)
  expect_equal(unlist(views$columnTree$height), ref$height)
})

test_that("heatmap keeps the top 500 by observed raw CV before scaling transformed values", {
  raw <- rbind(c(10000, 12000, 11000), c(1, 5, NA), cbind(1, 2, 3:501), c(1, NA, NA))
  rownames(raw) <- paste0("f", seq_len(nrow(raw)))
  views <- sample_views(log2(raw), raw)
  expect_length(views$features, 500)
  expect_setequal(unlist(views$features), rownames(raw)[2:501])
  expect_equal(views$features[[1]], "f501")
  expect_equal(views$observed[1, ], unname(round(as.numeric(scale(log2(raw[501, ]))), 3)))
})

test_that("variability uses measured replicates and the sample standard deviation", {
  x <- rbind(c(2, 4, 8, NA), c(NA, 4, 8, 16))
  summary <- spread_summary(x, log2(x), log2(x) * 2, c("A", "A", "B", "B"))
  expect_equal(summary[[1]]$cv[101], signif(sd(c(2, 4)) / 3, 5))
  expect_equal(summary[[2]]$log2[101], signif(sd(c(3, 4)), 5))
  expect_equal(summary[[3]]$normalized[101], 2)
})

source("server/examples.R")

source("server/validation.R")

test_that("web normalization uses the loaded methods that accept raw APB input alone", {
  expect_identical(normalizations[1], "vsn")
  excluded <- c("none", "center_to_reference", "subtract_offsets")
  expect_setequal(normalizations, setdiff(prolfqua::list_normalization_methods(), excluded))
  for (name in names(prolfquanormalization::normalization_methods())) {
    expect_true(name %in% normalizations)
    expect_identical(normalization_labels[[name]], prolfquanormalization::normalization_methods()[[name]]$label)
  }
})

test_that("only indexed public results are prepared, outside private workspaces", {
  root <- withr::local_tempdir()
  entry <- list(id = "pb_01", studio = "artifacts/run/revision/scored.h5mu")
  expect_identical(example_entry(list(entry), "pb_01"), entry)
  expect_error(example_entry(list(entry), "pb_02"), "Unknown")
  expect_error(example_entry(list(entry), "../pb_01"), "Unknown")
  expect_identical(example_path(entry, root), file.path(root, ".benchmarks", "revision"))
  expect_identical(example_path(list(id = "local"), root), file.path("examples", "local"))
})

test_that("the Studio catalogue requires reviewed ion measurements and protein assignments", {
  rule <- list(
    software = "DIA-NN",
    pattern = "^2\\..*",
    fields = list(
      "ProForma_peptide",
      "ProForma_ion",
      "Protein_Group",
      "Precursor_Quantity",
      "apb_Decoy",
      "apb_Contaminant"
    )
  )
  available <- studio_coverage()
  expect_true(compatible_ions(rule, available))
  rule$fields <- setdiff(rule$fields, "Protein_Group")
  expect_false(compatible_ions(rule, available))
  evidence <- list(assigned = 1L, inferred_groups = 1L)
  expect_true(compatible_ions(rule, available, evidence))
  expect_false(compatible_ions(rule, available, list(assigned = 0L, inferred_groups = 0L)))
  rule$pattern <- "unknown"
  expect_false(compatible_ions(rule, available, evidence))
})

source("server/analysis.R")

test_that("model input comes from the loaded facade even when its name suggests otherwise", {
  prolfqua::register_facade("child_pair", "ContrastsROPECANestedFacade", "nested", label = "Child pairs")
  prolfqua::register_facade("special", "ContrastsLMFacade", "aggregated", standard_contrasts = FALSE)
  prolfqua::register_facade("special_design", "ContrastsLMFacade", "aggregated", needs_saint_annotation = TRUE)
  methods <- method_catalog()
  expect_identical(methods$child_pair$label, "Child pairs")
  expect_false(any(c("special", "special_design") %in% names(methods)))
  info <- list(levels = list(peptidoform_ion = 3L), inference = list())
  modes <- input_modes(info, methods["child_pair"])
  expect_length(modes, 1L)
  expect_identical(modes[[1]]$defaultMethod, "child_pair")
  expect_identical(modes[[1]]$label, "Prozor groups · nested model")
  expect_length(input_modes(list(levels = list(protein = 3L)), methods["child_pair"]), 0L)

  root <- withr::local_tempdir()
  samples <- list(list(file = "a", group = "A"), list(file = "b", group = "B"))
  save_json(info, file.path(root, "info.json"))
  save_json(samples, file.path(root, "original.json"))
  request <- list(
    samples = samples,
    contrasts = list(list(name = "diff", expression = "G_B - G_A")),
    settings = list(level = "protein", values = "peptide", normalization = "vsn", method = list(name = "child_pair"))
  )
  expect_identical(validate_fit(request, root, methods), request)
  request$settings$level <- "peptide"
  expect_error(validate_fit(request, root, methods), "unavailable")
  request$settings$method <- list(name = "lm", weights = NULL)
  expect_identical(validate_fit(request, root, methods), request)
  request$settings$values <- request$settings$level <- "protein"
  expect_error(validate_fit(request, root, methods), "unavailable")
})
