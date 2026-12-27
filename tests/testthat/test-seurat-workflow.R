test_that("10x barcodes ending in -1 are kept", {
  obj <- scored_object()
  expect_true(validObject(obj))
  scores <- obj@assays$METABOLISM$score
  expect_identical(colnames(scores), colnames(obj))
  expect_equal(as.matrix(scores),
               as.matrix(quietly(sc.metabolism(example_counts(), ncores = 1))),
               ignore_attr = TRUE)
})

test_that("missing assays and scores are reported", {
  obj <- example_object()
  expect_error(sc.metabolism.Seurat(example_counts()), "must be a Seurat object")
  expect_error(DotPlot.metabolism(obj, glycolysis, "group"), "Run sc.metabolism.Seurat")
})

test_that("scores saved by older versions can still be plotted", {
  obj <- example_object()
  old <- quietly(sc.metabolism(example_counts(), ncores = 1))
  names(old) <- make.names(names(old))
  expected <- unlist(old[glycolysis, ], use.names = FALSE)
  # 0.2.1 stored a plain list, which needs the v4 layout of the slot.
  obj@assays <- c(obj@assays, list(METABOLISM = list(score = old)))
  expect_equal(unlist(scMetabolism:::.get_metabolism_scores(obj)[glycolysis, ],
                      use.names = FALSE), expected)
})

test_that("DimPlot shows each cell's own score", {
  obj <- scored_object()
  plot <- quietly(DimPlot.metabolism(obj, glycolysis, dimention.reduction.run = FALSE))
  expect_s3_class(ggplot2::ggplot_build(plot)$plot, "ggplot")
  expect_identical(rownames(plot$data), colnames(obj))
  expect_equal(plot$data$metabolism_score,
               unname(as.matrix(obj@assays$METABOLISM$score)[glycolysis, ]))
  expect_equal(plot$data$dimension_1, seq_len(ncol(obj)))
})

test_that("DimPlot runs UMAP and t-SNE with fewer than 40 components", {
  obj <- quietly(Seurat::NormalizeData(scored_object()))
  obj <- quietly(Seurat::ScaleData(obj, features = rownames(obj)))
  obj <- quietly(Seurat::RunPCA(obj, features = rownames(obj), npcs = 15))
  expect_s3_class(quietly(DimPlot.metabolism(obj, glycolysis)), "ggplot")

  tsne <- suppressWarnings(Seurat::RunTSNE(obj, dims = 1:15, perplexity = 5))
  expect_s3_class(quietly(DimPlot.metabolism(tsne, glycolysis, "tsne", FALSE)), "ggplot")
  expect_s3_class(quietly(DimPlot.metabolism(obj, glycolysis, "pca", FALSE)), "ggplot")
})

test_that("DimPlot explains a missing reduction", {
  obj <- scored_object()
  expect_error(quietly(DimPlot.metabolism(obj, glycolysis, "harmony", FALSE)), "Available: umap")
  expect_error(quietly(DimPlot.metabolism(obj, glycolysis)), "needs a PCA")
})

test_that("DotPlot shows the scaled group medians in factor order", {
  obj <- scored_object()
  pathways <- c(glycolysis, "Oxidative phosphorylation")
  scores <- as.matrix(obj@assays$METABOLISM$score)
  raw <- quietly(DotPlot.metabolism(obj, pathways, "group", norm = "na"))$data
  for (i in seq_len(nrow(raw))) {
    expect_equal(raw$score[i],
                 median(scores[raw$pathway[i], obj$group == raw$group[i]]))
  }
  expect_identical(levels(raw$group), c("low", "high"))

  by_pathway <- quietly(DotPlot.metabolism(obj, pathways, "group"))
  expect_setequal(by_pathway$data$score, c(0, 1))
  expect_equal(by_pathway$data$score[by_pathway$data$pathway == glycolysis &
                                       by_pathway$data$group == "high"], 1)
  expect_silent(ggplot2::ggplot_build(by_pathway))
  expect_silent(ggplot2::ggplot_build(quietly(DotPlot.metabolism(obj, pathways, "group", "x"))))
})

test_that("the README example phenotype \"ident\" works", {
  obj <- scored_object()
  SeuratObject::Idents(obj) <- "group"
  dot <- quietly(DotPlot.metabolism(obj, glycolysis, "ident"))
  box <- quietly(BoxPlot.metabolism(obj, glycolysis, "ident"))
  expect_setequal(as.character(dot$data$group), c("low", "high"))
  expect_equal(nrow(box$data), ncol(obj))
  expect_silent(ggplot2::ggplot_build(box))
})

test_that("one group does not turn DotPlot into NaN", {
  obj <- scored_object()
  obj$one <- "all"
  expect_false(anyNA(quietly(DotPlot.metabolism(obj, glycolysis, "one"))$data$score))
})

test_that("wrong pathways and phenotypes are reported", {
  obj <- scored_object()
  expect_error(quietly(DotPlot.metabolism(obj, "Glycolysiss", "group")), "Glycolysiss")
  expect_error(quietly(BoxPlot.metabolism(obj, glycolysis, "celltype")), "Available: ident")
  utils::capture.output(expect_warning(
    plot <- DotPlot.metabolism(obj, c(glycolysis, "Glycolysiss"), "group"), "Glycolysiss"
  ))
  expect_identical(unique(plot$data$pathway), glycolysis)
})

test_that("cells without a group are left out", {
  obj <- scored_object()
  obj$partial <- ifelse(seq_len(ncol(obj)) <= 5, NA, "a")
  plot <- quietly(BoxPlot.metabolism(obj, glycolysis, "partial"))
  expect_equal(nrow(plot$data), ncol(obj) - 5)
})

test_that("plots work without attaching other packages", {
  skip_on_cran()
  data <- normalizePath(tempfile(fileext = ".rds"), "/", mustWork = FALSE)
  script <- tempfile(fileext = ".R")
  saveRDS(scored_object(), data)
  writeLines(c(
    sprintf("obj <- readRDS('%s')", data),
    sprintf("plot <- scMetabolism::BoxPlot.metabolism(obj, '%s', 'group')", glycolysis),
    "stopifnot(inherits(plot, 'ggplot'), !'package:ggplot2' %in% search())",
    "cat('fine')"
  ), script)
  output <- system2(file.path(R.home("bin"), "Rscript"), shQuote(script),
                    stdout = TRUE, stderr = FALSE)
  expect_match(paste(output, collapse = ""), "fine$")
})
