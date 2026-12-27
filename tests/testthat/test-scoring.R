for (method in c("VISION", "AUCell", "ssGSEA", "GSVA")) {
  for (type in c("KEGG", "REACTOME")) {
    test_that(paste(method, "scores", type, "and keeps cell names"), {
      if (method %in% c("ssGSEA", "GSVA")) skip_if_not_installed("GSVA")
      counts <- example_counts(type = type)
      set.seed(1)
      scores <- quietly(sc.metabolism(counts, method = method, ncores = 1,
                                      metabolism.type = type))
      expect_s3_class(scores, "data.frame")
      expect_identical(colnames(scores), colnames(counts))
      expect_gt(nrow(scores), 60)
      expect_false(anyNA(scores))

      pathway <- if (type == "KEGG") glycolysis else "Glucose metabolism"
      values <- unlist(scores[pathway, ])
      expect_gt(min(values[1:20]), max(values[21:40]))
    })
  }
}

test_that("method and gene set names ignore case", {
  skip_if_not_installed("GSVA")
  counts <- example_counts()
  expect_equal(quietly(sc.metabolism(counts, "ssgsea", ncores = 1)),
               quietly(sc.metabolism(counts, "ssGSEA", ncores = 1, metabolism.type = "kegg")))
})

test_that("unknown choices are reported", {
  counts <- example_counts()
  expect_error(sc.metabolism(counts, method = "gsea"), "`method` must be one of")
  expect_error(sc.metabolism(counts, metabolism.type = "GO"), "`metabolism.type` must be one of")
  expect_error(sc.metabolism(counts, imputation = NA), "`imputation`")
  expect_error(sc.metabolism(counts, ncores = 0), "`ncores`")
})

test_that("data frame, dense and sparse input give the same scores", {
  counts <- example_counts()
  sparse <- quietly(sc.metabolism(counts, "VISION", ncores = 1))
  expect_equal(quietly(sc.metabolism(as.matrix(counts), "VISION", ncores = 1)), sparse)
  expect_equal(quietly(sc.metabolism(
    data.frame(as.matrix(counts), check.names = FALSE), "VISION", ncores = 1)), sparse)
})

test_that("VISION scores equal those of the full VISION analysis", {
  skip_on_cran()
  # VISION's own default of two cores fails on Windows.
  old <- options(mc.cores = 1L)
  on.exit(options(old))
  counts <- example_counts(200)
  n_umi <- Matrix::colSums(counts)
  scaled <- t(t(as.matrix(counts)) / n_umi) * median(n_umi)
  set.seed(1)
  full <- quietly(VISION::analyze(VISION::Vision(
    scaled, signatures = scMetabolism:::.gene_set_file("KEGG"))))
  fast <- quietly(sc.metabolism(counts, "VISION", ncores = 1))
  expect_equal(as.matrix(fast), t(full@SigScores), tolerance = 1e-10)
})

test_that("VISION restores mc.cores", {
  old <- options(mc.cores = 7L)
  on.exit(options(old))
  quietly(sc.metabolism(example_counts(), "VISION", ncores = 1))
  expect_identical(getOption("mc.cores"), 7L)
})

test_that("a cell without counts does not break VISION", {
  counts <- example_counts()
  counts[, 3] <- 0
  scores <- quietly(sc.metabolism(counts, "VISION", ncores = 1))
  expect_identical(ncol(scores), ncol(counts))
  expect_false(anyNA(scores[, -3]))
})

test_that("AUCell gives the same scores in blocks", {
  counts <- example_counts()
  sets <- scMetabolism:::.read_gene_sets(scMetabolism:::.gene_set_file("KEGG"))
  set.seed(1)
  whole <- quietly(scMetabolism:::.score_aucell(counts, sets))
  set.seed(1)
  blocks <- quietly(scMetabolism:::.score_aucell(counts, sets, block_size = 13L))
  expect_equal(blocks, whole)
})

test_that("unusable gene names are explained", {
  counts <- example_counts()
  mouse <- counts
  rownames(mouse) <- paste0(substr(rownames(mouse), 1, 1),
                            tolower(substring(rownames(mouse), 2)), "x")
  expect_error(quietly(sc.metabolism(mouse)), "human gene symbols")
  rownames(mouse) <- sub("x$", "", rownames(mouse))
  expect_error(sc.metabolism(mouse), "another species")
  ensembl <- counts
  rownames(ensembl) <- sprintf("ENSG%011d", seq_len(nrow(ensembl)))
  expect_error(sc.metabolism(ensembl), "Ensembl")
  expect_error(sc.metabolism(unname(as.matrix(counts))), "row names")
  expect_error(sc.metabolism(data.frame(gene = "HK1", cell = 1)), "non-numeric")
})

test_that("gene sets hold gene symbols only", {
  for (type in c("KEGG", "REACTOME")) {
    genes <- pathway_genes(type)
    expect_match(genes, "^[A-Za-z0-9-]+$")
  }
})
