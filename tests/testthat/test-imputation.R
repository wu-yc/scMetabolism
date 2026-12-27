low_rank_counts <- function() {
  set.seed(3)
  genes <- pathway_genes()
  n_cells <- 300
  program <- cbind(rgamma(length(genes), 0.5), rgamma(length(genes), 0.5))
  weight <- rbind(rep(c(3, 0.2), each = n_cells / 2), rep(c(0.2, 3), each = n_cells / 2))
  matrix(rpois(length(genes) * n_cells, program %*% weight), length(genes),
         dimnames = list(genes, paste0("cell-", seq_len(n_cells))))
}

test_that("ALRA gets log-normalized values with cells in rows", {
  counts <- low_rank_counts()
  set.seed(1)
  output <- capture.output(
    imputed <- scMetabolism:::.impute_counts(scMetabolism:::.as_sparse_counts(counts))
  )
  expect_match(output, "Read matrix with 300 cells", all = FALSE)
  expect_identical(dimnames(imputed), dimnames(counts))

  set.seed(1)
  capture.output(expected <- alra(normalize_data(t(counts[rowSums(counts) > 0, ])))[[3]])
  imputed <- as.matrix(imputed)
  expect_equal(unname(imputed[rowSums(counts) > 0, ]), unname(t(expected)))
  expect_gt(mean(imputed > 0), mean(counts > 0))
})

test_that("empty genes and cells stay in place", {
  counts <- low_rank_counts()
  counts[5, ] <- 0
  counts[, 7] <- 0
  imputed <- quietly(scMetabolism:::.impute_counts(scMetabolism:::.as_sparse_counts(counts)))
  expect_identical(dimnames(imputed), dimnames(counts))
  expect_true(all(imputed[5, ] == 0))
  expect_true(all(imputed[, 7] == 0))
})

for (method in c("VISION", "AUCell", "ssGSEA", "GSVA")) {
  test_that(paste("imputation works with", method), {
    if (method %in% c("ssGSEA", "GSVA")) skip_if_not_installed("GSVA")
    counts <- low_rank_counts()
    if (method == "GSVA") counts <- counts[, c(1:60, 151:210)]
    set.seed(1)
    scores <- quietly(sc.metabolism(counts, method, imputation = TRUE, ncores = 1))
    expect_identical(colnames(scores), colnames(counts))
    expect_false(anyNA(scores))
  })
}

test_that("too little data for imputation is reported", {
  expect_error(quietly(sc.metabolism(example_counts(40), imputation = TRUE)),
               "at least 100 cells")
})

test_that("alra() still rejects other classes", {
  expect_error(quietly(alra(as.data.frame(matrix(1, 5, 5)))), "class data.frame")
})
