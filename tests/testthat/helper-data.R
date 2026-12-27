pathway_genes <- function(type = "KEGG") {
  sets <- scMetabolism:::.read_gene_sets(scMetabolism:::.gene_set_file(type))
  unique(unlist(sets, use.names = FALSE))
}

# Counts for two groups of cells with 10x-style barcodes. The genes of
# "Glycolysis / Gluconeogenesis" are higher in the first half of the cells.
example_counts <- function(n_cells = 40, type = "KEGG") {
  set.seed(42)
  sets <- scMetabolism:::.read_gene_sets(scMetabolism:::.gene_set_file(type))
  genes <- c(unique(unlist(sets, use.names = FALSE)), paste0("OTHER", 1:300))
  rate <- matrix(stats::rgamma(length(genes), 0.6, 1), length(genes), n_cells)
  up <- genes %in% sets[[grep("^Gly.*Gluco|^Glucose metabolism$", names(sets))[1]]]
  rate[up, seq_len(n_cells / 2)] <- rate[up, seq_len(n_cells / 2)] * 5 + 1
  barcodes <- vapply(seq_len(n_cells), function(i) {
    paste(c("A", "C", "G", "T")[(i %/% 4^(0:7)) %% 4 + 1], collapse = "")
  }, character(1))
  Matrix::Matrix(
    matrix(stats::rpois(length(rate), rate), length(genes), n_cells,
           dimnames = list(genes, paste0(barcodes, "-1"))),
    sparse = TRUE
  )
}

quietly <- function(expr) {
  utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
  value
}

glycolysis <- "Glycolysis / Gluconeogenesis"

example_object <- function(counts = example_counts()) {
  obj <- suppressWarnings(SeuratObject::CreateSeuratObject(counts))
  obj$group <- factor(rep(c("high", "low"), each = ncol(obj) / 2),
                      levels = c("low", "high"))
  embeddings <- matrix(seq_len(2 * ncol(obj)), ncol = 2,
                       dimnames = list(colnames(obj), c("umap_1", "umap_2")))
  obj[["umap"]] <- suppressWarnings(
    SeuratObject::CreateDimReducObject(embeddings, key = "umap_", assay = "RNA")
  )
  obj
}

scored_object <- function() {
  quietly(sc.metabolism.Seurat(example_object(), method = "VISION", ncores = 1))
}
