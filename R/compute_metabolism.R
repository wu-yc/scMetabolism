#' Quantify metabolic pathway activity from a count matrix
#'
#' Scores every cell for the metabolic pathways of KEGG or REACTOME. Use
#' [sc.metabolism.Seurat()] if your data are in a Seurat object.
#'
#' @section Reproducibility:
#' `AUCell` ranks genes with equal counts in random order, and the imputation
#' uses a randomized decomposition. Call [set.seed()] first to get the same
#' scores every time.
#'
#' @section Memory:
#' Counts are kept sparse for `VISION`, `AUCell` and `ssGSEA`. `GSVA` and the
#' imputation need the whole matrix in dense form, so they suit small datasets.
#'
#' @param countexp UMI counts with genes in rows and cells in columns: a data
#'   frame, a matrix or a sparse matrix from the Matrix package. Row names must
#'   be human gene symbols.
#' @param method Scoring method: `"VISION"`, `"AUCell"`, `"ssGSEA"` or `"GSVA"`.
#'   Upper and lower case are treated alike. `ssGSEA` and `GSVA` need the GSVA
#'   package from Bioconductor.
#' @param imputation Whether to impute the data with [alra()] before scoring.
#'   Needs at least 100 cells and 100 genes.
#' @param ncores Number of CPU cores. Used by `VISION`, `ssGSEA` and `GSVA`;
#'   `AUCell` runs on one core.
#' @param metabolism.type Pathway collection: `"KEGG"` (85 pathways) or
#'   `"REACTOME"` (82 pathways).
#'
#' @return A data frame of scores with pathways in rows and cells in columns.
#'   Pathways with too few genes in the data are left out by the scoring method.
#' @export
#' @examples
#' genes <- unique(unlist(lapply(
#'   strsplit(readLines(system.file("extdata", "KEGG_metabolism_nc.gmt",
#'                                  package = "scMetabolism")), "\t"),
#'   function(x) x[-(1:2)]
#' )))
#' set.seed(1)
#' counts <- matrix(rpois(length(genes) * 20, 1), ncol = 20,
#'                  dimnames = list(genes, paste0("cell", 1:20)))
#' scores <- sc.metabolism(counts, method = "VISION", ncores = 1)
#' scores[1:3, 1:3]
sc.metabolism <- function(countexp, method = "VISION", imputation = FALSE,
                          ncores = 2, metabolism.type = "KEGG") {
  scores <- .score_metabolism(countexp, method = method,
                              imputation = imputation, ncores = ncores,
                              metabolism.type = metabolism.type)
  # check.names = FALSE keeps cell names such as "AAACCTGAGAAACCAT-1" intact.
  data.frame(scores, check.names = FALSE)
}

# Shared by sc.metabolism() and sc.metabolism.Seurat().
# Returns a numeric matrix, pathways x cells.
.score_metabolism <- function(counts, method, imputation, ncores,
                              metabolism.type) {
  method <- .match_choice(method, c("VISION", "AUCell", "ssGSEA", "GSVA"),
                          "method")
  metabolism.type <- .match_choice(metabolism.type, c("KEGG", "REACTOME"),
                                   "metabolism.type")
  if (method %in% c("ssGSEA", "GSVA") &&
      !requireNamespace("GSVA", quietly = TRUE)) {
    stop(method, " needs the GSVA package. Install it with ",
         "BiocManager::install(\"GSVA\").", call. = FALSE)
  }
  if (!is.logical(imputation) || length(imputation) != 1L || is.na(imputation)) {
    stop("`imputation` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(ncores) || length(ncores) != 1L || is.na(ncores) || ncores < 1) {
    stop("`ncores` must be a positive number.", call. = FALSE)
  }
  ncores <- as.integer(ncores)

  cat(sprintf("Your choice is: %s\n", metabolism.type))
  gmt_file <- .gene_set_file(metabolism.type)
  gene_sets <- .read_gene_sets(gmt_file)

  counts <- .as_sparse_counts(counts)
  .check_gene_overlap(rownames(counts), gene_sets)

  if (imputation) {
    cat("Start imputation...\n")
    cat("Citation: George C. Linderman, Jun Zhao, Yuval Kluger. Zero-preserving imputation of scRNA-seq data using low-rank approximation. bioRxiv. doi: https://doi.org/10.1101/397588 \n")
    counts <- .impute_counts(counts)
  }

  cat("Start quantify the metabolism activity...\n")
  scores <- switch(
    method,
    VISION = .score_vision(counts, gmt_file, ncores, log_normalized = imputation),
    AUCell = .score_aucell(counts, gene_sets),
    ssGSEA = .score_gsva(counts, gene_sets, "ssgsea", ncores),
    GSVA = .score_gsva(counts, gene_sets, "gsva", ncores)
  )

  cat("\nPlease Cite: \nYingcheng Wu, Qiang Gao, et al. Cancer Discovery. 2021. \nhttps://pubmed.ncbi.nlm.nih.gov/34417225/   \n\n")
  scores
}

# Case-insensitive match, so "ssgsea" from the documentation also works.
.match_choice <- function(value, choices, argument) {
  hit <- if (is.character(value) && length(value) == 1L) {
    match(tolower(value), tolower(choices))
  } else {
    NA_integer_
  }
  if (is.na(hit)) {
    stop(sprintf("`%s` must be one of: %s.", argument,
                 paste(sprintf("\"%s\"", choices), collapse = ", ")),
         call. = FALSE)
  }
  choices[[hit]]
}

.gene_set_file <- function(metabolism.type) {
  file <- c(KEGG = "KEGG_metabolism_nc.gmt",
            REACTOME = "REACTOME_metabolism.gmt")[[metabolism.type]]
  system.file("extdata", file, package = "scMetabolism", mustWork = TRUE)
}

.read_gene_sets <- function(gmt_file) {
  fields <- strsplit(readLines(gmt_file), "\t", fixed = TRUE)
  sets <- lapply(fields, function(x) unique(x[-(1:2)]))
  names(sets) <- vapply(fields, `[[`, character(1), 1L)
  sets
}

# Turn any supported input into a dgCMatrix without going through a dense copy.
.as_sparse_counts <- function(counts) {
  if (is.data.frame(counts)) {
    numeric_columns <- vapply(counts, is.numeric, logical(1))
    if (!all(numeric_columns)) {
      stop("`countexp` has non-numeric columns (for example \"",
           names(counts)[!numeric_columns][[1L]],
           "\"). Put the gene names in the row names and keep only counts.",
           call. = FALSE)
    }
    counts <- as.matrix(counts)
  }
  if (is.null(rownames(counts)) || is.null(colnames(counts))) {
    stop("Counts need gene symbols as row names and cell names as column names.",
         call. = FALSE)
  }
  if (is.matrix(counts)) {
    counts <- Matrix::Matrix(counts, sparse = TRUE, doDiag = FALSE)
  }
  if (!methods::is(counts, "dgCMatrix")) {
    counts <- if (methods::is(counts, "Matrix")) {
      methods::as(methods::as(methods::as(counts, "dMatrix"),
                              "generalMatrix"), "CsparseMatrix")
    } else {
      methods::as(counts, "dgCMatrix")
    }
  }
  if (anyNA(counts@x)) {
    stop("Counts contain missing values.", call. = FALSE)
  }
  counts
}

.check_gene_overlap <- function(genes, gene_sets) {
  pathway_genes <- unique(unlist(gene_sets, use.names = FALSE))
  overlap <- mean(pathway_genes %in% genes)
  if (overlap >= 0.05) {
    return(invisible(overlap))
  }

  hint <- if (mean(grepl("^ENS[A-Z]*G[0-9]+", genes)) > 0.5) {
    "The row names look like Ensembl IDs; convert them to gene symbols."
  } else if (mean(pathway_genes %in% toupper(genes)) > 0.2) {
    paste("The row names look like symbols of another species, such as mouse;",
          "convert them to human orthologues.")
  } else {
    "Row names must be human gene symbols such as \"HK1\"."
  }
  text <- sprintf("Only %.1f%% of the pathway genes are in the data. %s",
                  100 * overlap, hint)
  if (overlap == 0) stop(text, call. = FALSE)
  warning(text, call. = FALSE)
  invisible(overlap)
}

# ALRA expects log-normalized values with cells in rows, whereas our counts have
# genes in rows. Returns imputed log-normalized values, genes x cells.
.impute_counts <- function(counts) {
  keep_genes <- Matrix::rowSums(counts) > 0
  keep_cells <- Matrix::colSums(counts) > 0
  if (sum(keep_genes) < 100L || sum(keep_cells) < 100L) {
    stop("Imputation needs at least 100 cells and 100 expressed genes.",
         call. = FALSE)
  }
  normalized <- normalize_data(as.matrix(Matrix::t(counts[keep_genes, keep_cells])))
  completed <- alra(normalized)[["A_norm_rank_k_cor_sc"]]

  imputed <- matrix(0, nrow(counts), ncol(counts), dimnames = dimnames(counts))
  imputed[keep_genes, keep_cells] <- t(completed)
  .as_sparse_counts(imputed)
}

.score_vision <- function(counts, gmt_file, ncores, log_normalized = FALSE) {
  if (any(counts@x < 0)) {
    stop("VISION needs counts or normalized expression without negative values.",
         call. = FALSE)
  }
  # VISION takes the logarithm itself.
  if (log_normalized) counts@x <- expm1(counts@x)

  n_umi <- Matrix::colSums(counts)
  size_factor <- stats::median(n_umi) / n_umi
  size_factor[n_umi == 0] <- 0
  scaled <- counts %*% Matrix::Diagonal(x = size_factor)
  dimnames(scaled) <- dimnames(counts)

  old <- options(mc.cores = if (.Platform$OS.type == "windows") 1L else ncores)
  on.exit(options(old), add = TRUE)

  # Only the signature scores are needed, so the rest of VISION::analyze()
  # (projections, clustering, differential tests) is skipped. pool = FALSE keeps
  # one score per cell in datasets of more than 100,000 cells.
  vision <- VISION::Vision(scaled, signatures = gmt_file, pool = FALSE)
  vision <- VISION::calcSignatureScores(vision, sig_gene_importance = FALSE)
  t(vision@SigScores)
}

# Cells are ranked independently, so scoring them in blocks gives the same
# result and bounds the size of the dense ranking matrix.
.score_aucell <- function(counts, gene_sets, block_size = 2000L) {
  score_block <- function(start) {
    cells <- start:min(start + block_size - 1L, ncol(counts))
    rankings <- AUCell::AUCell_buildRankings(
      as.matrix(counts[, cells, drop = FALSE]),
      plotStats = FALSE, verbose = FALSE
    )
    auc <- AUCell::AUCell_calcAUC(gene_sets, rankings, verbose = start == 1L)
    AUCell::getAUC(auc)
  }

  starts <- seq(1L, ncol(counts), by = block_size)
  first <- score_block(1L)
  # Every block has the same genes, so later blocks only repeat the messages.
  rest <- lapply(starts[-1L], function(start) suppressWarnings(score_block(start)))
  do.call(cbind, c(list(first), rest))
}

.score_gsva <- function(counts, gene_sets, method, ncores) {
  # The Poisson kernel is only defined for counts.
  kcdf <- if (all(counts@x == round(counts@x))) "Poisson" else "Gaussian"

  # GSVA switches to a different algorithm for sparse input. ssGSEA scores are
  # the same either way.
  if (method == "gsva") counts <- as.matrix(counts)

  if (!"gsvaParam" %in% getNamespaceExports("GSVA")) {
    # GSVA before 1.50 (Bioconductor 3.17 and older).
    return(GSVA::gsva(as.matrix(counts), gene_sets, method = method,
                      kcdf = kcdf, parallel.sz = ncores))
  }

  param <- if (method == "gsva") {
    GSVA::gsvaParam(counts, gene_sets, kcdf = kcdf)
  } else {
    GSVA::ssgseaParam(counts, gene_sets)
  }
  workers <- if (ncores == 1L) {
    BiocParallel::SerialParam()
  } else if (.Platform$OS.type == "windows") {
    BiocParallel::SnowParam(ncores)
  } else {
    BiocParallel::MulticoreParam(ncores)
  }
  as.matrix(GSVA::gsva(param, verbose = FALSE, BPPARAM = workers))
}
