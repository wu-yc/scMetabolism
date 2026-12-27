#' Quantify metabolic pathway activity in a Seurat object
#'
#' Scores every cell from the counts of the `RNA` assay and stores the result in
#' a new `METABOLISM` assay. Works with Seurat v4 and v5, including v5 objects
#' whose counts are split into several layers.
#'
#' @inheritSection sc.metabolism Reproducibility
#' @inheritSection sc.metabolism Memory
#'
#' @param obj A Seurat object with UMI counts in its `RNA` assay.
#' @inheritParams sc.metabolism
#'
#' @return `obj` with the scores added. Get the matrix (pathways in rows, cells
#'   in columns) with `obj@assays$METABOLISM$score`.
#' @export
#' @examples
#' \dontrun{
#' obj <- sc.metabolism.Seurat(obj, method = "AUCell", metabolism.type = "KEGG")
#' scores <- obj@assays$METABOLISM$score
#' }
sc.metabolism.Seurat <- function(obj, method = "VISION", imputation = FALSE,
                                 ncores = 2, metabolism.type = "KEGG") {
  scores <- .score_metabolism(.get_seurat_counts(obj, assay = "RNA"),
                              method = method, imputation = imputation,
                              ncores = ncores, metabolism.type = metabolism.type)
  .set_metabolism_scores(obj, scores)
}

.get_seurat_counts <- function(obj, assay = "RNA") {
  if (!inherits(obj, "Seurat")) {
    stop("`obj` must be a Seurat object. For a plain matrix use sc.metabolism().",
         call. = FALSE)
  }
  if (!assay %in% names(obj@assays)) {
    stop(sprintf("Assay '%s' was not found in the Seurat object.", assay),
         call. = FALSE)
  }
  assay_obj <- obj[[assay]]

  if (inherits(assay_obj, "Assay5")) {
    # A merged or integrated v5 object can have several counts layers, for
    # example counts.sample1 and counts.sample2.
    layers <- SeuratObject::Layers(assay_obj, search = "^counts($|\\.)")
    if (length(layers) == 0L) {
      stop(sprintf("Assay '%s' does not contain a counts layer.", assay),
           call. = FALSE)
    }
    layer <- layers[[1L]]
    if (length(layers) > 1L) {
      assay_obj <- SeuratObject::JoinLayers(assay_obj, layers = "counts",
                                            new = "counts")
      layer <- "counts"
    }
    counts <- SeuratObject::LayerData(assay_obj, layer = layer)
  } else if ("LayerData" %in% getNamespaceExports("SeuratObject")) {
    # A v3-style assay with SeuratObject v5, where the slot argument is defunct.
    counts <- SeuratObject::LayerData(assay_obj, layer = "counts")
  } else {
    counts <- SeuratObject::GetAssayData(assay_obj, slot = "counts")
  }

  if (length(counts) == 0L) {
    stop(sprintf("Assay '%s' has no counts.", assay), call. = FALSE)
  }
  counts
}

.set_metabolism_scores <- function(obj, scores) {
  scores <- as.matrix(scores)
  if ("CreateAssay5Object" %in% getNamespaceExports("SeuratObject")) {
    create_assay5 <- getExportedValue("SeuratObject", "CreateAssay5Object")
    suppressWarnings({
      metabolism_assay <- create_assay5(data = scores)
      metabolism_assay$score <- scores
      metabolism_assay$data <- NULL
      obj[["METABOLISM"]] <- metabolism_assay
    })
  } else {
    # Seurat v4 has no assay class for this, so keep the package's own list.
    obj@assays$METABOLISM$score <- data.frame(scores, check.names = FALSE)
  }
  obj
}

# Scores as a data frame whose columns are cells of `obj`, in the order of `obj`.
.get_metabolism_scores <- function(obj) {
  if (!inherits(obj, "Seurat") || !"METABOLISM" %in% names(obj@assays)) {
    stop("No metabolism scores found. Run sc.metabolism.Seurat() first.",
         call. = FALSE)
  }
  scores <- data.frame(as.matrix(obj@assays$METABOLISM$score),
                       check.names = FALSE)

  cells <- colnames(obj)
  if (!any(cells %in% colnames(scores))) {
    # scMetabolism 0.2.1 and older stored "AAAC-1" as "AAAC.1".
    old_names <- make.names(cells)
    if (!anyDuplicated(old_names)) {
      renamed <- cells[match(colnames(scores), old_names)]
      scores <- scores[, !is.na(renamed), drop = FALSE]
      colnames(scores) <- renamed[!is.na(renamed)]
    }
  }
  cells <- cells[cells %in% colnames(scores)]
  if (length(cells) == 0L) {
    stop("The metabolism scores belong to other cells than this object. ",
         "Run sc.metabolism.Seurat() again.", call. = FALSE)
  }
  scores[, cells, drop = FALSE]
}
