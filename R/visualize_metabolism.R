#' Plot pathway activity
#'
#' `DimPlot.metabolism()` colours the cells of a UMAP or t-SNE by the score of
#' one pathway. `DotPlot.metabolism()` shows the median score of each group of
#' cells. `BoxPlot.metabolism()` shows the distribution of the scores in each
#' group.
#'
#' @param obj A Seurat object returned by [sc.metabolism.Seurat()].
#' @param pathway Name of the pathway, as in
#'   `rownames(obj@assays$METABOLISM$score)`. `DotPlot.metabolism()` and
#'   `BoxPlot.metabolism()` accept several.
#' @param dimention.reduction.type `"umap"`, `"tsne"` or the name of another
#'   reduction in `obj`.
#' @param dimention.reduction.run Whether to run UMAP or t-SNE again on up to 40
#'   principal components. Set it to `FALSE` to plot the reduction that is
#'   already in `obj`.
#' @param size Point size.
#' @param phenotype Name of the metadata column that defines the groups, or
#'   `"ident"` for the active identities of `obj`. The order of a factor is kept.
#' @param norm Rescale the median scores to 0 to 1 within each pathway (`"y"`),
#'   within each group (`"x"`), or not at all (`"na"`).
#' @param ncol Number of columns of panels.
#'
#' @return A ggplot object.
#' @name plot.metabolism
#' @examples
#' \dontrun{
#' pathways <- c("Glycolysis / Gluconeogenesis", "Citrate cycle (TCA cycle)")
#' DimPlot.metabolism(obj, pathways[1], dimention.reduction.run = FALSE)
#' DotPlot.metabolism(obj, pathways, phenotype = "ident")
#' BoxPlot.metabolism(obj, pathways, phenotype = "ident")
#' }
NULL

#' @rdname plot.metabolism
#' @export DimPlot.metabolism
DimPlot.metabolism <- function(obj, pathway, dimention.reduction.type = "umap",
                               dimention.reduction.run = TRUE, size = 1) {
  .cite_plot()
  scores <- .get_metabolism_scores(obj)
  if (length(pathway) > 1L) {
    warning("DimPlot.metabolism() plots one pathway; using the first.",
            call. = FALSE)
    pathway <- pathway[[1L]]
  }
  pathway <- .check_pathways(pathway, scores)

  type <- dimention.reduction.type
  if (tolower(type) %in% c("umap", "tsne")) type <- tolower(type)
  if (isTRUE(as.logical(dimention.reduction.run)) && type %in% c("umap", "tsne")) {
    obj <- .run_reduction(obj, type)
  }
  if (!type %in% names(obj@reductions)) {
    stop(sprintf("Reduction '%s' is not in the object. Available: %s.", type,
                 paste(names(obj@reductions), collapse = ", ")), call. = FALSE)
  }
  embeddings <- SeuratObject::Embeddings(obj, reduction = type)
  cells <- intersect(rownames(embeddings), colnames(scores))
  axis_names <- switch(type, umap = paste("UMAP", 1:2), tsne = paste("tSNE", 1:2),
                       colnames(embeddings)[1:2])

  plot_data <- data.frame(
    dimension_1 = embeddings[cells, 1L],
    dimension_2 = embeddings[cells, 2L],
    metabolism_score = unlist(scores[pathway, cells], use.names = FALSE),
    row.names = cells
  )
  ggplot(plot_data, aes(x = .data$dimension_1, y = .data$dimension_2,
                        color = .data$metabolism_score)) +
    geom_point(size = size) +
    scale_color_gradientn(colours = .metabolism_palette()) +
    labs(x = axis_names[[1L]], y = axis_names[[2L]], color = pathway) +
    theme(aspect.ratio = 1, panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.background = element_blank(),
          axis.line = element_line(colour = "black"))
}

#' @rdname plot.metabolism
#' @export DotPlot.metabolism
DotPlot.metabolism <- function(obj, pathway, phenotype, norm = "y") {
  norm <- .match_choice(norm, c("x", "y", "na"), "norm")
  .cite_plot()
  long <- .scores_by_group(obj, pathway, phenotype)

  medians <- stats::aggregate(score ~ group + pathway, data = long,
                              FUN = stats::median)
  if (norm != "na") {
    by <- if (norm == "y") medians$pathway else medians$group
    medians$score <- stats::ave(medians$score, as.character(by), FUN = .range01)
  }

  ggplot(medians, aes(x = .data$group, y = .data$pathway,
                      color = .data$score, size = .data$score)) +
    geom_point() +
    scale_color_gradientn(colours = .metabolism_palette()) +
    labs(x = phenotype, y = "Metabolic Pathway", color = "Value", size = "Value") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid.minor = element_blank(), panel.grid.major = element_blank())
}

#' @rdname plot.metabolism
#' @export BoxPlot.metabolism
BoxPlot.metabolism <- function(obj, pathway, phenotype, ncol = 1) {
  .cite_plot()
  long <- .scores_by_group(obj, pathway, phenotype)

  ggplot(long, aes(x = .data$group, y = .data$score, fill = .data$group)) +
    geom_boxplot(outlier.shape = NA) +
    facet_wrap(~pathway, ncol = ncol, scales = "free") +
    labs(x = phenotype, y = "Metabolic Pathway", fill = phenotype) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid.minor = element_blank(), panel.grid.major = element_blank())
}

.cite_plot <- function() {
  cat("\nPlease Cite: \nYingcheng Wu, Qiang Gao, et al. Cancer Discovery. 2021. \nhttps://pubmed.ncbi.nlm.nih.gov/34417225/   \n\n")
}

.metabolism_palette <- function() {
  wesanderson::wes_palette("Zissou1", 100, type = "continuous")
}

.run_reduction <- function(obj, type) {
  if (!"pca" %in% names(obj@reductions)) {
    stop("Running ", type, " needs a PCA in the object. Run Seurat::RunPCA() ",
         "first, or set dimention.reduction.run = FALSE to use an existing ",
         type, ".", call. = FALSE)
  }
  if (type %in% names(obj@reductions)) {
    message("Running ", type, " again for this plot. Set ",
            "dimention.reduction.run = FALSE to use the one in the object.")
  }
  dims <- seq_len(min(40L, ncol(SeuratObject::Embeddings(obj, "pca"))))
  if (type == "umap") {
    Seurat::RunUMAP(obj, reduction = "pca", dims = dims)
  } else {
    Seurat::RunTSNE(obj, reduction = "pca", dims = dims)
  }
}

.check_pathways <- function(pathway, scores) {
  found <- pathway %in% rownames(scores)
  if (!all(found)) {
    text <- paste0(
      "No score for: ", paste(sprintf("\"%s\"", pathway[!found]), collapse = ", "),
      ". The name may be misspelled, or too few of its genes are in the data. ",
      "See rownames(obj@assays$METABOLISM$score) for the available pathways."
    )
    if (!any(found)) stop(text, call. = FALSE)
    warning(text, call. = FALSE)
  }
  pathway[found]
}

.phenotype_values <- function(obj, phenotype) {
  metadata <- obj@meta.data
  if (phenotype %in% colnames(metadata)) {
    values <- metadata[[phenotype]]
  } else if (identical(phenotype, "ident")) {
    values <- SeuratObject::Idents(obj)
  } else {
    stop(sprintf("Metadata column '%s' was not found. Available: ident, %s.",
                 phenotype, paste(colnames(metadata), collapse = ", ")),
         call. = FALSE)
  }
  if (is.factor(values)) {
    values <- droplevels(values)
  } else {
    values <- as.character(values)
  }
  names(values) <- colnames(obj)
  values
}

# One row per cell and pathway, without cells that have no group.
.scores_by_group <- function(obj, pathway, phenotype) {
  scores <- .get_metabolism_scores(obj)
  pathway <- unique(.check_pathways(pathway, scores))
  groups <- .phenotype_values(obj, phenotype)[colnames(scores)]
  if (all(is.na(groups))) {
    stop(sprintf("Every value of '%s' is missing.", phenotype), call. = FALSE)
  }
  if (anyNA(groups)) {
    message(sprintf("Leaving out %d cells without a value for '%s'.",
                    sum(is.na(groups)), phenotype))
    scores <- scores[, !is.na(groups), drop = FALSE]
    groups <- groups[!is.na(groups)]
  }
  data.frame(
    group = rep(unname(groups), times = length(pathway)),
    pathway = rep(pathway, each = length(groups)),
    score = as.vector(t(as.matrix(scores[pathway, , drop = FALSE])))
  )
}

.range01 <- function(x) {
  span <- max(x) - min(x)
  # A single group, or the same median everywhere, has no range to scale.
  if (span == 0) return(rep(0.5, length(x)))
  (x - min(x)) / span
}
