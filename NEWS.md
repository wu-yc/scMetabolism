# scMetabolism 0.3.0

Function names, arguments and the place where scores are stored
(`obj@assays$METABOLISM$score`) are unchanged. Without imputation, `VISION` and
`AUCell` give the same scores as 0.2.2 for every pathway that 0.2.2 scored.

## Results that change

* `imputation = TRUE` now gives ALRA what it expects: log-normalized values with
  cells in rows. Earlier versions passed raw counts with genes in rows, and
  stopped with an error on R 4.2 and newer. Scores computed with
  `imputation = TRUE` on older versions of R will differ from the new ones.
* Three entries of the KEGG gene sets were descriptions, not gene symbols, and
  are removed. No score changes, but a pathway can now pass AUCell's limit of 20%
  detected genes where it did not before.
* `VISION` returns one score per cell in datasets of more than 100,000 cells
  instead of one per pool of cells.

## Bug fixes

* Cell names such as `AAACCTGAGAAACCAT-1` are kept. Before, the `-` became a `.`
  and Seurat v5 stopped with "Cannot add new cells with [[<-".
* `ssGSEA` and `GSVA` work with GSVA 1.50 and newer, which changed its interface.
* `method` and `metabolism.type` ignore case, so `"ssgsea"` and `"gsva"` work as
  documented. Unknown values give a clear error instead of "object
  'signature_exp' not found".
* `VISION` computes only the signature scores. It is much faster and no longer
  fails in the projection, clustering and differential test steps. It also works
  on Windows, where more than one core stopped it.
* Counts stay sparse with `VISION`, `AUCell` and `ssGSEA`, so large datasets no
  longer stop with "problem too large".
* Sparse matrices are accepted by `sc.metabolism()`.
* `phenotype = "ident"` uses the active identities of the Seurat object.
* `DimPlot.metabolism()` uses at most as many principal components as the object
  has, and says when it runs a reduction again. It also accepts other reductions
  by name.
* `DotPlot.metabolism()` and `BoxPlot.metabolism()` keep the order of a factor,
  and report pathways that have no score.
* The plot functions work without attaching ggplot2 or wesanderson first.
* Mouse symbols and Ensembl IDs are recognized and reported.

## Installation

* `data.table` and `GSEABase` are no longer needed. `GSVA` is only needed for the
  `ssGSEA` and `GSVA` methods and is no longer installed automatically.
* The gene set files moved from `data` to `extdata` in the installed package.
* Every exported function has a help page.

## License

* The package is licensed under GPL-3 throughout. The `LICENSE` file said BSD-3
  while `DESCRIPTION` said GPL-3.
* The bundled ALRA code carries the MIT license that its authors now use. It was
  marked as not for commercial use before.
