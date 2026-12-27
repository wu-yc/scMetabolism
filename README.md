# scMetabolism
🤖 We're still cooking — Stay tuned! 🤖

⭐ Give us a star if you like it! ⭐


`scMetabolism` is a R package for quantifying metabolism activity at the single-cell resolution
![Screenshot](https://github.com/wu-yc/scMetabolism/raw/main/logo.jpg)

## Install

`AUCell` comes from Bioconductor and `VISION` comes from GitHub:

    install.packages(c("BiocManager", "remotes"))
    BiocManager::install("AUCell")
    remotes::install_github("YosefLab/VISION@v3.0.2")
    remotes::install_github("wu-yc/scMetabolism")

The methods `ssGSEA` and `GSVA` also need the `GSVA` package:

    BiocManager::install("GSVA")

On Linux, `GSVA` also needs the ImageMagick library, on Ubuntu `sudo apt-get install libmagick++-dev`.

See [NEWS.md](NEWS.md) for what changed in each version.

### Tested versions

| | R | Seurat | SeuratObject | VISION | AUCell | GSVA |
|---|---|---|---|---|---|---|
| All methods, on Windows and macOS | 4.6.2 | 6.0.1 | 5.4.0 | 3.0.2 | 1.34.0 | 2.6.15 |
| All methods, on Linux | 4.6.2 | 6.0.1 | 5.4.0 | 3.0.2 | 1.34.0 | 3.0.14 |
| All methods, on Linux | 4.5.3 | 5.5.1 | 5.4.0 | 3.0.2 | 1.32.0 | 2.4.9 |
| `VISION` and plots only, on Linux | 4.3.3 | 4.4.0 | 4.1.4 | 3.0.2 | | |

## Quick Start
`scMetabolism` generally supports the quantification and visualization of metabolism at the single-cell resolution. 

`scMetabolism` currently supports human scRNA-seq data.


### 1. Load packages and demo data
The demo data is the dataset of Peripheral Blood Mononuclear Cells (PBMC) from 10X Genomics open access dataset (~2,700 single cells, also used by Seurat tutorial). The demo Seurat object can be downloaded from [here](https://figshare.com/articles/dataset/scMetabolism_-_pbmc_demo_rda/13670038).


    load(file = "pbmc_demo.rda")
    
    library(scMetabolism)

If the object was made with an older version of Seurat, run `countexp.Seurat <- SeuratObject::UpdateSeuratObject(countexp.Seurat)` first.


### 2. Quantify single-cell metabolism with Seurat (Recommended)
    countexp.Seurat<-sc.metabolism.Seurat(obj = countexp.Seurat, method = "AUCell", imputation = F, ncores = 2, metabolism.type = "KEGG")

`obj` is a Seurat object containing the UMI count matrix. 

`method` supports `VISION`, `AUCell`, `ssGSEA`, and `GSVA`. `VISION` is the default method. Upper and lower case are treated alike.

`imputation` allows users to choose whether to impute their data with ALRA before metabolism scoring. It needs at least 100 cells.

`ncores` is the number of cores. It is used by `VISION`, `ssGSEA` and `GSVA`.

`metabolism.type` supports `KEGG` and `REACTOME`, where KEGG contains 85 metabolism pathways and REACTOME contains 82 metabolism pathways.

To extract the metabolism score, just run `metabolism.matrix <- countexp.Seurat@assays$METABOLISM$score`, where `metabolism.matrix` is the matrix.

The columns of the matrix are the cell names of the Seurat object. Pathways with too few genes in the data have no score.

`AUCell` ranks genes with equal counts in random order, so its scores vary between runs, most of all in cells with few detected genes. The imputation is also random. Run `set.seed(1)` first to get the same scores again.

For large datasets use `VISION`, which is the fastest, or `AUCell`. `GSVA` and the imputation need a dense matrix and are only practical for small datasets.

### 3. Visualize 
#### Dimplot

    DimPlot.metabolism(obj = countexp.Seurat, pathway = "Glycolysis / Gluconeogenesis", dimention.reduction.type = "umap", dimention.reduction.run = F, size = 1)

`obj` is the Seurat object returned by `sc.metabolism.Seurat`. 

`pathway` is the pathway of interest to visualize. 

`dimention.reduction.type` supports `umap`, `tsne` and the name of any other reduction in the object.

`dimention.reduction.run` allows users to choose whether to re-run the dimension reduction. The default is `TRUE`; use `F` to keep the UMAP or t-SNE that is already in the object.

`size` is the dot size in the plot.

This function returns a ggplot object, which can be DIY by users.

![Screenshot](https://github.com/wu-yc/scMetabolism/raw/main/scmetab_dim.png)

#### Dot plot

    input.pathway<-c("Glycolysis / Gluconeogenesis", "Oxidative phosphorylation", "Citrate cycle (TCA cycle)")
    DotPlot.metabolism(obj = countexp.Seurat, pathway = input.pathway, phenotype = "ident", norm = "y")

`obj` is a Seurat object containing the UMI count matrix. 

`pathway` is the pathway of interest to visualize. 

`phenotype` is a column of the metadata in the Seurat object, or `ident` for its active identities.

`norm` refers to scale the value according to row or column. Users can choose "x", "y", and "na".

This function returns a ggplot object, which can be DIY by users.

![Screenshot](https://github.com/wu-yc/scMetabolism/raw/main/scmetab_dot.png)

#### Box plot

    BoxPlot.metabolism(obj = countexp.Seurat, pathway = input.pathway, phenotype = "ident", ncol = 1)

`obj` is a Seurat object containing the UMI count matrix. 

`pathway` is the pathway of interest to visualize. 

`phenotype` is a column of the metadata in the Seurat object, or `ident` for its active identities.

`ncol` refers to the column number per row.

This function returns a ggplot object, which can be DIY by users.

![Screenshot](https://github.com/wu-yc/scMetabolism/raw/main/scmetab_box.png)

### 4. Quantify single-cell metabolism WITHOUT Seurat (Not recommended)
scMetabolism also supports quantifying metabolism independent of Seurat. 

    metabolism.matrix<-sc.metabolism(countexp = countexp, method = "AUCell", imputation = F, ncores = 2, metabolism.type = "KEGG")

`countexp` is the UMI count matrix (col is cell ID, row is gene name), as a data frame, a matrix or a sparse matrix. 

`method` supports `VISION`, `AUCell`, `ssGSEA`, and `GSVA`. `VISION` is the default method. Upper and lower case are treated alike.

`imputation` allows users to choose whether to impute their data with ALRA before metabolism scoring. It needs at least 100 cells.

`ncores` is the number of cores. It is used by `VISION`, `ssGSEA` and `GSVA`.

`metabolism.type` supports `KEGG` and `REACTOME`, where KEGG contains 85 metabolism pathways and REACTOME contains 82 metabolism pathways.

## Citations
**_scMetabolism_**

- Yingcheng Wu, Shuaixi Yang, Jiaqiang Ma, Zechuan Chen, Guohe Song, Dongning Rao, Yifei Cheng, Siyuan Huang, Yifei Liu, Shan Jiang, Jinxia Liu, Xiaowu Huang, Xiaoying Wang, Shuangjian Qiu, Jianmin Xu, Ruibin Xi, Fan Bai, Jian Zhou, Jia Fan, Xiaoming Zhang, and Qiang Gao. Spatiotemporal Immune Landscape of Colorectal Cancer Liver Metastasis at Single-Cell Level. Cancer Discovery. 2021.

**_Genesets and algorithms_**
1. DeTomaso D, et al. Nat Commun. 2019 Sep 26;10(1):4376.
2. Aibar S, et al. Nat Methods. 2017 Nov;14(11):1083-1086.
3. Xiao Z, et al. Nat Commun. 2019 Aug 21;10(1):3763.
4. Hänzelmann S, et al. BMC Bioinformatics. 2013 Jan 16;14:7.
5. George C. Linderman, et al. bioRxiv 2019.

## License

`scMetabolism` is distributed under the [GPL-3](LICENSE) license. The imputation code in `R/alra.R` comes from [ALRA](https://github.com/KlugerLab/ALRA) by George C. Linderman, Jun Zhao and Yuval Kluger, under the MIT license.

## Contact

Qiang Gao, MD, PhD

Department of Liver Surgery and Transplantation, Liver Cancer Institute, Zhongshan Hospital, Fudan University, Shanghai, China

gaoqiang@fudan.edu.cn


Any technical question please contact Yingcheng Wu (yingchengwu21@m.fudan.edu.cn).

Copyright (C) 2020-2023 Gao Lab @ Fudan University.

## Star History

[![Star History Chart](https://api.star-history.com/svg?repos=wu-yc/scMetabolism&type=date&legend=top-left)](https://www.star-history.com/#wu-yc/scMetabolism&type=date&legend=top-left)
