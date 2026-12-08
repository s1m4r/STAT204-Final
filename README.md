## Overview
This project analyzes the RNA bulk sequences of human embroyos with data from public datasets against the Shariati Lab's own data. The goal of this project is to verify the validity of the Shariati Lab's data through statistical analysis, namely PCA plots. To craete the plots locally, run the main file `plot_PCA.R` to generate them to `PCA_outputs`. Run `Final_Report.qmd` to generate the final report, including the plots. 

## Datasets

- **Publicly Available**
  - Jang
  - Soncin
  - Zhao
- **Provided by Lab**
  - Shariati


## Setup & Installation

This repository uses **Git LFS** (Large File Storage) to store large Seurat `.rds` datasets. 

### 1. Install Git LFS (Required before cloning)
If you do not already have Git LFS installed, install and initialize it once on your system:

  ```bash
  brew install git-lfs
  git lfs install
  ```

### 2. Clone the Repository
Once Git LFS is enabled, clone the repository normally

> **Note:** If you cloned the repository *before* installing Git LFS, or if you encounter `Error in readRDS(): unknown input format`, run `git lfs pull` inside the repository folder to fetch the actual `.rds` files.


### Installing Packages: BiocManager
Some packages require BiocManager to install, use this command to install every required package before running the file. 

```r
install.packages("BiocManager")

BiocManager::install(c(
  "DESeq2",
  "limma",
  "Seurat",
  "ggplot2",
  "ggrepel",
  "ggforce",
  "dplyr",
  "readr",
  "matrixStats"
), update = FALSE, ask = FALSE)
```

