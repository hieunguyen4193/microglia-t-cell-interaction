# Microglia–T-cell interaction: single-cell analysis of NSCLC and GBM

This repository holds R scripts that compare the tumour microenvironment of
**non-small-cell lung cancer (NSCLC)** and **glioblastoma (GBM)** using public
single-cell RNA-seq data. They look at three things:

- which cell types are present, and in what proportions
- expression of the T-cell markers CD4, CD8A and CD8B
- cell–cell communication, inferred with [CellChat](https://github.com/jinworks/CellChat)

In the code and on disk the project is called `PDL1`.

## Data

| Group key | Tumour | GEO series | Samples |
|-----------|--------|------------|---------|
| `NCLSC`   | NSCLC  | [GSE131907](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907) | `NS_02`, `NS_07`, `NS_13`, `NS_19` |
| `GBM`     | GBM    | [GSE182109](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE182109) | `GSM5518596`, `GSM5518597` |

- Sample IDs join the series and the sample, for example `GSE131907_NS_02`.
- The NSCLC key is spelled `NCLSC` throughout the code and in output folder
  names. Keep that spelling when you set parameters.
- The input is one Seurat v5 object per sample
  (`BrainMet_SeuratV5_<sample>.output.s8a.rds`). These objects were made by the
  in-house `scRNA_GEX_pipeline_SeuratV5` pipeline, which handles QC, DecontX
  ambient-RNA correction and clustering. That pipeline is not part of this
  repository.

## Workflow

```
per-sample Seurat objects (.s8a.rds)
        │
        ▼
[1] Per-sample QC, markers, cell-type annotation ──► <sample>.addCelltype.rds
        │
        ├──► [2] CellChat on each sample
        │
        ▼
[3] Merge and integrate the samples of each tumour type
        │                                       ──► integrated_<GROUP>.output.s8*.rds
        ├──► [3] Report on the integrated data
        ├──► [4] CellChat on the integrated data
        └──► [5] Cell-composition figures, GBM vs NSCLC
```

Steps 1–4 are R Markdown reports. A `run_0X_*.R` driver renders each one to
HTML, for every sample or group. Step 3 also has a plain R script that does the
integration, and step 5 is a plain R script.

| Step | Files | Parameters | Main output (in `<outdir>/PDL1/data_analysis/`) |
|------|-------|------------|---------------------------------------|
| 1. Preliminary analysis | `01_preliminary_analysis.Rmd`, `run_01_analysis.R` | `sample.id` | `01_output/<sample>/<sample>.addCelltype.rds` |
| 2. CellChat per sample | `02_CellChat.Rmd`, `run_02_cellchat.R` | `sample.id`, `cluster.name` | `02_output/<sample>/<cluster.name>/CellChat_object.<sample>.Filter10.rds` |
| 3a. Merge and integrate | `03_merge_and_integrate_data.R` | `input.group` (set in the script) | `03_output/integration/<GROUP>/s8_output/integrated_<GROUP>.output.s8.rds` |
| 3b. Integrated-data report | `03_analysis_on_integrated_data.Rmd`, `run_03_analysis.R` | `input.case`, `reduction.name`, `cluster.name` | HTML report |
| 4. CellChat on integrated data | `04_CellChat_on_integration_data_modified.Rmd`, `run_04_analysis.R` | `input.case`, `reduction.name`, `cluster.name`, `path.to.s.obj` | `04_output_modified/<GROUP>/<reduction>_<cluster>/` |
| 5. Composition figures | `plot_cell_compositions.R` | set in the script | `figures_composition/` |

### 1. Per-sample preliminary analysis
For each sample, the report shows:
- QC plots and the DecontX contamination estimate
- filtering thresholds and the UMAP
- marker genes for each cluster, as feature, dot and violin plots and full DE
  tables
- CD4 and CD8 expression

It then gives each cluster a `celltype` label, read from
`PDL1_cell_annotation.xlsx`.

### 2. CellChat on each sample
Runs CellChat with the full human CellChatDB on the `celltype` labels by
default. Only interactions between groups of at least 10 cells are kept. The
report shows:
- tables of interaction counts and weights
- aggregated circle plots
- the signals each cell group sends and receives
- a signalling heatmap for each pathway

### 3. Merge, integrate and report
`03_merge_and_integrate_data.R` merges the annotated samples of one group with
these settings: SCTransform regressing `percent.mt`, 25 PCs, clustering
resolution 0.5 and seed 42. It then integrates them with the pipeline's
`s8.integration.and.clustering_V5`, which produces both CCA and Harmony
embeddings. The report on the integrated data uses `cca_UMAP` and `celltype2`
by default. It shows UMAPs of all cells and split by sample, cluster markers,
cell counts per cluster and sample, and CD4/CD8 expression.

### 4. CellChat on the integrated data
This step runs the same analysis as step 2, and also makes figures for
publication:
- circle plots with readable labels: long names wrap, labels do not overlap,
  and text faces outward
- every plot saved as a vector PDF and a 600 dpi PNG

### 5. Cell-composition figures
`plot_cell_compositions.R` reads both integrated objects. It writes four
figures as PDF and PNG:

- **A**: stacked bars of cell-type proportions, GBM vs NSCLC
- **B**: the same stacked bars for each sample
- **C**: grouped bars showing the mean ± SEM, with one dot per sample. If both
  groups have at least 3 samples, it also runs a Wilcoxon test with BH
  correction and saves the results to `C_wilcoxon_BH.csv`.
- **D**: a lollipop plot of log2(NSCLC / GBM) proportion for each cell type

## Running the analysis

### Requirements
- R with Seurat v5, CellChat, tidyverse, readxl, rmarkdown and ggplot2
- the `scRNA_GEX_pipeline_SeuratV5` source code, which step 3a uses
- the preprocessed per-sample Seurat objects and `PDL1_cell_annotation.xlsx`

### Paths
The scripts use absolute paths on the analysis server. Before you run anything,
check these variables at the top of each script:

| Variable | Meaning |
|----------|---------|
| `outdir` | Root of all outputs. Results go to `<outdir>/PDL1/data_analysis/`. |
| `path.to.main.input` | Folder that holds the per-sample input objects |
| `path.to.main.src` | Folder that holds `PDL1_cell_annotation.xlsx` |
| `path.to.rmd` (in each driver) | The `.Rmd` file to render |
| `path.to.pipeline.src` | Location of `scRNA_GEX_pipeline_SeuratV5` |

The drivers still point `path.to.rmd` at the older copies in
`src_2025/BrainMet_downstream_analysis/`, which have the `PDL1_` file names. To
render the reports in this repository, point `path.to.rmd` at the files here.

### Order of steps

```r
source("run_01_analysis.R")             # 1: every sample
source("run_02_cellchat.R")             # 2: CellChat on each sample
source("03_merge_and_integrate_data.R") # 3a: run with input.group <- "NCLSC",
                                        #     then again with input.group <- "GBM"
source("run_03_analysis.R")             # 3b: reports for both groups
source("run_04_analysis.R")             # 4: CellChat for both groups
source("plot_cell_compositions.R")      # 5: composition figures
```

Each driver skips any report whose HTML file already exists, unless
`rerun <- TRUE`. The HTML reports are written to
`<outdir>/PDL1/data_analysis/html_output/PDL1_0X_output*/`.

To render a single report:

```r
rmarkdown::render("01_preliminary_analysis.Rmd",
                  params = list(sample.id = "GSE131907_NS_02"))
```

### Things to know before running
- **`input.group` must be changed by hand.** In
  `03_merge_and_integrate_data.R` it is hard-coded (currently `"GBM"`). Edit it
  and run the script once for each group.
- **Steps 4 and 5 read a dated copy of the integrated object.** Step 3a writes
  `integrated_<GROUP>.output.s8.rds`, but `run_04_analysis.R` and
  `plot_cell_compositions.R` read `integrated_<GROUP>.output.s8.20260723.rds`.
- **No script here creates `celltype2`.** Steps 3b, 4 and 5 group cells by a
  `celltype2` column. It must already exist in the integrated objects.

## Contact

trnguyen@ukaachen.de
