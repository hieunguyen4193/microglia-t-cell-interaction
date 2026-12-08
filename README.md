# PDL1 single-cell data analysis

Downstream analysis of public single-cell RNA-seq data, comparing the tumour
microenvironment of **non-small-cell lung cancer (NSCLC)** and **glioblastoma
(GBM)**. The focus is on cell composition, T-cell markers (CD4, CD8A, CD8B) and
cell–cell communication inferred with [CellChat](https://github.com/jinworks/CellChat).

The analysis runs in four steps plus one figure script. Each step is an R
Markdown report, rendered to HTML by a small `PDL1_run_0X_*.R` driver script.

## Datasets

| Group key | Tumour | GEO series | Samples |
|-----------|--------|------------|---------|
| `NCLSC`   | NSCLC  | GSE131907  | `NS_02`, `NS_07`, `NS_13`, `NS_19` |
| `GBM`     | GBM    | GSE182109  | `GSM5518596`, `GSM5518597` |

Sample IDs in the code have the form `<GEO series>_<sample>`, for example
`GSE131907_NS_02`. The NSCLC group key is spelled `NCLSC` in the code and in
the output folder names.

The inputs are per-sample Seurat v5 objects (`BrainMet_SeuratV5_<sample>.output.s8a.rds`)
that were already preprocessed by the in-house `scRNA_GEX_pipeline_SeuratV5`
pipeline (QC, DecontX ambient-RNA correction, clustering).

## Workflow

```
per-sample Seurat objects (.s8a.rds)
        │
        ▼
[01] Per-sample QC, markers and cell-type annotation  ──►  <sample>.addCelltype.rds
        │
        ├──► [02] CellChat on each sample
        │
        ▼
[03] Merge and integrate samples per tumour type (CCA / Harmony)
        │       ──►  integrated_<GROUP>.output.s8.<date>.rds
        ├──► [03] Report on the integrated data
        ├──► [04] CellChat on the integrated data
        └──► Cell-composition figures (GBM vs NSCLC)
```

### Step 1: per-sample preliminary analysis
- **Report:** `PDL1_01_preliminary_analysis.Rmd` (parameter: `sample.id`)
- **Driver:** `PDL1_run_01_analysis.R`, which loops over all samples
- **What it does:**
  - QC plots and ambient-RNA contamination (DecontX)
  - filtering thresholds and UMAP
  - cluster marker genes (feature, dot and violin plots, full DE tables)
  - CD4/CD8 expression
  - adds a `celltype` label to each cluster from `PDL1_cell_annotation.xlsx`
- **Output:** `01_output/<sample>/<sample>.addCelltype.rds`, `DE_cluster_marker_genes.rds`

### Step 2: CellChat on each sample
- **Report:** `PDL1_02_CellChat.Rmd` (parameters: `sample.id`, `cluster.name`)
- **Driver:** `PDL1_run_02_cellchat.R` (default `cluster.name = "celltype"`)
- **What it does:** runs CellChat with the full human CellChatDB and keeps only
  interactions between groups of at least 10 cells. The report shows:
  - interaction count and weight tables
  - aggregated circle plots
  - signals sent and received by each cell group
  - signalling heatmaps for each pathway
- **Output:** `02_output/<sample>/<cluster.name>/CellChat_object.<sample>.Filter10.rds`

### Step 3: merge, integrate and analyse
- **Script:** `PDL1_03_merge_and_integrate_data.R`
  - Merges the annotated samples of one group: SCTransform regressing
    `percent.mt`, 25 PCs, clustering resolution 0.5, seed 42.
  - Integrates them with the pipeline's `s8.integration.and.clustering_V5`.
  - Set `input.group` (`"NCLSC"` or `"GBM"`) at the top and run once per group.
- **Report:** `PDL1_03_analysis_on_integrated_data.Rmd`
  (parameters: `input.case`, `reduction.name`, `cluster.name`)
- **Driver:** `PDL1_run_03_analysis.R` (defaults `cca_UMAP` and `celltype2`, run for both groups)
- **What it does:** UMAPs (all cells and split by sample), cluster markers, cell
  counts per cluster and sample, and CD4/CD8 expression.

### Step 4: CellChat on the integrated data
- **Report:** `PDL1_04_CellChat_on_integration_data_modified.Rmd`
  (parameters: `input.case`, `reduction.name`, `cluster.name`, `path.to.s.obj`)
- **Driver:** `PDL1_run_04_analysis.R` (CCA, `celltype2`, both groups)
- **What it does:** the same CellChat analysis as step 2, plus figures ready for
  publication:
  - circle plots with readable labels: long names wrap, labels do not overlap,
    and text is aligned outward from the circle
  - vector PDF and 600 dpi PNG files for every plot
- **Output:** `04_output_modified/<GROUP>/<reduction>_<cluster>/`

### Cell-composition figures
- **Script:** `PDL1_plot_cell_compositions.R`. It reads both integrated
  objects and writes four figures to `figures_composition/` as PDF and PNG:
  - **A**: stacked bars of cell-type proportions, GBM vs NSCLC
  - **B**: stacked bars for each sample
  - **C**: grouped bars (mean ± SEM, with one dot per sample). When both groups
    have at least 3 samples, it adds a Wilcoxon test with BH correction and
    saves the results as `C_wilcoxon_BH.csv`.
  - **D**: lollipop plot of log2(NSCLC / GBM) proportion for each cell type

## How to run the data analysis pipeline

Run the steps in order from R:

```r
source("PDL1_run_01_analysis.R")            # step 1: all samples
source("PDL1_run_02_cellchat.R")            # step 2: CellChat per sample
# step 3a: set input.group <- "NCLSC", run; then set "GBM", run again
source("PDL1_03_merge_and_integrate_data.R")
source("PDL1_run_03_analysis.R")            # step 3b: integrated-data reports
source("PDL1_run_04_analysis.R")            # step 4: CellChat on integrated data
source("PDL1_plot_cell_compositions.R")     # composition figures
```

Each driver skips reports whose HTML already exists unless `rerun <- TRUE`.
The HTML reports are written to `<outdir>/PDL1/data_analysis/html_output/PDL1_0X_output*/`.

To render a single report on its own:

```r
rmarkdown::render("PDL1_01_preliminary_analysis.Rmd",
                  params = list(sample.id = "GSE131907_NS_02"))
```


## Files

| File | Purpose |
|------|---------|
| `PDL1_01_preliminary_analysis.Rmd` | Per-sample QC, markers and cell-type annotation |
| `PDL1_02_CellChat.Rmd` | CellChat on each sample |
| `PDL1_03_merge_and_integrate_data.R` | Merge and integrate samples of one tumour group |
| `PDL1_03_analysis_on_integrated_data.Rmd` | Report on the integrated data |
| `PDL1_04_CellChat_on_integration_data_modified.Rmd` | CellChat on the integrated data, with figures for publication |
| `PDL1_plot_cell_compositions.R` | Cell-composition figures, GBM vs NSCLC |
| `PDL1_run_0{1..4}_*.R` | Driver scripts that render the reports |

Author: trnguyen@ukaachen.de
