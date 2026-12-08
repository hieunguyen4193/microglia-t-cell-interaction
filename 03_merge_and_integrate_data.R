gc()
rm(list = ls())

path.to.pipeline.src <- "/home/hieunguyen/CRC1382/src_2023/src_pipeline/scRNA_GEX_pipeline_SeuratV5"
path2src <- file.path(path.to.pipeline.src, "processes_src")
source(file.path(path2src, "import_libraries.R"))
source(file.path(path2src, "helper_functions.R"))

outdir <- "/home/hieunguyen/CRC1382/outdir"
PROJECT <- "PDL1"

message("Reading in input seurat object ...")
path.to.main.input <- "/home/hieunguyen/CRC1382/outdir/BrainMet_downstream_analysis/PDL1"
path.to.main.output <- file.path(outdir, PROJECT, "data_analysis")
path.to.01.output <- file.path(path.to.main.output, "01_output")
path.to.03.output <- file.path(path.to.main.output, "03_output")
dir.create(path.to.03.output, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(path.to.03.output, "integration"), showWarnings = FALSE, recursive = TRUE)

all.rds <- Sys.glob(file.path(path.to.01.output, "*/*.addCelltype.rds"))

names(all.rds) <- basename(all.rds) %>% str_replace(".addCelltype.rds", "")

groups <- list(
  NCLSC = c("GSE131907_NS_02", "GSE131907_NS_07", "GSE131907_NS_13", "GSE131907_NS_19"),
  GBM = c("GSE182109_GSM5518596", "GSE182109_GSM5518597")
)

all.s.obj <- list()
# input.group <- "NCLSC"
input.group <- "GBM"

for (sample.id in groups[[input.group]]){
  message(sprintf("reading in sample %s", sample.id))
  all.s.obj[[sample.id]] <- readRDS(all.rds[[sample.id]])
}

library(Seurat)

# ***** MERGE THE DATA *****
# CONFIGURATIONS
pca_reduction_name <- "SCT_PCA"
umap_reduction_name <- "SCT_UMAP"

num.PCA <- 25
num.PC.used.in.UMAP <- 25
num.PC.used.in.Clustering <- 25
regressOut_mode <- NULL
features_to_regressOut <- NULL
use.sctransform <- TRUE
vars.to.regress <- c("percent.mt")
cluster.resolution <- 0.5
my_random_seed <- 42

s.obj <- merge(all.s.obj[[1]], all.s.obj[2:length(all.s.obj)])

s.obj <- SCTransform(s.obj, vars.to.regress = vars.to.regress, verbose = FALSE)
s.obj <- RunPCA(s.obj,
                npcs = num.PCA,
                verbose = FALSE,
                reduction.name = pca_reduction_name,
                features = row.names(s.obj) # use all genes, not only HVG.
)
s.obj <- RunUMAP(s.obj,
                 reduction = pca_reduction_name,
                 dims = 1:num.PC.used.in.UMAP,
                 reduction.name=umap_reduction_name,
                 seed.use = my_random_seed,
                 umap.method = "uwot")
s.obj <- FindNeighbors(s.obj, reduction = pca_reduction_name, dims = 1:num.PC.used.in.Clustering)
s.obj <- FindClusters(s.obj, resolution = cluster.resolution, random.seed = 0)

# ***** INTEGRATE THE DATA *****
if (file.exists(file.path(path.to.03.output,
                          "integration",
                          input.group, "s8_output",
                          sprintf("integrated_%s.output.s8.rds", input.group))) == FALSE){
  scrna_pipeline_src <- "/home/hieunguyen/CRC1382/src_2023/src_pipeline/scRNA_GEX_pipeline_SeuratV5"
  source(file.path(scrna_pipeline_src, "processes_src", "s8_integration_and_clustering_SeuratV5.R"))
  # s.obj <- readRDS(file.path(path.to.03.output, sprintf("Dataset_%s.preprocessed.rds", input.group)))
  message(sprintf("Running integration for input case %s", input.group))
  DefaultAssay(s.obj) <- "RNA"
  dir.create(file.path(path.to.03.output, "integration", input.group), showWarnings = FALSE, recursive = TRUE)

  s.obj <- JoinLayers(s.obj)
  s.obj.integrated <- s8.integration.and.clustering_V5(s.obj = s.obj,
                                                       save.RDS.s8 = TRUE,
                                                       path.to.output = file.path(path.to.03.output, "integration", input.group),
                                                       use.sctransform = TRUE,
                                                       num.PCA = num.PCA,
                                                       num.PC.used.in.UMAP = num.PC.used.in.UMAP,
                                                       num.PC.used.in.Clustering = num.PC.used.in.Clustering,
                                                       cluster.resolution = cluster.resolution,
                                                       vars.to.regress = vars.to.regress,
                                                       PROJECT = sprintf("integrated_%s", input.group))

  rm(s.obj)
  rm(s.obj.integrated)
} else {
  print(sprintf("file exists %s",
                file.path(path.to.03.output,
                          "integration",
                          input.group, "s8_output",
                          sprintf("integrated_%s.output.s8.rds", input.group))))
}
