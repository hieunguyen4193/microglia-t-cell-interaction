gc()
rm(list = ls())

all.samples <- c(
  "GSE131907_NS_02",
  "GSE131907_NS_07",
  "GSE131907_NS_13",
  "GSE131907_NS_19",
  "GSE182109_GSM5518596",
  "GSE182109_GSM5518597"
)

to.run.samples <- all.samples

outdir <- "/home/hieunguyen/CRC1382/outdir"
PROJECT <- "PDL1"

message("Reading in input seurat object ...")
path.to.main.input <- "/home/hieunguyen/CRC1382/outdir/BrainMet_downstream_analysis/PDL1"
path.to.main.output <- file.path(outdir, PROJECT, "data_analysis")
path.to.01.output <- file.path(path.to.main.output, "01_output")
path.to.rmd <- "/home/hieunguyen/CRC1382/src_2025/BrainMet_downstream_analysis/PDL1_CellChat.Rmd"

path.to.save.html <- file.path(path.to.main.output, "html_output", "PDL1_02_output")
dir.create(path.to.save.html, showWarnings = FALSE, recursive = TRUE)

cluster.name <- "celltype"
# cluster.name <- "seurat_clusters"
rerun <- TRUE

for (sample.id in to.run.samples){
  if (file.exists(file.path(path.to.save.html, sprintf("PDL1_CellChat_%s_%s.html", sample.id, cluster.name))) == FALSE | rerun == TRUE){
    rmarkdown::render(
      input = path.to.rmd,
      output_file = sprintf("PDL1_CellChat_%s_%s.html", sample.id, cluster.name),
      output_dir = path.to.save.html,
      params = list(sample.id = sample.id,
                    cluster.name = cluster.name) 
    )    
  } else {
    message("file is ready")
  }
}

