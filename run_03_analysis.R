gc()
rm(list = ls())

outdir <- "/home/hieunguyen/CRC1382/outdir"
PROJECT <- "PDL1"

message("Reading in input seurat object ...")
path.to.main.input <- "/home/hieunguyen/CRC1382/outdir/BrainMet_downstream_analysis/PDL1"
path.to.main.output <- file.path(outdir, PROJECT, "data_analysis")
path.to.rmd <- "/home/hieunguyen/CRC1382/src_2025/BrainMet_downstream_analysis/PDL1_03_analysis_on_integrated_data.Rmd"

path.to.save.html <- file.path(path.to.main.output, "html_output", "PDL1_03_output")
dir.create(path.to.save.html, showWarnings = FALSE, recursive = TRUE)

# reduction.name <- "harmony_UMAP"
# cluster.name <- "harmony.cluster.0.5"

reduction.name <- "cca_UMAP"
# cluster.name <- "cca.cluster.0.5"
cluster.name <- "celltype2"

rerun <- TRUE
for (input.group in c("NCLSC", "GBM")){
  if (file.exists(file.path(path.to.save.html, sprintf("PLD1_Integration_%s_%s_%s.html", 
                                                       input.group, reduction.name, cluster.name))) == FALSE | rerun == TRUE){
    rmarkdown::render(
      input = path.to.rmd,
      output_file = sprintf("PLD1_Integration_%s_%s_%s.html", 
                            input.group, reduction.name, cluster.name),
      output_dir = path.to.save.html,
      params = list(
        input.case = input.group,
        reduction.name = reduction.name,
        cluster.name = cluster.name
        ) 
    )    
  } else {
    message("file is ready")
  }
}