gc()
rm(list = ls())

outdir <- "/home/hieunguyen/CRC1382/outdir"
PROJECT <- "PDL1"

message("Reading in input seurat object ...")
path.to.main.input <- "/home/hieunguyen/CRC1382/outdir/BrainMet_downstream_analysis/PDL1"
path.to.main.output <- file.path(outdir, PROJECT, "data_analysis")
path.to.03.output <- file.path(path.to.main.output, "03_output")

path.to.rmd <- "/home/hieunguyen/CRC1382/src_2025/BrainMet_downstream_analysis/PDL1_04_CellChat_on_integration_data_modified.Rmd"

path.to.save.html <- file.path(path.to.main.output, "html_output", "PDL1_04_output_modified")
dir.create(path.to.save.html, showWarnings = FALSE, recursive = TRUE)

# reduction.name <- "harmony_UMAP"
# cluster.name <- "harmony.cluster.0.5"

# reduction.name <- "cca_UMAP"
# cluster.name <- "cca.cluster.0.5"

# for (reduction.method in c("cca", "harmoy")){
#   reduction.name <- sprintf("%s_UMAP", reduction.method)
#   for (cluster.name in c("celltype", sprintf("%s.cluster.0.5", reduction.method))){
#     for (input.group in c("NCLSC", "GBM")){
#       path.to.s.obj <-  file.path(path.to.03.output, "integration", input.group, "s8_output", 
#                                   sprintf("integrated_%s.output.s8.rds", input.group))
#       if (file.exists(file.path(path.to.save.html, sprintf("PLD1_CellChat_Integration_%s_%s_%s.html", 
#                                                            input.group, reduction.name, cluster.name))) == FALSE){
#         rmarkdown::render(
#           input = path.to.rmd,
#           output_file = sprintf("PLD1_CellChat_Integration_%s_%s_%s.html", 
#                                 input.group, reduction.name, cluster.name),
#           output_dir = path.to.save.html,
#           params = list(
#             input.case = input.group,
#             reduction.name = reduction.name,
#             cluster.name = cluster.name,
#             path.to.s.obj = path.to.s.obj
#           ) 
#         )    
#       } else {
#         message("file is ready")
#       }
#     }
#   }
# }

reduction.method <- "cca"
cluster.name <- "celltype2"

reduction.name <- sprintf("%s_UMAP", reduction.method)

rerun <- TRUE
for (input.group in c("NCLSC", "GBM")){
  path.to.s.obj <-  file.path(path.to.03.output, "integration", input.group, "s8_output",
                              sprintf("integrated_%s.output.s8.20260723.rds", input.group))
  if (file.exists(file.path(path.to.save.html, sprintf("PLD1_CellChat_Integration_%s_%s_%s.html",
                                                       input.group, reduction.name, cluster.name))) == FALSE | rerun == TRUE){
    rmarkdown::render(
      input = path.to.rmd,
      output_file = sprintf("PLD1_CellChat_Integration_%s_%s_%s.html",
                            input.group, reduction.name, cluster.name),
      output_dir = path.to.save.html,
      params = list(
        input.case = input.group,
        reduction.name = reduction.name,
        cluster.name = cluster.name,
        path.to.s.obj = path.to.s.obj
      )
    )
  } else {
    message("file is ready")
  }
}

