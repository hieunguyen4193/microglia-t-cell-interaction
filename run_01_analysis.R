gc()
rm(list = ls())

library(tidyverse)
library(dplyr)
all.samples <- c(
  "GSE131907_NS_02",
  "GSE131907_NS_07",
  "GSE131907_NS_13",
  "GSE131907_NS_19",
  "GSE182109_GSM5518596",
  "GSE182109_GSM5518597"
)

outdir <- "/home/hieunguyen/CRC1382/outdir"
PROJECT <- "PDL1"

message("Reading in input seurat object ...")
path.to.main.input <- "/home/hieunguyen/CRC1382/outdir/BrainMet_downstream_analysis/PDL1"
path.to.main.output <- file.path(outdir, PROJECT, "data_analysis")
path.to.01.output <- file.path(path.to.main.output, "01_output")
path.to.rmd <- "/home/hieunguyen/CRC1382/src_2025/BrainMet_downstream_analysis/PDL1_preliminary_analysis.Rmd"

path.to.save.html <- file.path(path.to.main.output, "html_output", "PDL1_01_output")
dir.create(path.to.save.html, showWarnings = FALSE, recursive = TRUE)

path.to.main.src <- "/home/hieunguyen/CRC1382/src_2025/BrainMet_downstream_analysis"
annotdf <- readxl::read_xlsx(file.path(path.to.main.src, "PDL1_cell_annotation.xlsx")) %>% rowwise() %>%
  mutate(SampleName = sprintf("%s_%s", dataset, sampleid))

rerun <- FALSE
# to.run.samples <- all.samples
to.run.samples <- unique(annotdf$SampleName)
for (sample.id in to.run.samples){
  if (file.exists(file.path(path.to.save.html, sprintf("PDL1_preliminary_analysis_%s.addCelltype.html", sample.id))) == FALSE | rerun == TRUE){
    rmarkdown::render(
      input = path.to.rmd,
      output_file = sprintf("PDL1_preliminary_analysis_%s.addCelltype.html", sample.id),
      output_dir = path.to.save.html,
      params = list(sample.id = sample.id) 
    )    
  } else {
    message("file is ready")
  }
}
