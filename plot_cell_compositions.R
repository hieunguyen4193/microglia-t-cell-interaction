gc()
rm(list = ls())

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)

outdir <- "/home/hieunguyen/CRC1382/outdir"
PROJECT <- "PDL1"

message("Reading in input seurat object ...")
path.to.main.input <- "/home/hieunguyen/CRC1382/outdir/BrainMet_downstream_analysis/PDL1"
path.to.main.output <- file.path(outdir, PROJECT, "data_analysis")
path.to.03.output <- file.path(path.to.main.output, "03_output")

reduction.method <- "cca"
cluster.name <- "celltype2"

reduction.name <- sprintf("%s_UMAP", reduction.method)
gbm.s.obj <- readRDS(file.path(path.to.03.output, "integration/GBM/s8_output", "integrated_GBM.output.s8.20260723.rds"))
nsclc.s.obj <- readRDS(file.path(path.to.03.output, "integration/NCLSC/s8_output", "integrated_NCLSC.output.s8.20260723.rds"))

sample.col <- "name"   # per-patient / per-sample column in meta.data -> CHANGE if needed
min.label  <- 0.03           # only print % labels for segments >= 3 %
fig.dir    <- file.path(path.to.main.output, "figures_composition")
dir.create(fig.dir, recursive = TRUE, showWarnings = FALSE)

get_meta <- function(obj, dataset) {
  md <- obj@meta.data
  data.frame(
    dataset  = dataset,
    sample   = if (sample.col %in% colnames(md)) as.character(md[[sample.col]]) else dataset,
    celltype = as.character(md[[cluster.name]]),
    stringsAsFactors = FALSE
  )
}

meta <- bind_rows(get_meta(gbm.s.obj, "GBM"),
                  get_meta(nsclc.s.obj, "NSCLC")) %>%
  filter(!is.na(celltype)) %>%
  mutate(dataset = factor(dataset, levels = c("GBM", "NSCLC")))

# print(setdiff(unique(meta$celltype[meta$dataset == "GBM"]),
#               unique(meta$celltype[meta$dataset == "NSCLC"])))

prop.dataset <- meta %>%
  count(dataset, celltype) %>%
  complete(dataset, celltype, fill = list(n = 0)) %>%
  group_by(dataset) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

ct.order <- prop.dataset %>%
  group_by(celltype) %>% summarise(m = mean(prop), .groups = "drop") %>%
  arrange(desc(m)) %>% pull(celltype)

n.cells <- meta %>% count(dataset, name = "N")
prop.dataset <- prop.dataset %>%
  left_join(n.cells, by = "dataset") %>%
  mutate(celltype = factor(celltype, levels = ct.order),
         xlab     = sprintf("%s\n(n = %s)", dataset, comma(N)))

# define colors and themes
base.pal <- c("#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F",
              "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC",
              "#1F77B4", "#AEC7E8", "#FFBB78", "#98DF8A", "#FF9896",
              "#C5B0D5", "#C49C94", "#F7B6D2", "#DBDB8D", "#9EDAE5")

if (length(ct.order) > length(base.pal)) warning("More cell types than colours: extend base.pal")
ct.cols <- setNames(rep_len(base.pal, length(ct.order)), ct.order)
ds.cols <- c(GBM = "#3B6FB6", NSCLC = "#D1495B")

theme_pub <- function(base_size = 8) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(axis.text        = element_text(colour = "black"),
          axis.line        = element_line(linewidth = 0.3),
          axis.ticks       = element_line(linewidth = 0.3),
          legend.key.size  = unit(3, "mm"),
          legend.title     = element_text(face = "bold"),
          strip.background = element_blank(),
          strip.text       = element_text(face = "bold"),
          plot.title       = element_text(face = "bold", hjust = 0))
}

save_plot <- function(p, name, w, h) {      # w, h in mm
  ggsave(file.path(fig.dir, paste0(name, ".pdf")), p, width = w, height = h, units = "mm")
  ggsave(file.path(fig.dir, paste0(name, ".png")), p, width = w, height = h, units = "mm",
         dpi = 600, bg = "white")
}

## ---- (A) 100 % stacked bar: GBM vs NSCLC --------------------------------------
p.stack <- ggplot(prop.dataset, aes(x = xlab, y = prop, fill = celltype)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.2) +
  geom_text(aes(label = ifelse(prop >= min.label, percent(prop, accuracy = 1), "")),
            position = position_stack(vjust = 0.5), size = 2.2) +
  scale_y_continuous(labels = percent, expand = c(0, 0)) +
  scale_fill_manual(values = ct.cols, name = "Cell type") +
  labs(x = NULL, y = "Proportion of cells") +
  theme_pub()
save_plot(p.stack, "A_composition_stacked_by_tumour", w = 85, h = 90)

## ---- (B) per-sample stacked bars (shows heterogeneity) -------------------------
prop.sample <- meta %>%
  count(dataset, sample, celltype) %>%
  complete(nesting(dataset, sample), celltype, fill = list(n = 0)) %>%
  group_by(dataset, sample) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>%
  mutate(celltype = factor(celltype, levels = ct.order))

p.sample <- ggplot(prop.sample, aes(x = sample, y = prop, fill = celltype)) +
  geom_col(width = 0.85, colour = "white", linewidth = 0.1) +
  facet_grid(~ dataset, scales = "free_x", space = "free_x") +
  scale_y_continuous(labels = percent, expand = c(0, 0)) +
  scale_fill_manual(values = ct.cols, name = "Cell type") +
  labs(x = NULL, y = "Proportion of cells") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot(p.sample, "B_composition_stacked_by_sample", w = 180, h = 90)

## ---- (C) grouped bars per cell type: mean +/- SEM, sample dots, Wilcoxon -------
summ <- prop.sample %>%
  group_by(dataset, celltype) %>%
  summarise(mean = mean(prop), se = sd(prop) / sqrt(n()), .groups = "drop")

n.per.group <- prop.sample %>% distinct(dataset, sample) %>% count(dataset) %>% pull(n)
do.stats    <- all(n.per.group >= 3)   # don't test with < 3 samples per group

p.dodge <- ggplot(summ, aes(x = celltype, y = mean, fill = dataset)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_errorbar(aes(ymin = pmax(mean - se, 0), ymax = mean + se),
                position = position_dodge(0.8), width = 0.25, linewidth = 0.3,
                na.rm = TRUE) +
  geom_point(data = prop.sample,
             aes(x = celltype, y = prop, colour = dataset),
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
             size = 0.6, alpha = 0.7, inherit.aes = FALSE) +
  scale_colour_manual(values = c(GBM = "black", NSCLC = "black"), guide = "none") +
  scale_fill_manual(values = ds.cols, name = NULL) +
  scale_y_continuous(labels = percent, expand = expansion(mult = c(0, 0.1))) +
  labs(x = NULL, y = "Proportion of cells (per sample)") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top")

if (do.stats) {
  stats <- prop.sample %>%
    group_by(celltype) %>%
    summarise(p    = wilcox.test(prop ~ dataset, exact = FALSE)$p.value,
              ymax = max(prop), .groups = "drop") %>%
    mutate(padj  = p.adjust(p, method = "BH"),
           label = case_when(padj < 0.001 ~ "***", padj < 0.01 ~ "**",
                             padj < 0.05 ~ "*", TRUE ~ "ns"))
  write.csv(stats, file.path(fig.dir, "C_wilcoxon_BH.csv"), row.names = FALSE)
  p.dodge <- p.dodge +
    geom_text(data = stats, aes(x = celltype, y = ymax * 1.06, label = label),
              inherit.aes = FALSE, size = 2.5)
}
save_plot(p.dodge, "C_celltype_proportion_grouped", w = 180, h = 80)

## ---- (D) log2 fold change of pooled proportions (NSCLC / GBM) ------------------
pc  <- 1e-3   # pseudocount so absent cell types don't give Inf
lfc <- prop.dataset %>%
  mutate(celltype = as.character(celltype)) %>%
  select(dataset, celltype, prop) %>%
  pivot_wider(names_from = dataset, values_from = prop) %>%
  mutate(log2FC   = log2((NSCLC + pc) / (GBM + pc)),
         dir      = ifelse(log2FC > 0, "Higher in NSCLC", "Higher in GBM"),
         celltype = reorder(celltype, log2FC))

p.lfc <- ggplot(lfc, aes(x = log2FC, y = celltype, colour = dir)) +
  geom_vline(xintercept = 0, linewidth = 0.3, linetype = "dashed", colour = "grey50") +
  geom_segment(aes(x = 0, xend = log2FC, yend = celltype), linewidth = 0.6) +
  geom_point(size = 2) +
  scale_colour_manual(values = c("Higher in NSCLC" = ds.cols[["NSCLC"]],
                                 "Higher in GBM"   = ds.cols[["GBM"]]), name = NULL) +
  labs(x = expression(log[2]~"(NSCLC / GBM proportion)"), y = NULL) +
  theme_pub() +
  theme(legend.position = "top")
save_plot(p.lfc, "D_log2FC_lollipop", w = 90, h = 80)

message("Figures written to: ", fig.dir)