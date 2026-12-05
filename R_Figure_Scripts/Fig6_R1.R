
getwd()
setwd("/local/workdir/cqr3/human_FT_samples/All_Healthy_Human_FT/")
getwd()


#### Load Libraries and Functions ####
library(dplyr) # Click Manually - 1.1.0
library(ggplot2) # Click Manually - 3.4.0
library(patchwork)
library(Seurat) # Click Manually? - 4.3.0
library(harmony)

library(cowplot)
library(SoupX)
library(DoubletFinder)
library(data.table)
library(parallel)
library(tidyverse) # Check Later: Error w/ libiconv
library(SoupX)
library(DropletUtils)

library(ggplot2)
library(gplots)
library(RColorBrewer)
library(viridisLite)
library(Polychrome)
library(circlize)
library(NatParksPalettes)

library(phateR)
library(monocle3)

library(tidyr)

library(UCell)


#### LOAD HUMAN OBJECT ####


Human_HQ_Cells <- readRDS(file = "20241212_FT_Healthy_Cells_Final.rds", refhook = NULL)

FT_Named <- Human_HQ_Cells
Idents(FT_Named) <- "Location"
FT_Named <- subset(FT_Named, idents = c("Isthmus","Ampulla","Fimbria"))

Idents(FT_Named) <- "seurat_clusters"
FT_Named <- RenameIdents(FT_Named, 
                         '0' = "T/NK Cell 1", 
                         '1' = "Fibroblast 1", 
                         '2' = "Secretory Epithelial 1",
                         '3' = "Fibroblast 2", 
                         '4' = "T/NK Cell 2", 
                         '5' = "T/NK Cell 3", 
                         '6' = "Macrophage",
                         '7' = "Ciliated Epithelial",
                         '8' = "Blood Endothelial", 
                         '9' = "Pericyte", 
                         '10' = "Smooth Muscle 1", 
                         '11' = "Lymph Endothelial", 
                         '12' = "Mast", 
                         '13' = "Secretory Epithelial 2", 
                         '14' = "B Cell", 
                         '15' = "Cycling Immune", 
                         '16' = "T/NK Cell 4",
                         '17' = "T/NK Cell 5",
                         '18' = "Smooth Muscle 2",
                         '19' = "Secretory Epithelial 3")
FT_Named@active.ident <- factor(x = FT_Named@active.ident, 
                                levels = 
                                  c("Fibroblast 1",
                                    "Fibroblast 2", 
                                    "Smooth Muscle 1", 
                                    "Smooth Muscle 2", 
                                    "Pericyte",
                                    "Blood Endothelial",
                                    "Lymph Endothelial",
                                    "Secretory Epithelial 1", 
                                    "Secretory Epithelial 2", 
                                    "Secretory Epithelial 3",
                                    "Ciliated Epithelial",
                                    "T/NK Cell 1", 
                                    "T/NK Cell 2",
                                    "T/NK Cell 3",
                                    "T/NK Cell 4",
                                    "T/NK Cell 5",
                                    "Cycling Immune", 
                                    "B Cell", 
                                    "Macrophage", 
                                    "Mast"))
FT_Named$Location <- factor(FT_Named$Location, levels = c('Isthmus', 'Ampulla', 'Fimbria'))

x <- read.csv('20260723_ID_to_Samples.csv')


FT_Named@meta.data$Samples <- x$Sample[
  match(FT_Named@meta.data$Sample.ID , x$Sample.ID)
]

FT_Named$Samples <- factor(
  FT_Named$Samples, 
  levels = c('Nikitin_33', 'Nikitin_34', 'Nikitin_35', 'Nikitin_36',
             'Nikitin_37', 'Nikitin_38', 
             'Dinh_1', 'Dinh_2', 'Dinh_3', 'Dinh_4', 
             'Dinh_5', 'Dinh_6', 'Dinh_7', 'Dinh_8',
             'Ulrich_1', 'Ulrich_2', 'Ulrich_3', 'Ulrich_4',
             'Lengyel_3', 'Lengyel_4', 'Lengyel_5', 'Lengyel_6',
             'Lengyel_7' ))


## Epi Subset ##

AvF_Epi_Cells <- readRDS(file = "20260820_AvF_Epi_Cells_Named.rds", refhook = NULL)

x <- read.csv('20260723_ID_to_Samples.csv')

AvF_Epi_Cells@meta.data$Samples <- x$Sample[
  match(AvF_Epi_Cells@meta.data$Sample.ID , x$Sample.ID)
]

AvF_Epi_Cells$Samples <- factor(
  AvF_Epi_Cells$Samples, 
  levels = c('Nikitin_33', 'Nikitin_34', 'Nikitin_35', 'Nikitin_36',
             'Nikitin_37', 'Nikitin_38', 
             'Dinh_1', 'Dinh_2', 'Dinh_3', 'Dinh_4', 
             'Dinh_5', 'Dinh_6', 'Dinh_7', 'Dinh_8',
             'Ulrich_1', 'Ulrich_2', 'Ulrich_3', 'Ulrich_4',
             'Lengyel_3', 'Lengyel_4', 'Lengyel_5', 'Lengyel_6',
             'Lengyel_7' ))


#### FIND ALL MARKERS ####




Idents(AvF_Epi_Cells) <- AvF_Epi_Cells$Location
markers <- FindMarkers(AvF_Epi_Cells, 
                       ident.1 = "Fimbria", 
                       ident.2 = "Ampulla",
                       test.use = "wilcox",   # default; see note below on alternatives
                       logfc.threshold = 0.1,
                       min.pct = 0.1)

Lengyel_AvF_Epi_Named <- subset(AvF_Epi_Cells, subset = Source == 'Lengyel')
#Lengyel_FT_Epi_Named <- subset(Lengyel_FT_Named, subset = seurat_clusters == c('2', '13', '19'))



# Sort by log2 fold change
markers_sorted <- markers[order(markers$avg_log2FC, decreasing = TRUE), ]


# Keep top 8 fimbria-enriched genes
top_fimbria <- head(markers_sorted, 10)

# Add gene names from row names
top_fimbria$gene <- rownames(top_fimbria)

# Order genes so largest fold change is at the top
top_fimbria$gene <- factor(
  top_fimbria$gene,
  levels = rev(top_fimbria$gene)
)

top_fimb <- ggplot(top_fimbria, aes(x = avg_log2FC, y = gene)) +
  geom_segment(
    aes(
      x = 0,
      xend = avg_log2FC,
      yend = gene
    ),
    color = "grey75",
    linewidth = 0.7
  ) +
  geom_point(
    aes(
      size = -log10(p_val_adj),
      color = avg_log2FC
    )
  ) +
  scale_color_gradient(
    low = "#F6B7A8",
    high = "#9E1B10"
  ) +
  labs(
    x = "Log2 fold change (Fimbria vs Ampulla)",
    y = NULL,
    color = "Log2 fold change",
    size = "-Log10 adjusted P"
  ) +
  theme_classic(base_size = 13)

ggsave(filename = "20260904_Top_Fimb_Epi_Genes.pdf", plot = top_fimb, width = 12, height = 8, dpi = 600)







colors <- c('grey','red')


TFF3 <- VlnPlot(
        AvF_Epi_Cells,
        features = 'TFF3',
        split.by = "Location",
        pt.size = 0,
        cols = colors
        ) 

ggsave(filename = "20260904_TFF3_Location_vs_CellState.pdf", 
       plot = TFF3, width = 12, height = 8, dpi = 600)

CXCL1 <- VlnPlot(
        AvF_Epi_Cells,
        features = 'CXCL1',
        split.by = "Location",
        pt.size = 0,
        cols = colors
        ) 

ggsave(filename = "20260904_CXCL1_Location_vs_CellState.pdf", 
       plot = CXCL1, width = 12, height = 8, dpi = 600)

LCN2 <- VlnPlot(
  AvF_Epi_Cells,
  features = 'LCN2',
  split.by = "Location",
  pt.size = 0,
  cols = colors
) 

ggsave(filename = "20260904_LCN2_Location_vs_CellState.pdf", 
       plot = LCN2, width = 12, height = 8, dpi = 600)



CXCL8 <- VlnPlot(
  AvF_Epi_Cells,
  features = 'CXCL8',
  split.by = "Location",
  pt.size = 0,
  cols = colors
) 

ggsave(filename = "20260904_CXCL8_Location_vs_CellState.pdf", 
       plot = CXCL8, width = 12, height = 8, dpi = 600)















cell_types <- levels(Idents(AvF_Epi_Cells))  # or unique(Lengyel_AvF_Epi_Named$cells) if stored in metadata

marker_results <- list()

for (ct in cell_types) {
  
  message("Running: ", ct)
  
  sub_obj <- subset(AvF_Epi_Cells, idents = ct)
  Idents(sub_obj) <- sub_obj$Location   # switch ident to Location for this comparison
  
  # skip if either group has too few cells
  cell_counts <- table(Idents(sub_obj))
  if (!all(c("Fimbria", "Ampulla") %in% names(cell_counts)) || 
      any(cell_counts[c("Fimbria","Ampulla")] < 3)) {
    message("  Skipping ", ct, "  insufficient cells in one group")
    next
  }
  
  markers <- FindMarkers(sub_obj, 
                         ident.1 = "Fimbria", 
                         ident.2 = "Ampulla",
                         test.use = "wilcox",   # default; see note below on alternatives
                         logfc.threshold = 0.1,
                         min.pct = 0.1)
  
  markers$gene <- rownames(markers)
  markers$cell_type <- ct
  
  marker_results[[ct]] <- markers
  
  # save individually
  write.csv(markers, 
            file = paste0("20260820_FimbriaVsAmpulla_", gsub("[/ ]", "_", ct), "_markers.csv"),
            row.names = FALSE)
}

all_markers <- bind_rows(marker_results, .id = "cell_type")

write.csv(all_markers, "20260820_FimbriaVsAmpulla_allCellTypes_markers.csv", row.names = FALSE)


### JUST LENGYEL ###
for (ct in cell_types) {
  
  message("Running: ", ct)
  
  sub_obj <- subset(Lengyel_AvF_Epi_Named, idents = ct)
  Idents(sub_obj) <- sub_obj$Location   # switch ident to Location for this comparison
  
  # skip if either group has too few cells
  cell_counts <- table(Idents(sub_obj))
  if (!all(c("Fimbria", "Ampulla") %in% names(cell_counts)) || 
      any(cell_counts[c("Fimbria","Ampulla")] < 3)) {
    message("  Skipping ", ct, "  insufficient cells in one group")
    next
  }
  
  markers <- FindMarkers(sub_obj, 
                         ident.1 = "Fimbria", 
                         ident.2 = "Ampulla",
                         test.use = "wilcox",   # default; see note below on alternatives
                         logfc.threshold = 0.1,
                         min.pct = 0.1)
  
  markers$gene <- rownames(markers)
  markers$cell_type <- ct
  
  marker_results[[ct]] <- markers
  
  # save individually
  write.csv(markers, 
            file = paste0("20260820_Lengyel_FimbriaVsAmpulla_", gsub("[/ ]", "_", ct), "_markers.csv"),
            row.names = FALSE)
}

all_markers <- bind_rows(marker_results, .id = "cell_type")

write.csv(all_markers, "20260820_Lengyel_FimbriaVsAmpulla_allCellTypes_markers.csv", row.names = FALSE)


#### UCell ####

## SUBSET HUMAN ##


results_list <- list()
Idents(FT_Named)

#Source_List <- c('Nikitin', 'Dinh', 'Ulrich', 'Lengyel')


  
Lengyel_AvF_Epi_Named <- subset(AvF_Epi_Cells, subset = Source == 'Lengyel')
#Lengyel_FT_Epi_Named <- subset(Lengyel_FT_Named, subset = seurat_clusters == c('2', '13', '19'))





Gene_List <- read.csv("UCell_Gene_Lists5.csv")

all_gene_list <- as.list(Gene_List)

all_gene_list <- lapply(all_gene_list, function(x) x[x != ""])

AvF_Epi_Cells <- AddModuleScore_UCell(AvF_Epi_Cells, 
                                         features = all_gene_list , 
                                         maxRank=6000)

gene_signature.names <- paste0(names(all_gene_list), "_UCell")

VlnPlot(AvF_Epi_Cells, features = gene_signature.names[6], 
        split.by = 'Location', 
        pt.size = 0)

VlnPlot(Lengyel_AvF_Epi_Named, features = gene_signature.names[6], 
        split.by = 'Location', 
        pt.size = 0)


sig <- gene_signature.names[26]
Lengyel_AvF_Epi_Named$cells <- Lengyel_AvF_Epi_Named@active.ident


raw <- FetchData(AvF_Epi_Cells, 
                 vars = c(sig, "Location", "cells", "Sample.ID"))

vln_df <- raw %>%
  dplyr::rename(cells = cells) %>%
  mutate(score = .data[[sig]]) %>%
  select(score, Location, cells, Sample.ID) %>%
  filter(Location %in% c("Fimbria", "Ampulla"))


per_sample_ct <- vln_df %>%
  group_by(Sample.ID, Location, cells) %>%
  summarise(mean_score = mean(score), .groups = "drop")

pairing_check <- per_sample_ct %>%
  distinct(Sample.ID, cells, Location) %>%
  group_by(Sample.ID, cells, Location) %>%
  summarise(n = dplyr::n(), .groups = "drop") %>%
  pivot_wider(names_from = Location, values_from = n, values_fill = 0)



sig_test <- per_sample_ct %>%
  group_by(cells) %>%
  filter(n_distinct(Location) == 2) %>%   # only cell types with both regions represented
  summarise(
    n_fimbria = sum(Location == "Fimbria"),
    n_ampulla = sum(Location == "Ampulla"),
    p = tryCatch(
      wilcox.test(mean_score ~ Location, paired = FALSE)$p.value,
      error = function(e) NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p, method = "BH"),
         label = case_when(p_adj < 0.001 ~ "***",
                           p_adj < 0.01  ~ "**",
                           p_adj < 0.05  ~ "*",
                           TRUE ~ "ns"))

print(sig_test)


colors <- c('grey','red')


VlnPlot(
  AvF_Epi_Cells,
  features = 'CXCL1',
  split.by = "Location",
  pt.size = 0,
  cols = colors
) 

VlnPlot(
  AvF_Epi_Cells,
  features = 'LCN2',
  split.by = "Location",
  pt.size = 0,
  cols = colors
) 

VlnPlot(
  AvF_Epi_Cells,
  features = 'TNFRSF12A',
  split.by = "Location",
  pt.size = 0,
  cols = colors
) 

VlnPlot(
  AvF_Epi_Cells,
  features = 'IER3',
  split.by = "Location",
  pt.size = 0,
  cols = colors
) 

VlnPlot(
  AvF_Epi_Cells,
  features = 'TNFAIP3',
  split.by = "Location",
  pt.size = 0,
  cols = colors
) 

VlnPlot(
  Lengyel_AvF_Epi_Named,
  features = 'IER3',
  split.by = "Location",
  pt.size = 0,
  cols = colors,
) 

DotPlot(
  Lengyel_AvF_Epi_Named,
  features = 'MKI67',
  split.by = "Location",
  cols = colors
) 

## Gene Sets (IER3)


#CCL20, CXCL8, and CXCL1 Psoriasis



AvF_Epi_Cells$cells <- AvF_Epi_Cells@active.ident















fgseaRes %>%
  as.data.frame() %>%
  filter(grepl("WOUND", pathway, ignore.case = TRUE)) %>%
  select(pathway, NES, pval, padj)











long_scores <- FetchData(AvF_Epi_Cells, 
                         vars = c(gene_signature.names, 
                                  "Location", "cells", 
                                  "Sample.ID")) %>%
  filter(Location %in% c("Fimbria", "Ampulla")) %>%
  pivot_longer(cols = all_of(gene_signature.names), 
               names_to = "signature", 
               values_to = "score")











#### Pseudobulk ####

## Pseudobulk dataset ##
pseudobulk <- AggregateExpression(
  AvF_Epi_Cells,
  assays = "RNA",
  group.by = c("Samples", "Location"),
  return.seurat = TRUE
)

library(edgeR)

counts <- GetAssayData(
  pseudobulk,
  assay = "RNA",
  layer = "counts"
)


colnames(pseudobulk)

pseudobulk_meta <- data.frame(
  Samples = sub("_(Ampulla|Fimbria)$", "", colnames(pseudobulk)),
  Location = sub("^.*_(Ampulla|Fimbria)$", "\\1", colnames(pseudobulk)),
  row.names = colnames(pseudobulk)
)


# Prepare model for upregulated genes in the fimbria #
y <- DGEList(
  counts = counts,
  samples = pseudobulk_meta
)

y <- calcNormFactors(y)

design <- model.matrix(
  ~ Location,
  data = pseudobulk_meta
)

y <- estimateDisp(y, design)

fit <- glmQLFit(
  y,
  design
)

res <- glmQLFTest(
  fit,
  coef = "LocationFimbria"
)


## Gene List ##

geneList <- sign(res$table$logFC) * sqrt(res$table$F)

names(geneList) <- rownames(res$table)

geneList <- geneList[
  is.finite(geneList)
]

geneList <- sort(
  geneList,
  decreasing = TRUE
)

### Gene Set Enrichment ###
library(fgsea)

pathways <- gmtPathways('h.all.v2026.1.Hs.symbols.gmt')

fgseaRes <- fgsea(
  pathways = pathways,
  stats = geneList,
  minSize = 15,
  maxSize = 500
)

fgseaRes <- fgseaRes[
  order(fgseaRes$padj),
]

fgseaRes[
  ,
  c("pathway", "NES", "pval", "padj")
]



fgseaRes %>%
  as.data.frame() %>%
  arrange(padj) %>%
  select(pathway, NES, pval, padj) %>%
  head(30)


summary(fgseaRes$NES)

top_hallmarks <- as.data.frame(fgseaRes) %>%
  filter(padj < 0.05) %>%
  mutate(
    Hallmark = gsub("^HALLMARK_", "", pathway),
    Hallmark = gsub("_", " ", Hallmark),
    Hallmark = tools::toTitleCase(tolower(Hallmark)),
    neg_log10_FDR = -log10(padj)
  ) %>%
  group_by(sign(NES)) %>%
  slice_max(
    order_by = abs(NES),
    n = 10
  ) %>%
  ungroup()

fimb_halmark<- ggplot(
  top_hallmarks,
  aes(
    x = NES,
    y = reorder(Hallmark, NES),
    fill = neg_log10_FDR
  )
) +
  geom_col(width = 0.7) +
  geom_vline(
    xintercept = 0,
    color = "grey30",
    linewidth = 0.4
  ) +
  scale_fill_gradient2(
    low = "#FEE5D9",
    high = "#A50F15",
    name = expression(-log[10]~"(FDR)")
  ) +
  labs(
    x = "Normalized enrichment score (NES)",
    y = NULL
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.text = element_text(color = "black"),
    axis.title.x = element_text(color = "black"),
    axis.ticks = element_line(color = "black"),
    legend.position = "right"
  )


ggsave(filename = "20260903_Fimb_v_Amp_Pseudobulk_Top_10_Hallmark.pdf", plot = fimb_halmark, width = 12, height = 8, dpi = 600)




pathway_name <- fgseaRes$pathway[1]

p <- plotEnrichment(
  pathways[[pathway_name]],
  geneList
)

enrich1 <- p +
  theme_classic(base_size = 11) +
  labs(
    x = "Ranked genes",
    y = "Enrichment score",
    title = gsub("^HALLMARK_", "", pathway_name) |>
      gsub("_", " ", x = _) |>
      tools::toTitleCase()
  ) +
  theme(
    plot.title = element_text(
      size = 11,
      face = "bold"
    ),
    axis.text = element_text(
      color = "black"
    ),
    axis.title = element_text(
      color = "black"
    )
  )



ggsave(filename = "20260903_Fimb_v_Amp_Pseudobulk_Inflammatory.pdf", plot = enrich1, width = 12, height = 8, dpi = 600)


pathway_name <- fgseaRes$pathway[2]

p <- plotEnrichment(
  pathways[[pathway_name]],
  geneList
)

enrich2 <- p +
  theme_classic(base_size = 11) +
  labs(
    x = "Ranked genes",
    y = "Enrichment score",
    title = gsub("^HALLMARK_", "", pathway_name) |>
      gsub("_", " ", x = _) |>
      tools::toTitleCase()
  ) +
  theme(
    plot.title = element_text(
      size = 11,
      face = "bold"
    ),
    axis.text = element_text(
      color = "black"
    ),
    axis.title = element_text(
      color = "black"
    )
  )



ggsave(filename = "20260903_Fimb_v_Amp_Pseudobulk_Mitotic.pdf", plot = enrich2, width = 12, height = 8, dpi = 600)





fgseaRes %>%
  as.data.frame() %>%
  filter(grepl("MECHANICAL|INJURY", pathway, ignore.case = TRUE)) %>%
  select(pathway, NES, pval, padj)




#### Proliferating Cell Targets ####


AvF_Epi_Cells <- readRDS(file = "20260820_AvF_Epi_Cells_Named.rds", refhook = NULL)

AvF_Epi_Cells$cells <- AvF_Epi_Cells@active.ident


MKI67_Epi <- subset(
  AvF_Epi_Cells,
  subset = MKI67 > 0
)

table(MKI67_Epi$Location)

Idents(AvF_Epi_Cells) <- AvF_Epi_Cells$Location

Ampulla_vs_Fimbria <- FindMarkers(
  AvF_Epi_Cells,
  ident.1 = "Ampulla",
  ident.2 = "Fimbria",
  logfc.threshold = 0.25,
  min.pct = 0.1
)

features <- c('TFF3','SCGB3A1'
,'CXCL1'
,'CCL20'
,'LCN2'
,'CXCL8'
,'AGR3'
,'SCGB1D4'
,'CRYAB'
,'HSPA1A'
,'TXNIP')

Idents(MKI67_Epi) <- MKI67_Epi$cells

VlnPlot(
  AvF_Epi_Cells,
  features = "TNFAIP3",
  group.by = "Location",
  pt.size = 0
)



table(MKI67_Epi$Location, MKI67_Epi$cells)

AvF_Epi_Cells$MKI67_status <- ifelse(
  FetchData(AvF_Epi_Cells, vars = "MKI67")[,1] > 0,
  "MKI67+",
  "MKI67-"
)

table <- table(AvF_Epi_Cells@meta.data$cells,
               AvF_Epi_Cells@meta.data$MKI67_status,
               AvF_Epi_Cells@meta.data$Location)    



df <- data.frame(table) 

df_plot <- df %>%
  group_by(Var1, Var3) %>%
  mutate(percent = Freq / sum(Freq) * 100) %>%
  ungroup()

ggplot(
  df_plot,
  aes(x = Var1, y = percent, fill = Var2)
) +
  geom_col() +
  facet_wrap(~ Var3) +
  scale_y_continuous(
    limits = c(0, 100),
    expand = c(0, 0)
  ) +
  labs(
    x = "Cell type",
    y = "Percent of cells",
    fill = "MKI67 status"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )


df_mki67 <- df %>%
  group_by(Var1, Var3) %>%
  mutate(percent = Freq / sum(Freq) * 100) %>%
  ungroup() %>%
  filter(Var2 == "MKI67+")

ggplot(
  df_mki67,
  aes(x = Var1, y = percent, fill = Var3)
) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  labs(
    x = NULL,
    y = "MKI67+ cells (%)",
    fill = NULL
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )



















plot_data <- data.frame(
  cells = as.character(AvF_Epi_Cells$cells),
  MKI67_status = as.character(AvF_Epi_Cells$MKI67_status),
  Location = as.character(AvF_Epi_Cells$Location)
) %>%
  count(Location, cells, MKI67_status) %>%
  group_by(Location, cells) %>%
  mutate(percent = n / sum(n) * 100) %>%
  ungroup()





s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

AvF_Epi_Cells2 <- CellCycleScoring(
  AvF_Epi_Cells,
  s.features = s.genes,
  g2m.features = g2m.genes,
  set.ident = FALSE
)



table(AvF_Epi_Cells2$Phase)
table(AvF_Epi_Cells2$Location, AvF_Epi_Cells2$Phase)

ggplot(
  as.data.frame(table(
    Location = AvF_Epi_Cells2$Location,
    Phase = AvF_Epi_Cells2$Phase
  )),
  aes(x = Location, y = Freq, fill = Phase)
) +
  geom_col(position = "fill") +
  ylab("Proportion of cells") +
  theme_classic()


Prolif_Epi <- subset(
  AvF_Epi_Cells2,
  subset = Phase %in% c("S", "G2M")
)

table(Prolif_Epi$Location)
table(Prolif_Epi$Location, Prolif_Epi$Phase)


Idents(Prolif_Epi) <- Prolif_Epi$Location

table(Idents(Prolif_Epi))


Ampulla_vs_Fimbria <- FindMarkers(
  Prolif_Epi,
  ident.1 = "Ampulla",
  ident.2 = "Fimbria",
  test.use = "wilcox",
  logfc.threshold = 0.25,
  min.pct = 0.1
)

top_ampulla <- rownames(
  tail(Ampulla_vs_Fimbria, 20)
)

VlnPlot(
  Prolif_Epi,
  features = c("CXCL8", "TOP2A", "PCNA"),
  group.by = "Location",
  pt.size = 0
)



#### Extra ####

heatmap_df <- per_sample_ct %>%
  group_by(Location, cells, signature) %>%
  summarise(mean_score = mean(mean_score), .groups = "drop")


heatmap_df <- heatmap_df %>%
  group_by(cells, signature) %>%
  mutate(z_score = as.numeric(scale(mean_score))) %>%
  ungroup()


ggplot(heatmap_df, aes(x = Location, y = signature, fill = z_score)) +
  geom_tile(color = "white", linewidth = 0.3) +
  facet_wrap(~cells, nrow = 1) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank(),
        strip.text = element_text(face = "bold")) +
  labs(fill = "Z-score", x = NULL, y = NULL)


pairing_check <- per_sample_ct %>%
  distinct(Sample.ID, Location, cells) %>%
  dplyr::count(Sample.ID, cells, Location) %>%
  pivot_wider(names_from = Location, values_from = n, values_fill = 0)

print(pairing_check)



sig_test <- per_sample_ct %>%
  group_by(cells, signature) %>%
  filter(n_distinct(Location) == 2) %>%
  summarise(
    p = tryCatch(
      wilcox.test(mean_score ~ Location, paired = FALSE)$p.value,
      error = function(e) NA_real_
    ),
    .groups = "drop"
  ) %>%
  group_by(cells) %>%
  mutate(p_adj = p.adjust(p, method = "BH")) %>%
  ungroup() %>%
  mutate(label = case_when(p_adj < 0.001 ~ "***",
                           p_adj < 0.01  ~ "**",
                           p_adj < 0.05  ~ "*",
                           TRUE ~ ""))


heatmap_df <- heatmap_df %>%
  left_join(sig_test %>% select(cells, signature, label), by = c("cells", "signature"))

ggplot(heatmap_df, aes(x = Location, y = signature, fill = z_score)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(data = heatmap_df %>% filter(Location == "Fimbria"),
            aes(label = label), color = "black", size = 3) +
  facet_wrap(~cells, nrow = 1) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank(),
        strip.text = element_text(face = "bold")) +
  labs(fill = "Z-score", x = NULL, y = NULL)


diff_df <- heatmap_df %>%
  select(cells, signature, Location, mean_score) %>%
  distinct() %>%
  pivot_wider(names_from = Location, values_from = mean_score) %>%
  mutate(diff = Fimbria - Ampulla) %>%
  left_join(sig_test %>% select(cells, signature, label), by = c("cells", "signature"))

ggplot(diff_df, aes(x = signature, y = cells, fill = diff)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = label), color = "black", size = 3) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
        panel.grid = element_blank()) +
  labs(fill = "? UCell\n(Fimbria - Ampulla)", x = NULL, y = NULL,
       title = "Fimbria vs. Ampulla enrichment by cell type")




per_sample_ct <- long_scores %>%
  group_by(Sample.ID, Location, cells, signature) %>%
  summarise(
    mean_score   = mean(score),
    median_score = median(score),
    q75_score    = quantile(score, 0.75),
    prop_high    = mean(score > quantile(score, 0.90, na.rm = TRUE)),  # needs a fixed global threshold, see note below
    n_cells      = dplyr::n(),
    .groups = "drop"
  )


library(lme4)

cell_level <- long_scores %>%
  filter(cells == "PAX8+/LGR5+ Progenitor") %>%   # run per cell type
  filter(signature == "Inflamation_UCell")

fit <- lmer(score ~ Location + (1 | Sample.ID), data = cell_level)
summary(fit)






per_sample_ct <- long_scores %>%
  group_by(Sample.ID, Location, cells, signature) %>%
  summarise(mean_score = mean(score), .groups = "drop")

heatmap_df <- per_sample_ct %>%
  group_by(Location, cells, signature) %>%
  summarise(mean_score = mean(mean_score), .groups = "drop")


heatmap_df <- heatmap_df %>%
  group_by(signature) %>%
  mutate(z_score = as.numeric(scale(mean_score))) %>%
  ungroup()

ggplot(heatmap_df ,
       aes(x = signature, y = cells, fill = z_score)) +
  geom_tile(color = "white", linewidth = 0.3) +
  facet_wrap(~Location) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        panel.grid = element_blank()) +
  labs(fill = "Z-score\n(UCell)", x = NULL, y = NULL)









per_sample <- FetchData(AvF_Epi_Cells, vars = c("Wound.Healing_UCell", "Location",  "Sample.ID")) %>%
  group_by(Sample.ID, Location) %>%
  summarise(mean_score = mean(Wound.Healing_UCell), .groups = "drop")

ggplot(per_sample, aes(x = Location, y = mean_score, color = Location)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 2) +
  theme_minimal()































pairing_check <- per_sample %>%
  count(Sample.ID, Location) %>%
  tidyr::pivot_wider(names_from = Location, values_from = Samples, values_fill = 0)

print(pairing_check)

plot_df <- per_sample %>%
  filter(Location %in% c("Fimbria", "Ampulla"))

ggplot(plot_df, aes(x = Location, y = mean_score, group = Samples)) +
  geom_line(color = "grey60", alpha = 0.6) +
  geom_point(aes(color = Location), size = 3) +
  theme_minimal(base_size = 13) +
  labs(y = "UCell score (mean per sample)", x = NULL) +
  theme(legend.position = "none")


ggplot(per_sample, aes(x = Location, y = mean_score, color = Location)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 2) +
  theme_minimal()



## Genes ##
for (i in 1:length(gene_signature.names)){
  Pseudotime_Lineage@meta.data[gene_signature.names[i]] <- Pseudotime_Lineage@meta.data[gene_signature.names[i]]
}

gene_signature.names[1]
# Create Bin List and expression of features #

bin_list <- unique(Pseudotime_Lineage@meta.data$Bin) 

plot_info



plot_info <- Pseudotime_Lineage@meta.data %>%
  select(Bin, all_of(gene_signature.names)) %>%
  pivot_longer(cols = all_of(gene_signature.names), names_to = "Signature", values_to = "Score")

plot_info$Signature <- factor(plot_info$Signature, levels = gene_signature.names)









#### Pseudobulk All Cells ####

## Pseudobulk dataset ##

FT_Named$Cells <- FT_Named@active.ident

FT_Named$PB_Group <- paste(
  FT_Named$Samples,
  FT_Named$Location,
  sep = "|||"
)

pseudobulk <- AggregateExpression(
  FT_Named,
  assays = "RNA",
  group.by = "PB_Group",
  return.seurat = TRUE
)

counts <- GetAssayData(
  pseudobulk,
  assay = "RNA",
  layer = "counts"
)

library(edgeR)


pseudobulk_meta <- data.frame(
  sample = colnames(counts),
  stringsAsFactors = FALSE
) %>%
  separate(
    sample,
    into = c("Samples", "Location"),
    sep = "\\|\\|\\|",
    remove = FALSE
  )

rownames(pseudobulk_meta) <- pseudobulk_meta$sample


### Fimbria vs Ampulla ###
meta <- pseudobulk_meta %>%
  filter(Location %in% c("Ampulla", "Fimbria"))

counts_sub <- counts[
  ,
  meta$sample,
  drop = FALSE
]

meta$Location <- factor(
  meta$Location,
  levels = c("Ampulla", "Fimbria")
)

meta$Samples <- factor(meta$Samples)

keep <- filterByExpr(
  counts_sub,
  group = meta$Location
)

counts_sub <- counts_sub[keep, , drop = FALSE]


y <- DGEList(
  counts = counts_sub
)

y <- calcNormFactors(y)

design <- model.matrix(
  ~ Samples + Location,
  data = meta
)

y <- estimateDisp(
  y,
  design
)

fit <- glmQLFit(
  y,
  design
)

res_ampulla <- glmQLFTest(
  fit,
  coef = "LocationFimbria"
)

DE_ampulla <- topTags(
  res_ampulla,
  n = Inf
)$table %>%
  tibble::rownames_to_column("gene")

### Fimbria vs Isthmus ###


meta <- pseudobulk_meta %>%
  filter(Location %in% c("Isthmus", "Fimbria"))

counts_sub <- counts[
  ,
  meta$sample,
  drop = FALSE
]

meta$Location <- factor(
  meta$Location,
  levels = c("Isthmus", "Fimbria")
)

meta$Samples <- factor(meta$Samples)

keep <- filterByExpr(
  counts_sub,
  group = meta$Location
)

counts_sub <- counts_sub[keep, , drop = FALSE]

y <- DGEList(
  counts = counts_sub
)

y <- calcNormFactors(y)

design <- model.matrix(
  ~ Samples + Location,
  data = meta
)

y <- estimateDisp(
  y,
  design
)

fit <- glmQLFit(
  y,
  design
)

res_isthmus <- glmQLFTest(
  fit,
  coef = "LocationFimbria"
)

DE_isthmus <- topTags(
  res_isthmus,
  n = Inf
)$table %>%
  tibble::rownames_to_column("gene")results <- list()


####

library(fgsea)

pathways <- gmtPathways('h.all.v2026.1.Hs.symbols.gmt')

geneList <- DE_ampulla$logFC *
  sqrt(DE_ampulla$F)

names(geneList) <- DE_ampulla$gene

geneList <- geneList[
  is.finite(geneList)
]

geneList <- sort(
  geneList,
  decreasing = TRUE
)

fgseaRes_ampulla <- fgsea(
  pathways = pathways,
  stats = geneList,
  minSize = 15,
  maxSize = 500
)

fgseaRes_ampulla %>%
  as.data.frame() %>%
  arrange(padj) %>%
  select(pathway, NES, pval, padj) %>%
  head(30)


fgseaRes_ampulla %>%
  as.data.frame() %>%
  select(pathway, NES, pval, padj) %>%
  arrange(padj)

tnfa_result <- fgseaRes_ampulla %>%
  as.data.frame() %>%
  filter(
    pathway == "HALLMARK_TNFA_SIGNALING_VIA_NFKB"
  )

plotEnrichment(
  pathways[["HALLMARK_TNFA_SIGNALING_VIA_NFKB"]],
  geneList
) +
  labs(
    title = "TNF-a signaling via NF-?B",
    subtitle = paste0(
      "Fimbria vs Ampulla | ",
      "NES = ", round(tnfa_result$NES, 2),
      ", FDR = ", signif(tnfa_result$padj, 2)
    )
  ) +
  theme_classic(base_size = 12)





tnfa_result <- fgseaRes_ampulla %>%
  as.data.frame() %>%
  filter(
    pathway == "HALLMARK_TNFA_SIGNALING_VIA_NFKB"
  )

leading_genes <- tnfa_result$leadingEdge[[1]]

leading_edge_df <- DE_ampulla %>%
  filter(gene %in% leading_genes) %>%
  arrange(desc(logFC))

leading_edge_df %>%
  select(
    gene,
    logFC,
    F,
    FDR
  )

ggplot(
  leading_edge_df,
  aes(
    x = logFC,
    y = reorder(gene, logFC)
  )
) +
  geom_col(
    fill = "#B2182B",
    width = 0.7
  ) +
  geom_vline(
    xintercept = 0,
    color = "grey40",
    linewidth = 0.4
  ) +
  labs(
    x = "log2 fold change",
    y = NULL,
    title = "Leading-edge genes",
    subtitle = "HALLMARK_TNFA_SIGNALING_VIA_NFKB"
  ) +
  theme_classic(base_size = 11)





#### LATER ####


for (ct in cell_types) {
  
  message("Analyzing: ", ct)
  
  meta_ct <- pseudobulk_meta %>%
    filter(
      Cells == ct,
      Location %in% c("Fimbria", "Ampulla", "Isthmus")
    )
  
  # Keep corresponding count columns
  counts_ct <- counts[, meta_ct$sample, drop = FALSE]
  
  # Remove genes with extremely low counts
  keep <- filterByExpr(
    counts_ct,
    group = meta_ct$Location
  )
  
  counts_ct <- counts_ct[keep, , drop = FALSE]
  
  # Set reference level
  meta_ct$Location <- factor(
    meta_ct$Location,
    levels = c("Ampulla", "Fimbria", "Isthmus")
  )
  
  # edgeR object
  y <- DGEList(
    counts = counts_ct,
    samples = meta_ct
  )
  
  y <- calcNormFactors(y)
  
  design <- model.matrix(
    ~ Location,
    data = meta_ct
  )
  
  y <- estimateDisp(y, design)
  
  fit <- glmQLFit(
    y,
    design
  )
  
  # Fimbria vs Ampulla
  res_fimbria_ampulla <- glmQLFTest(
    fit,
    coef = "LocationFimbria"
  )
  
  results[[ct]] <- res_fimbria_ampulla
}


lib_sizes <- colSums(counts)

zero_samples <- names(lib_sizes[lib_sizes == 0])

zero_samples
pseudobulk_meta[
  pseudobulk_meta$sample %in% zero_samples,
  c( "Samples", "Location", "Cells")
]

summary(lib_sizes)

sort(lib_sizes)[1:20]




####FIX AFTER






colnames(pseudobulk)

pseudobulk_meta <- data.frame(
  Samples = sub("_(Ampulla|Fimbria)$", "", colnames(pseudobulk)),
  Location = sub("^.*_(Ampulla|Fimbria)$", "\\1", colnames(pseudobulk)),
  row.names = colnames(pseudobulk)
)


# Prepare model for upregulated genes in the fimbria #
y <- DGEList(
  counts = counts,
  samples = pseudobulk_meta
)

y <- calcNormFactors(y)

design <- model.matrix(
  ~ Location,
  data = pseudobulk_meta
)

y <- estimateDisp(y, design)

fit <- glmQLFit(
  y,
  design
)

res <- glmQLFTest(
  fit,
  coef = "LocationFimbria"
)


## Gene List ##

geneList <- sign(res$table$logFC) * sqrt(res$table$F)

names(geneList) <- rownames(res$table)

geneList <- geneList[
  is.finite(geneList)
]

geneList <- sort(
  geneList,
  decreasing = TRUE
)

### Gene Set Enrichment ###
library(fgsea)

pathways <- gmtPathways('h.all.v2026.1.Hs.symbols.gmt')

fgseaRes <- fgsea(
  pathways = pathways,
  stats = geneList,
  minSize = 15,
  maxSize = 500
)

fgseaRes <- fgseaRes[
  order(fgseaRes$padj),
]

fgseaRes[
  ,
  c("pathway", "NES", "pval", "padj")
]



fgseaRes %>%
  as.data.frame() %>%
  arrange(padj) %>%
  select(pathway, NES, pval, padj) %>%
  head(30)


summary(fgseaRes$NES)

top_hallmarks <- as.data.frame(fgseaRes) %>%
  filter(padj < 0.05) %>%
  mutate(
    Hallmark = gsub("^HALLMARK_", "", pathway),
    Hallmark = gsub("_", " ", Hallmark),
    Hallmark = tools::toTitleCase(tolower(Hallmark)),
    neg_log10_FDR = -log10(padj)
  ) %>%
  group_by(sign(NES)) %>%
  slice_max(
    order_by = abs(NES),
    n = 10
  ) %>%
  ungroup()

fimb_halmark<- ggplot(
  top_hallmarks,
  aes(
    x = NES,
    y = reorder(Hallmark, NES),
    fill = neg_log10_FDR
  )
) +
  geom_col(width = 0.7) +
  geom_vline(
    xintercept = 0,
    color = "grey30",
    linewidth = 0.4
  ) +
  scale_fill_gradient2(
    low = "#FEE5D9",
    high = "#A50F15",
    name = expression(-log[10]~"(FDR)")
  ) +
  labs(
    x = "Normalized enrichment score (NES)",
    y = NULL
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.text = element_text(color = "black"),
    axis.title.x = element_text(color = "black"),
    axis.ticks = element_line(color = "black"),
    legend.position = "right"
  )



#### UCELL NEW Features ####

AvF_Epi_Cells <- readRDS(file = "20260820_AvF_Epi_Cells_Named.rds", refhook = NULL)

x <- read.csv('20260723_ID_to_Samples.csv')

AvF_Epi_Cells@meta.data$Samples <- x$Sample[
  match(AvF_Epi_Cells@meta.data$Sample.ID , x$Sample.ID)
]

AvF_Epi_Cells$Samples <- factor(
  AvF_Epi_Cells$Samples, 
  levels = c('Nikitin_33', 'Nikitin_34', 'Nikitin_35', 'Nikitin_36',
             'Nikitin_37', 'Nikitin_38', 
             'Dinh_1', 'Dinh_2', 'Dinh_3', 'Dinh_4', 
             'Dinh_5', 'Dinh_6', 'Dinh_7', 'Dinh_8',
             'Ulrich_1', 'Ulrich_2', 'Ulrich_3', 'Ulrich_4',
             'Lengyel_3', 'Lengyel_4', 'Lengyel_5', 'Lengyel_6',
             'Lengyel_7' ))





Lengyel_AvF_Epi_Named <- subset(AvF_Epi_Cells, subset = Source == 'Lengyel')
#Lengyel_FT_Epi_Named <- subset(Lengyel_FT_Named, subset = seurat_clusters == c('2', '13', '19'))



Gene_List <- read.csv("Wounding_UCell_Features.csv")

all_gene_list <- as.list(Gene_List)

all_gene_list <- lapply(all_gene_list, function(x) x[x != ""])

AvF_Epi_Cells <- AddModuleScore_UCell(AvF_Epi_Cells, 
                                      features = all_gene_list , 
                                      maxRank=6000)

gene_signature.names <- paste0(names(all_gene_list), "_UCell")

VlnPlot(AvF_Epi_Cells, features = gene_signature.names[10], 
        group.by = 'Location', 
        pt.size = 0)

VlnPlot(AvF_Epi_Cells, features = gene_signature.names[7], 
        split.by = 'Location', 
        pt.size = 0)


## Stats ##

signature_names <- gene_signature.names

df <- FetchData(
  AvF_Epi_Cells,
  vars = c(signature_names, "Location", "Samples")
)

df$CellType <- Idents(AvF_Epi_Cells)

sample_scores <- df %>%
  group_by(CellType, Samples, Location) %>%
  summarise(
    across(
      all_of(signature_names),
      ~ median(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  )

library(purrr)

# Identify samples that have BOTH locations
paired_samples <- sample_scores %>%
  group_by(Samples) %>%
  summarise(
    n_locations = n_distinct(Location),
    .groups = "drop"
  ) %>%
  filter(n_locations == 2)

# Keep only paired samples
sample_scores_paired <- sample_scores %>%
  semi_join(paired_samples, by = "Samples")


# Run paired Wilcoxon for every CellType × Signature
results_paired <- map_dfr(
  unique(sample_scores_paired$CellType),
  function(ct) {
    
    map_dfr(
      signature_names,
      function(sig) {
        
        tmp <- sample_scores_paired %>%
          filter(.data$CellType == ct) %>%
          select(Samples, Location, all_of(sig)) %>%
          drop_na() %>%
          pivot_wider(
            names_from = Location,
            values_from = all_of(sig)
          )
        
        # Need at least 2 paired samples
        if (!all(c("Ampulla", "Fimbria") %in% colnames(tmp)) ||
            nrow(tmp) < 2) {
          
          return(data.frame(
            CellType = ct,
            Signature = sig,
            n_pairs = nrow(tmp),
            p_value = NA_real_
          ))
        }
        
        test <- wilcox.test(
          tmp$Ampulla,
          tmp$Fimbria,
          paired = TRUE
        )
        
        data.frame(
          CellType = ct,
          Signature = sig,
          n_pairs = nrow(tmp),
          p_value = test$p.value
        )
      }
    )
  }
)

# FDR correction
results_paired <- results_paired %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH")
  )

results_paired %>%
  arrange(p_value)















sig <- 'Chronic.inflammatory.response_UCell'
ct <- ""

plot_df <- sample_scores_paired %>%
  filter(CellType == ct) %>%
  select(Samples, Location, all_of(sig))

ggplot(plot_df,
       aes(x = Location, y = .data[[sig]], group = Samples)) +
  geom_line(
    color = "grey70",
    alpha = 0.6
  ) +
  geom_point(
    aes(color = Location),
    size = 3
  ) +
  theme_classic() +
  labs(
    x = NULL,
    y = "UCell score",
    title = ct,
    subtitle = sig
  )















#### UCell on Proliferating Cells ####



AvF_Epi_Cells <- readRDS(file = "20260820_AvF_Epi_Cells_Named.rds", refhook = NULL)

AvF_Epi_Cells$cells <- AvF_Epi_Cells@active.ident


MKI67_Epi <- subset(
  AvF_Epi_Cells,
  subset = MKI67 > 0
)

table(MKI67_Epi$Location)

Idents(AvF_Epi_Cells) <- AvF_Epi_Cells$Location


features <- c('TFF3','SCGB3A1'
              ,'CXCL1'
              ,'CCL20'
              ,'LCN2'
              ,'CXCL8'
              ,'AGR3'
              ,'SCGB1D4'
              ,'CRYAB'
              ,'HSPA1A'
              ,'TXNIP')

Idents(MKI67_Epi) <- MKI67_Epi$cells


Idents(AvF_Epi_Cells) <- AvF_Epi_Cells$cells

VlnPlot(
  AvF_Epi_Cells,
  features = "SCGB3A1",
  split.by = "Location",
  pt.size = 0
)


mech <- c('YAP1', 'WWTR1', 'CTGF' , 'CCN2' , 'CYR61' , 'CCN1' ,
          'TRPV4', 
          'ITGB1' , 'ITGA6', 'PIEZO1', 'PIEZO2')

DotPlot(
  MKI67_Epi,
  features = 'TRPV4',
  group.by = "Location"
)



table(MKI67_Epi$Location, MKI67_Epi$cells)

AvF_Epi_Cells$MKI67_status <- ifelse(
  FetchData(AvF_Epi_Cells, vars = "MKI67")[,1] > 0,
  "MKI67+",
  "MKI67-"
)

table <- table(AvF_Epi_Cells@meta.data$cells,
               AvF_Epi_Cells@meta.data$MKI67_status,
               AvF_Epi_Cells@meta.data$Location)    




Gene_List <- read.csv("Wounding_UCell_Features.csv")

Gene_List2 <-list(mechano = c('FOS', 'JUN', 'JUNB', 
                              'EGR1', 'ATF3', 'HSPA1A',
                              'HSPA1B', 'DNAJB1'))

all_gene_list <- as.list(Gene_List2)

all_gene_list <- lapply(all_gene_list, function(x) x[x != ""])

AvF_Epi_Cells <- AddModuleScore_UCell(AvF_Epi_Cells, 
                                  features = all_gene_list , 
                                  maxRank=500)

gene_signature.names <- paste0(names(all_gene_list), "_UCell")

VlnPlot(AvF_Epi_Cells, features = gene_signature.names[1], 
        split.by = 'Location', 
        pt.size = 0)


