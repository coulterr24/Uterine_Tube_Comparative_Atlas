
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




#### Prepare Objects ####


### Prepare Mouse ###

mo_Distal_PHATE <- readRDS(file = "Distal_Epi_PHATE.rds" , refhook = NULL)

mo_cds <- readRDS(file = "Distal_Epi_PHATE_Monocle3.rds" , refhook = NULL)

mo_Epi_Filter <- readRDS(file = "20220817_Mouse_Distal_Epi_Cells.rds" , refhook =  NULL)

mo_Epi_Named <- RenameIdents(mo_Epi_Filter, 
                             '0' = "Spdef+ Secretory", 
                             '1' = "Slc1a3+ Stem/Progenitor", 
                             '2' = "Cebpdhigh/Foxj1- Progenitor",
                             '3' = "Ciliated 1", 
                             '4' = "Ciliated 2", 
                             '5' = "Pax8low/Prom1+ Cilia-forming", 
                             '6' = "Fibroblast-like",
                             '7' = "Slc1a3med/Sox9+ Cilia-forming",
                             '8' = "Selenop+/Gstm2high Secretory")

mo_Epi_Named@active.ident <- factor(x = mo_Epi_Named@active.ident, levels = c( c("Slc1a3+ Stem/Progenitor",
                                                                                 "Cebpdhigh/Foxj1- Progenitor",
                                                                                 "Slc1a3med/Sox9+ Cilia-forming",
                                                                                 "Pax8low/Prom1+ Cilia-forming", 
                                                                                 "Fibroblast-like",
                                                                                 "Spdef+ Secretory",
                                                                                 "Selenop+/Gstm2high Secretory",
                                                                                 "Ciliated 1",
                                                                                 "Ciliated 2")))


## Psuedotime and Lineage Assignment ##


pseudo <- pseudotime(mo_cds)

mo_Distal_PHATE@meta.data$Pseudotime <- pseudo # Add to Seurat Metadata


cellID <- rownames(mo_Distal_PHATE@reductions$phate@cell.embeddings)
phate_embeddings <- mo_Distal_PHATE@reductions$phate@cell.embeddings
pseudotime_vals <- mo_Distal_PHATE@meta.data$Pseudotime

combined_data <- data.frame(cellID, phate_embeddings, pseudotime_vals)

# Calculate the Average PHATE_1 Value for Pseudotime Points = 0 #
avg_phate_1 <- mean(phate_embeddings[pseudotime_vals == 0, 1])

# Pseudotime Values lower than avge PHATE_1 Embedding will be Negative to split lineages
combined_data$Split_Pseudo <- ifelse(phate_embeddings[, 1] < avg_phate_1, -pseudotime_vals, pseudotime_vals)

mo_Distal_PHATE$Pseudotime_Adj <- combined_data$Split_Pseudo


# Subset #

mo_Pseudotime_Lineage <- subset(mo_Distal_PHATE, 
                                idents = c("Secretory 1",
                                           "Secretory 2",
                                           "Msln+ Progenitor",
                                           "Slc1a3+/Sox9+ Cilia-forming",
                                           "Pax8+/Prom1+ Cilia-forming",
                                           "Progenitor",
                                           "Ciliated 1",
                                           "Ciliated 2"))


### Prepare Human ###


hu_HQ_Distal_Epi_Filter <- readRDS(file = "20250123_Distal_Epi_Cells_pseudotime.rds", refhook = NULL)

hu_HQ_Distal_Epi_Filter <- RenameIdents(hu_HQ_Distal_Epi_Filter, 
                                        'PAX8+/LGR5+ Secretory' = "PAX8+/LGR5+ Progenitor", 
                                        'KRT7+ Secretory' = "KRT7+ Secretory", 
                                        'CFAP299+ Ciliated' = "CFAP299+ Ciliated",
                                        'TPPP3+ Ciliated' = "TPPP3+ Ciliated", 
                                        'KRT5+ Secretory' = "KRT5+ Progenitor", 
                                        'APOA1+ Secretory' = "APOA1+ Progenitor", 
                                        'TEX14+ Secretory' = "TEX14+ Progenitor",
                                        'AGBL4+/MAPK8+ Ciliated' = "AGBL4+/MAPK8+ Pre-ciliated",
                                        'HPSE2+ Secretory' = "HPSE2+ Progenitor")



hu_HQ_Distal_Epi_Filter@active.ident <- factor(x = hu_HQ_Distal_Epi_Filter@active.ident, 
                                               levels = 
                                                 c("KRT7+ Secretory", 
                                                   "PAX8+/LGR5+ Progenitor",
                                                   "TEX14+ Progenitor",
                                                   "HPSE2+ Progenitor",
                                                   "APOA1+ Progenitor",
                                                   "KRT5+ Progenitor",
                                                   "AGBL4+/MAPK8+ Pre-ciliated", 
                                                   "CFAP299+ Ciliated",
                                                   "TPPP3+ Ciliated"))



cellID <- rownames(hu_HQ_Distal_Epi_Filter@reductions$phate@cell.embeddings)
phate_embeddings <- hu_HQ_Distal_Epi_Filter@reductions$phate@cell.embeddings
pseudotime_vals <- hu_HQ_Distal_Epi_Filter@meta.data$Pseudotime

combined_data <- data.frame(cellID, phate_embeddings, pseudotime_vals)

# Calculate the Average PHATE_1 Value for Pseudotime Points = 0 #
avg_phate_1 <- mean(phate_embeddings[pseudotime_vals == 0, 1])

# Pseudotime Values lower than avge PHATE_1 Embedding will be Negative to split lineages
combined_data$Split_Pseudo <- ifelse(phate_embeddings[, 1] < avg_phate_1, -pseudotime_vals, pseudotime_vals)

hu_HQ_Distal_Epi_Filter$Pseudotime_Adj <- combined_data$Split_Pseudo


##  Object  ##

hu_Pseudotime_Lineage <- hu_HQ_Distal_Epi_Filter

### Binning ###

bins <- cut_number(mo_Pseudotime_Lineage@meta.data$Pseudotime_Adj , 40) # Evenly distribute bins 

mo_Pseudotime_Lineage@meta.data$Bin <- bins # Metadata for Bins


bins <- cut_number(hu_Pseudotime_Lineage@meta.data$Pseudotime_Adj , 40) # Evenly distribute bins 

hu_Pseudotime_Lineage@meta.data$Bin <- bins # Metadata for Bins

#### Supp Figure 10A ####


### Plot By Pseudotime (Continuous) - Mouse ###

features <- c('Spdef' , 'Mif' , 
              'Ifitm2' , 'Selenop' ,
              'Krt7', 'Ovgp1', 'Pax8' , "Slc1a3" , "Itga6",
              'Sox5' , 'Klf6' , 'Krt5' , 'Trp53','Trp73',
              "Prom1", "Foxj1" , "Dnah12" , "Cfap126",
              "Tppp3", "Fam183b")


# Use normalized (log) data, not raw counts
expr_mat <- GetAssayData(mo_Pseudotime_Lineage, assay = "RNA", 
                         slot = "data")[features, ]

# Build a long dataframe with pseudotime

Pseudotime_Adj <- mo_Pseudotime_Lineage$Pseudotime_Adj

df_list <- lapply(features, function(g) {
  data.frame(
    cell = colnames(mo_Pseudotime_Lineage),
    Pseudotime = Pseudotime_Adj,
    Gene = g,
    Expression = as.numeric(expr_mat[g, ])
  )
})

df <- do.call(rbind, df_list)

df <- df[!is.na(df$Pseudotime), ]


df <- df %>%
  group_by(Gene) %>%
  mutate(z = as.numeric(scale(Expression))) %>%
  ungroup()


ggplot(df, aes(x = Pseudotime, y = z, color = Gene)) +
  geom_smooth(se = FALSE, method = "loess", span = 0.3, linewidth = 1) +
  theme_classic() +
  labs(x = "Pseudotime", y = "Z-scored expression", color = "Gene")

# Order cells by pseudotime and set as factor so tile x-axis respects order
cell_order <- df$cell[order(df$Pseudotime)] %>% unique()
df$cell <- factor(df$cell, levels = cell_order)


df$z <- ave(df$Expression, df$Gene, FUN = function(x) as.numeric(scale(x)))

df$Gene <- factor(df$Gene , levels = rev(features))

cont_pseudotime <- ggplot(df, aes(x = cell, y = Gene, fill = z)) +
  geom_tile() +
  scale_fill_gradient2(
    low = "#1984c5", mid = "#e2e2e2", high = "#c23728",
    midpoint = 0,
    limits = c(-3, 3),
    oob = scales::squish   # squishes values beyond limits to the nearest limit color
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  ) +
  labs(x = "Cells ordered by pseudotime", y = "Gene", fill = "z-score")

ggsave(filename = "SFig10a_Mouse_Continuous_Pseudotime.pdf" , plot = cont_pseudotime , width = 18, height = 9, dpi =600)
ggsave(filename = "SFig10a_Mouse_Continuous_Pseudotime.jpg" , plot = cont_pseudotime , width = 18, height = 9, dpi =600)



### Plot By Pseudotime (Continuous) - Human ###

features <- c('SPDEF' , 'MIF' , 
              'IFITM2' , 'SELENOP' ,
              'KRT7', 'OVGP1', 'PAX8' , "SLC1A3" , "ITGA6",
              'SOX5' , 'KLF6' , 'KRT5' , 'TP53','TP73',
              "PROM1", "FOXJ1" , "DNAH12" , "CFAP126",
              "TPPP3", "FAM183A")


# Use normalized (log) data, not raw counts
expr_mat <- GetAssayData(hu_Pseudotime_Lineage, assay = "RNA", 
                         slot = "data")[features, ]

# Build a long dataframe with pseudotime

Pseudotime_Adj <- hu_Pseudotime_Lineage$Pseudotime_Adj

df_list <- lapply(features, function(g) {
  data.frame(
    cell = colnames(hu_Pseudotime_Lineage),
    Pseudotime = Pseudotime_Adj,
    Gene = g,
    Expression = as.numeric(expr_mat[g, ])
  )
})

df <- do.call(rbind, df_list)

df <- df[!is.na(df$Pseudotime), ]


df <- df %>%
  group_by(Gene) %>%
  mutate(z = as.numeric(scale(Expression))) %>%
  ungroup()


ggplot(df, aes(x = Pseudotime, y = z, color = Gene)) +
  geom_smooth(se = FALSE, method = "loess", span = 0.3, linewidth = 1) +
  theme_classic() +
  labs(x = "Pseudotime", y = "Z-scored expression", color = "Gene")

# Order cells by pseudotime and set as factor so tile x-axis respects order
cell_order <- df$cell[order(df$Pseudotime)] %>% unique()
df$cell <- factor(df$cell, levels = cell_order)


df$z <- ave(df$Expression, df$Gene, FUN = function(x) as.numeric(scale(x)))

df$Gene <- factor(df$Gene , levels = rev(features))

cont_pseudotime <- ggplot(df, aes(x = cell, y = Gene, fill = z)) +
  geom_tile() +
  scale_fill_gradient2(
    low = "#1984c5", mid = "#e2e2e2", high = "#c23728",
    midpoint = 0,
    limits = c(-3, 3),
    oob = scales::squish   # squishes values beyond limits to the nearest limit color
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  ) +
  labs(x = "Cells ordered by pseudotime", y = "Gene", fill = "z-score")

ggsave(filename = "SFig10a_Human_Continuous_Pseudotime.pdf" , plot = cont_pseudotime , width = 18, height = 9, dpi =600)
ggsave(filename = "SFig10b_Human_Continuous_Pseudotime.jpg" , plot = cont_pseudotime , width = 18, height = 9, dpi =600)


#### Supp Figure 10B ####


### Plot By Pseudotime (Dot Plot - Features) - Mouse ###

features <- c('Spdef' , 'Mif' , 
              'Ifitm2' , 'Selenop' ,
              'Krt7', 'Ovgp1', 'Pax8' , "Slc1a3" , "Itga6",
              'Sox5' , 'Klf6' , 'Krt5' , 'Trp53','Trp73',
              "Prom1", "Foxj1" , "Dnah12" , "Cfap126",
              "Tppp3", "Fam183b")


# Set the active ident to Bin #
Idents(mo_Pseudotime_Lineage) <- "Bin"



dp <- DotPlot(
  mo_Pseudotime_Lineage,
  features = features,
  assay = "RNA",
  cols = c("grey", "#FFA500"),
  dot.scale = 6
)

# Extract the underlying data if you want to customize further (e.g. reorder genes, flip axes)
dp_data <- dp$data
dp_data$features.plot <- factor(dp_data$features.plot, levels = rev(features))


expression_pseudotime_dot <- ggplot(dp_data, aes(x = id, y = features.plot)) +
  geom_point(aes(size = pct.exp, color = avg.exp)) +
  scale_color_gradient2(
    low = "grey", high = "#FFA500",
    midpoint = 0,
    limits = c(0, 2.5),
    oob = scales::squish
  ) +
  scale_size(range = c(0, 6), limits = c(0, 100), name = "% expressed") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
    axis.ticks.x = element_blank()
  ) +
  labs(x = "Pseudotime bin", y = "Gene", color = "Avg expression")


ggsave(filename = "20260914_Mouse_DotPlot_Pseudotime.pdf" , plot = expression_pseudotime_dot , width = 18, height = 9, dpi =600)


write.csv(expression_pseudotime_dot$data, "S10Bmo.csv", row.names = FALSE)





### Plot By Pseudotime (Dot Plot - Features) - Human ###

features <- c('SPDEF' , 'MIF' , 
              'IFITM2' , 'SELENOP' ,
              'KRT7', 'OVGP1', 'PAX8' , "SLC1A3" , "ITGA6",
              'SOX5' , 'KLF6' , 'KRT5' , 'TP53','TP73',
              "PROM1", "FOXJ1" , "DNAH12" , "CFAP126",
              "TPPP3", "FAM183A")


# Set the active ident to Bin #
Idents(hu_Pseudotime_Lineage) <- "Bin"



dp <- DotPlot(
  hu_Pseudotime_Lineage,
  features = features,
  assay = "RNA",
  cols = c("grey", "#785AA3"),
  dot.scale = 6
)

# Extract the underlying data if you want to customize further (e.g. reorder genes, flip axes)
dp_data <- dp$data
dp_data$features.plot <- factor(dp_data$features.plot, levels = rev(features))


expression_pseudotime_dot <- ggplot(dp_data, aes(x = id, y = features.plot)) +
  geom_point(aes(size = pct.exp, color = avg.exp)) +
  scale_color_gradient2(
    low = "grey", high = "#785AA3",
    midpoint = 0,
    limits = c(0, 2.5),
    oob = scales::squish
  ) +
  scale_size(range = c(0, 6), limits = c(0, 100), name = "% expressed") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
    axis.ticks.x = element_blank()
  ) +
  labs(x = "Pseudotime bin", y = "Gene", color = "Avg expression")


ggsave(filename = "20260914_Human_DotPlot_Pseudotime.pdf" , plot = expression_pseudotime_dot , width = 18, height = 9, dpi =600)


write.csv(expression_pseudotime_dot$data, "S10Bhu.csv", row.names = FALSE)


#### Supp Figure 10C-E ####

species_colors <- c("Mouse" = "#FFA500", "Human" = "#785AA3")
n_bins <- 40



## Define a function to plot any gene pair between species with corr ##

plot_gene_pair <- function(mo_gene, hu_gene, gene_label,
                           mo_obj = mo_Pseudotime_Lineage,
                           hu_obj = hu_Pseudotime_Lineage) {
  
  ## MOUSE ##
  mo_expr <- GetAssayData(mo_obj, assay = "RNA", slot = "data")[mo_gene, ]
  df_mo <- data.frame(
    cell = names(mo_expr),
    pseudotime = mo_obj$Pseudotime_Adj,
    expression = as.numeric(mo_expr),
    species = "Mouse",
    gene_label = gene_label
  )
  
  ## HUMAN ##
  hu_expr <- GetAssayData(hu_obj, assay = "RNA", slot = "data")[hu_gene, ]
  df_hu <- data.frame(
    cell = names(hu_expr),
    pseudotime = hu_obj$Pseudotime_Adj,
    expression = as.numeric(hu_expr),
    species = "Human",
    gene_label = gene_label
  )
  
  df_mo$z <- as.numeric(scale(df_mo$expression))
  df_hu$z <- as.numeric(scale(df_hu$expression))
  
  df_combined <- rbind(df_mo, df_hu) %>%
    filter(!is.na(pseudotime)) %>%
    group_by(species) %>%
    mutate(pseudotime_scaled = (pseudotime - min(pseudotime)) / (max(pseudotime) - min(pseudotime))) %>%
    ungroup()
  
  df_binned <- df_combined %>%
    group_by(species) %>%
    mutate(pt_bin = ntile(pseudotime_scaled, n_bins)) %>%
    ungroup()
  
  bin_summary <- df_binned %>%
    group_by(species, pt_bin) %>%
    summarize(
      mean_z = mean(z, na.rm = TRUE),
      mean_pt = mean(pseudotime_scaled, na.rm = TRUE),
      n_cells = n(),
      .groups = "drop"
    )
  
  ## Pearson correlation between matched bins (base R merge, no pivot_wider) ##
  mo_bins <- bin_summary %>% filter(species == "Mouse") %>% select(pt_bin, Mouse = mean_z)
  hu_bins <- bin_summary %>% filter(species == "Human") %>% select(pt_bin, Human = mean_z)
  bin_wide <- merge(mo_bins, hu_bins, by = "pt_bin")
  bin_wide <- bin_wide[!is.na(bin_wide$Mouse) & !is.na(bin_wide$Human), ]
  
  cor_res <- cor.test(bin_wide$Mouse, bin_wide$Human, method = "pearson")
  
  r_label <- paste0("r = ", round(cor_res$estimate, 2))
  
  ## Plot ##
  p <- ggplot(bin_summary, aes(x = pt_bin, y = mean_z, color = species, fill = species)) +
    geom_point(alpha = 0.4) +
    geom_smooth(method = "loess", span = 0.5, se = TRUE, linewidth = 1.5,
                fill = "grey50", alpha = 0.3) +
    scale_color_manual(values = species_colors, breaks = c("Mouse", "Human")) +
    scale_fill_manual(values = species_colors, breaks = c("Mouse", "Human")) +
    theme_classic() +
    labs(x = "Pseudotime (equal-frequency bins)", y = "Mean z-scored expression",
         title = gene_label, color = "Species", fill = "Species") +
    annotate("text", x = -Inf, y = Inf, label = r_label,
             hjust = -0.1, vjust = 1.5, size = 4, fontface = "italic")
  
  return(list(plot = p, cor = cor_res, bin_summary = bin_summary))
}



## All Genes to Comapre ##

hu_genes <- c('S100A16',  #Secretory_Corr
              'PAX8', #Literature Stem
              'MIR100HG', #Stem Ad Mo
              'KRT5', #hu Prog adj4
              'NELL2', #PreCil Adj Hu
              'MMP8', #PreCil Adj Mo
              'TP73', #Cilia 2 lit
              'FAM183A' #Cilia 2 Corr

)


mo_genes <- c('S100a16',  #Secretory_Corr
              'Pax8',    #Literature Stem
              'Mir100hg', #Stem Adj Mo
              'Krt5', #hu Prog adj4
              'Nell2',#PreCil Adj Hu
              'Mmp8', #PreCil Adj Mo
              'Trp73', #Lit Cilia
              'Fam183b' #Cilia 2 Corr
              
)           


gene_pairs <- data.frame(
  mo_gene = mo_genes,
  hu_gene = hu_genes,
  gene_label = hu_genes,
  stringsAsFactors = FALSE
)

results_list <- list()

for (i in seq_len(nrow(gene_pairs))) {
  g <- gene_pairs[i, ]
  
  result <- tryCatch({
    plot_gene_pair(mo_gene = g$mo_gene, hu_gene = g$hu_gene, gene_label = g$gene_label)
  }, error = function(e) {
    message("Skipping ", g$gene_label, ": ", e$message)
    NULL
  })
  
  if (!is.null(result)) {
    results_list[[g$gene_label]] <- result
    print(result$plot)   # display each plot as it's generated
  }
}



output_dir <- "Fig10c-e_corr_pseudotime_mo_hu_gene_plots"
dir.create(output_dir, showWarnings = FALSE)



for (g in names(results_list)) {
  # Clean gene name for use as filename (replace "/" and spaces)
  safe_name <- gsub("[/ ]", "_", g)
  filename <- file.path(output_dir, paste0(safe_name, "_pseudotime_mo_hu_corr.pdf"))
  
  ggsave(filename, plot = results_list[[g]]$plot, width = 7, height = 5, device = "pdf")
}


all_bin_data <- bind_rows(
  lapply(names(results_list), function(g) {
    results_list[[g]]$bin_summary %>%
      mutate(gene = g)
  })
)

## Export to CSV ##
write.csv(
  all_bin_data,
  file = "SFig10CDE_All_Genes_Pseudotime_Binned_Data.csv",
  row.names = FALSE
)

#### Supp Figure 10F ####


### Plot By Pseudotime (Dot Plot - Features) - Human ###

features <- c('KRT7' , 
              'ROBO1' , 'PLA2R1' , 
              'FOXJ1' 
)


# Set the active ident to Bin #
Idents(hu_Pseudotime_Lineage) <- "Bin"



dp <- DotPlot(
  hu_Pseudotime_Lineage,
  features = features,
  assay = "RNA",
  cols = c("grey", "#785AA3"),
  dot.scale = 6
)

# Extract the underlying data if you want to customize further (e.g. reorder genes, flip axes)
dp_data <- dp$data
dp_data$features.plot <- factor(dp_data$features.plot, levels = rev(features))


expression_pseudotime_dot <- ggplot(dp_data, aes(x = id, y = features.plot)) +
  geom_point(aes(size = pct.exp, color = avg.exp)) +
  scale_color_gradient2(
    low = "grey", high = "#785AA3",
    midpoint = 0,
    limits = c(0, 2.5),
    oob = scales::squish
  ) +
  scale_size(range = c(0, 6), limits = c(0, 100), name = "% expressed") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
    axis.ticks.x = element_blank()
  ) +
  labs(x = "Pseudotime bin", y = "Gene", color = "Avg expression")


ggsave(filename = "SFig10F_Human_DotPlot_Pseudotime_Analogs.pdf" , plot = expression_pseudotime_dot , width = 15, height = 5, dpi =600)



#### Supp Figure 10G ####

### Plot By Pseudotime (Dot Plot - Features) - Human ###

features <- c('YAP1' , 'WWTR1',
              'TRPV4' , 
              'PIEZO1' , 'PIEZO2'
)


# Set the active ident to Bin #
Idents(hu_Pseudotime_Lineage) <- "Bin"



dp <- DotPlot(
  hu_Pseudotime_Lineage,
  features = features,
  assay = "RNA",
  cols = c("grey", "#785AA3"),
  dot.scale = 6
)

# Extract the underlying data if you want to customize further (e.g. reorder genes, flip axes)
dp_data <- dp$data
dp_data$features.plot <- factor(dp_data$features.plot, levels = rev(features))


expression_pseudotime_dot <- ggplot(dp_data, aes(x = id, y = features.plot)) +
  geom_point(aes(size = pct.exp, color = avg.exp)) +
  scale_color_gradient2(
    low = "grey", high = "#785AA3",
    midpoint = 0,
    limits = c(0, 2.5),
    oob = scales::squish
  ) +
  scale_size(range = c(0, 6), limits = c(0, 100), name = "% expressed") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
    axis.ticks.x = element_blank()
  ) +
  labs(x = "Pseudotime bin", y = "Gene", color = "Avg expression")


ggsave(filename = "20261130_Human_DotPlot_Pseudotime_Mechano.pdf" , plot = expression_pseudotime_dot , width = 15, height = 5, dpi =600)




write.csv(expression_pseudotime_dot$data, "S10G.csv", row.names = FALSE)


