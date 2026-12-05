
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


##### Load All Objects ####


## All Mouse ##

Mouse_HQ_Cells <- readRDS(file = "20220805_Mouse_HQ_Cells.rds" , refhook = NULL)

UT_Named <- RenameIdents(Mouse_HQ_Cells, 
                         '0' = "Fibroblast 1", 
                         '1' = "Fibroblast 2", 
                         '2' = "Secretory Epithelial",
                         '3' = "Stem-like Epithelial", 
                         '4' = "Fibroblast 3", 
                         '5' = "Smooth Muscle", 
                         '6' = "Ciliated Epithelial 1",
                         '7' = "Ciliated Epithelial 2",
                         '8' = "Blood Endothelial", 
                         '9' = "T-Cell", 
                         '10' = "Pericyte", 
                         '11' = "Epithelial/Fibroblast", 
                         '12' = "Macrophage", 
                         '13' = "Mesothelial", 
                         '14' = "Erythrocyte", 
                         '15' = "Lymphatic Endothelial", 
                         '16' = "Luteal")


UT_Named$cells <- UT_Named@active.ident

Idents(UT_Named) <- "Sample"

UT_Named <- subset(UT_Named, idents = c('mD1', 'mD2','mD4',
                                        'mP2', 'mP3' ,'mP4'))

Idents(UT_Named) <- "cells"

UT_Named@active.ident <- factor(x = UT_Named@active.ident, 
                                levels = 
                                  rev(c("Luteal",
                                        "Erythrocyte",
                                        "Macrophage",
                                        "T-Cell",
                                        "Mesothelial",
                                        "Epithelial/Fibroblast",
                                        "Stem-like Epithelial",
                                        "Secretory Epithelial",
                                        "Ciliated Epithelial 2",
                                        "Ciliated Epithelial 1",
                                        "Lymphatic Endothelial",
                                        "Blood Endothelial",
                                        "Pericyte",
                                        "Smooth Muscle", 
                                        "Fibroblast 3", 
                                        "Fibroblast 2", 
                                        "Fibroblast 1")))



## Distal  Mouse ##
Mouse_HQ_Cells <- readRDS(file = "20220810_Filtered_Distal_MO_Cells.rds" , refhook = NULL)

Distal_UT_Named <- RenameIdents(Mouse_HQ_Cells, 
                                '0' = "Fibroblast 1", 
                                '1' = "Fibroblast 2", 
                                '2' = "Secretory Epithelial",
                                '3' = "Smooth Muscle", 
                                '4' = "Ciliated Epithelial 1", 
                                '5' = "Fibroblast 3", 
                                '6' = "Stem-like Epithelial 1",
                                '7' = "Stem-like Epithelial 2",
                                '8' = "Ciliated Epithelial 2", 
                                '9' = "Blood Endothelial", 
                                '10' = "Pericyte", 
                                '11' = "Intermediate Epithelial", 
                                '12' = "T/NK Cell", 
                                '13' = "Epithelial/Fibroblast", 
                                '14' = "Macrophage", 
                                '15' = "Erythrocyte", 
                                '16' = "Luteal",
                                '17' = "Mesothelial",
                                '18' = "Lymph Endothelial/Epithelial") # Remove cluster due few data points and suspected doublet


Distal_UT_Named@active.ident <- factor(x = Distal_UT_Named@active.ident, 
                                       levels = c('Fibroblast 1',
                                                  'Fibroblast 2',
                                                  'Fibroblast 3',
                                                  'Smooth Muscle',
                                                  'Pericyte',
                                                  'Blood Endothelial',
                                                  'Lymph Endothelial/Epithelial',
                                                  'Epithelial/Fibroblast',
                                                  'Stem-like Epithelial 1',
                                                  'Stem-like Epithelial 2',
                                                  'Intermediate Epithelial',
                                                  'Secretory Epithelial',
                                                  'Ciliated Epithelial 1',
                                                  'Ciliated Epithelial 2',
                                                  'T/NK Cell',
                                                  'Macrophage',
                                                  'Erythrocyte',
                                                  'Mesothelial',
                                                  'Luteal'))

Distal_UT_Named <- SetIdent(Distal_UT_Named, value = Distal_UT_Named@active.ident)



Distal_UT_Named <- subset(Distal_UT_Named, 
                          idents = c('Fibroblast 1',
                                     'Fibroblast 2',
                                     'Fibroblast 3',
                                     'Smooth Muscle',
                                     'Pericyte',
                                     'Blood Endothelial',
                                     'Epithelial/Fibroblast',
                                     'Stem-like Epithelial 1',
                                     'Stem-like Epithelial 2',
                                     'Intermediate Epithelial',
                                     'Secretory Epithelial',
                                     'Ciliated Epithelial 1',
                                     'Ciliated Epithelial 2',
                                     'T/NK Cell',
                                     'Macrophage',
                                     'Erythrocyte',
                                     'Mesothelial',
                                     'Luteal'))



Fibroblasts <- c('#FF9D00' , '#FFB653' , '#FFCB9A')   # Oranges
Muscle <- c('#E55451' , '#FFB7B2') # Reds
Endothelial <- c('#8D021F')  # Reds
FiboEpi <- "#ffad77" # Reddish Brown
Epi <-c('#6E3E6E','#8A2BE2','#604791','#CCCCFF','#DA70D6','#DF73FF') # Blues/Purples
Immune <- c( "#238B45", "#7FFFD4", '#FC86AA') # Yellowish Brown
Meso <- 'darkgrey' # Pink
Lut <- "#9DCC00" # Green

colors <- c(Fibroblasts, Muscle, Endothelial, FiboEpi, Epi, Immune, Meso, Lut)




## Mouse Distal Epi ##
Mo_Epi <- readRDS(file = "20220817_Mouse_Distal_Epi_Cells.rds" , refhook =  NULL)

Mo_Epi_Named <- RenameIdents(Mo_Epi, 
                             '0' = "Spdef+ Secretory", 
                             '1' = "Slc1a3+ Stem/Progenitor", 
                             '2' = "Cebpdhigh/Foxj1- Progenitor",
                             '3' = "Ciliated 1", 
                             '4' = "Ciliated 2", 
                             '5' = "Pax8low/Prom1+ Cilia-forming", 
                             '6' = "Fibroblast-like",
                             '7' = "Slc1a3med/Sox9+ Cilia-forming",
                             '8' = "Selenop+/Gstm2high Secretory")

Mo_Epi_Named@active.ident <- factor(x = Mo_Epi_Named@active.ident, levels = c( c("Spdef+ Secretory",
                                                                                 "Selenop+/Gstm2high Secretory",
                                                                                 "Slc1a3+ Stem/Progenitor",
                                                                                 "Cebpdhigh/Foxj1- Progenitor",
                                                                                 "Slc1a3med/Sox9+ Cilia-forming",
                                                                                 "Pax8low/Prom1+ Cilia-forming", 
                                                                                 "Fibroblast-like",
                                                                                 "Ciliated 1",
                                                                                 "Ciliated 2")))




Mo_Epi_Named <- subset(Mo_Epi_Named, 
                       idents = c("Spdef+ Secretory",
                                  "Selenop+/Gstm2high Secretory",
                                  "Slc1a3+ Stem/Progenitor",
                                  "Cebpdhigh/Foxj1- Progenitor",
                                  "Slc1a3med/Sox9+ Cilia-forming",
                                  "Pax8low/Prom1+ Cilia-forming", 
                                  "Ciliated 1",
                                  "Ciliated 2"))


#### Supp Figure 5A ####

Distal_UT_Named$Sample <- factor(
  Distal_UT_Named$Sample, 
  levels = c("mD1", "mD2", "mD4")
)


table <- table(Distal_UT_Named@meta.data$Sample ,
               Distal_UT_Named@active.ident)    # Create a table of counts

IDs = c('Fibroblast 1',
        'Fibroblast 2',
        'Fibroblast 3',
        'Smooth Muscle',
        'Pericyte',
        'Blood Endothelial',
        'Epithelial/Fibroblast',
        'Stem-like Epithelial 1',
        'Stem-like Epithelial 2',
        'Intermediate Epithelial',
        'Secretory Epithelial',
        'Ciliated Epithelial 1',
        'Ciliated Epithelial 2',
        'T/NK Cell',
        'Macrophage',
        'Erythrocyte',
        'Mesothelial',
        'Luteal')

df <- data.frame(table) 

sample <- ggplot(data = df,                # Dataset to use for plot.  Needs to be a data.frame  
                 aes(x = Var1,              # Variable to plot on the x-axis
                     y = Freq,              # Variable to plot on the y-axis
                     fill = factor(Var2,    # Variable to fill the bars
                                   levels = IDs))) + # Order of the stacked bars
  theme_classic() +               # ggplot2 theme
  # Bar plot
  geom_bar(position = 'fill',     # Position of bars.  Fill means the bars are stacked.
           stat = "identity",     # Height of bars represent values in the data
           size = 1) +            # Size of bars
  # Color scheme
  scale_fill_manual("Location", IDs,
                    values = colors)+
  labs(x = NULL,                     # x-axis label
       y = "Fraction of Cells") +    # y-axis label
  theme(text = element_text(size = 15),                                      # Text size throughout the plot
        axis.text.x = element_text(color = 'black', angle = 60, hjust = 1, size = 11),    # Text color, angle, and horizontal adjustment on x-axis 
        axis.text.y = element_text(color = 'black', hjust = 1))              # Text color and horizontal adjustment on y-axis


ggsave(filename = "FigS5a_mouse_sample_dist.pdf", plot = sample, width = 10, height = 14, dpi = 600)



#### Supp Figure 5B ####


sample_split <- DimPlot(object = Distal_UT_Named, 
                        cols = colors,
                        reduction = 'umap', 
                        split.by = "Sample", 
                        repel = TRUE, 
                        label = F, 
                        pt.size = 0.2, 
                        label.size = 5,
                        raster = F,
                        shuffle = T) + 
  labs(title = 'Colored by Cluster')

ggsave(filename = "FigS5b_mouse_sample_split_UMAP.jpg", plot = sample_split, width = 18, height = 6, dpi = 600)



#### Supp Figure 5C ####


Mo_Epi_Named$Sample <- factor(
  Mo_Epi_Named$Sample, 
  levels = c("mD1", "mD2", "mD4")
)


table <- table(Mo_Epi_Named@meta.data$Sample ,
               Mo_Epi_Named@active.ident)    # Create a table of counts

IDs = c("Spdef+ Secretory",
        "Selenop+/Gstm2high Secretory",
        "Slc1a3+ Stem/Progenitor",
        "Cebpdhigh/Foxj1- Progenitor",
        "Slc1a3med/Sox9+ Cilia-forming",
        "Pax8low/Prom1+ Cilia-forming", 
        "Ciliated 1",
        "Ciliated 2")

colors <- c("#B20224", #1
            "#F28D86", #2
            '#00A1C6',
            '#35EFEF',
            "#2188F7", #3
            "#EA68E1", #4
            "#A374B5", #8
            "#9000C6") #9

df <- data.frame(table) 

sample <- ggplot(data = df,                # Dataset to use for plot.  Needs to be a data.frame  
                 aes(x = Var1,              # Variable to plot on the x-axis
                     y = Freq,              # Variable to plot on the y-axis
                     fill = factor(Var2,    # Variable to fill the bars
                                   levels = IDs))) + # Order of the stacked bars
  theme_classic() +               # ggplot2 theme
  # Bar plot
  geom_bar(position = 'fill',     # Position of bars.  Fill means the bars are stacked.
           stat = "identity",     # Height of bars represent values in the data
           size = 1) +            # Size of bars
  # Color scheme
  scale_fill_manual("Location", IDs,
                    values = colors)+
  labs(x = NULL,                     # x-axis label
       y = "Fraction of Cells") +    # y-axis label
  theme(text = element_text(size = 15),                                      # Text size throughout the plot
        axis.text.x = element_text(color = 'black', angle = 60, hjust = 1, size = 11),    # Text color, angle, and horizontal adjustment on x-axis 
        axis.text.y = element_text(color = 'black', hjust = 1))              # Text color and horizontal adjustment on y-axis


ggsave(filename = "FigS5c_mouse_epi_sample_dist.pdf", plot = sample, width = 10, height = 14, dpi = 600)

sample$data

#### Supp Figure 5D ####


sample_split <- DimPlot(object = Mo_Epi_Named, 
                        cols = colors,
                        reduction = 'umap', 
                        split.by = "Sample", 
                        repel = TRUE, 
                        label = F, 
                        pt.size = 0.7, 
                        label.size = 5,
                        raster = F,
                        shuffle = T) + 
  labs(title = 'Colored by Cluster')

ggsave(filename = "20260915_mouse_epi_sample_split_UMAP.jpg", plot = sample_split, width = 18, height = 6, dpi = 600)


#### Supp Figure 5E ####



Distal_UT_Named$MT_Group <- cut(Distal_UT_Named$percent.mt,
                                breaks = c(-Inf, 10, 20, Inf),
                                labels = c("10%", "20%", "30%"),
                                right = TRUE)


table <- table(Distal_UT_Named@active.ident ,
               Distal_UT_Named@meta.data$MT_Group)    # Create a table of counts

IDs = c("30%", "20%", "10%")

colors <-  c('darkred', 'red' ,'grey')

df <- data.frame(table) 

MT_Group <- ggplot(data = df,                # Dataset to use for plot.  Needs to be a data.frame  
                   aes(x = Var1,              # Variable to plot on the x-axis
                       y = Freq,              # Variable to plot on the y-axis
                       fill = factor(Var2,    # Variable to fill the bars
                                     levels = IDs))) + # Order of the stacked bars
  theme_classic() +               # ggplot2 theme
  # Bar plot
  geom_bar(position = 'fill',     # Position of bars.  Fill means the bars are stacked.
           stat = "identity",     # Height of bars represent values in the data
           size = 1) +            # Size of bars
  # Color scheme
  scale_fill_manual("Location", IDs,
                    values = colors)+
  labs(x = NULL,                     # x-axis label
       y = "Fraction of Cells") +    # y-axis label
  theme(text = element_text(size = 15),                                      # Text size throughout the plot
        axis.text.x = element_text(color = 'black', angle = 60, hjust = 1, size = 11),    # Text color, angle, and horizontal adjustment on x-axis 
        axis.text.y = element_text(color = 'black', hjust = 1))              # Text color and horizontal adjustment on y-axis

ggsave(filename = "FigS5e_mouse_all_MT_group_sample_dist.pdf", plot = MT_Group, width = 10, height = 14, dpi = 600)



#### Supp Figure 5F ####


Mo_Epi_Named$MT_Group <- cut(Mo_Epi_Named$percent.mt,
                             breaks = c(-Inf, 10, 20, Inf),
                             labels = c("10%", "20%", "30%"),
                             right = TRUE)


table <- table(Mo_Epi_Named@active.ident ,
               Mo_Epi_Named@meta.data$MT_Group)    # Create a table of counts

IDs = c("30%", "20%", "10%")

colors <-  c('darkred', 'red' ,'grey')

df <- data.frame(table) 

MT_Group <- ggplot(data = df,                # Dataset to use for plot.  Needs to be a data.frame  
                   aes(x = Var1,              # Variable to plot on the x-axis
                       y = Freq,              # Variable to plot on the y-axis
                       fill = factor(Var2,    # Variable to fill the bars
                                     levels = IDs))) + # Order of the stacked bars
  theme_classic() +               # ggplot2 theme
  # Bar plot
  geom_bar(position = 'fill',     # Position of bars.  Fill means the bars are stacked.
           stat = "identity",     # Height of bars represent values in the data
           size = 1) +            # Size of bars
  # Color scheme
  scale_fill_manual("Location", IDs,
                    values = colors)+
  labs(x = NULL,                     # x-axis label
       y = "Fraction of Cells") +    # y-axis label
  theme(text = element_text(size = 15),                                      # Text size throughout the plot
        axis.text.x = element_text(color = 'black', angle = 60, hjust = 1, size = 11),    # Text color, angle, and horizontal adjustment on x-axis 
        axis.text.y = element_text(color = 'black', hjust = 1))              # Text color and horizontal adjustment on y-axis

ggsave(filename = "FigS5f_mouse_epi_MT_group_sample_dist.pdf", plot = MT_Group, width = 10, height = 14, dpi = 600)

MT_Group$data

#### Supp Figure 5G ####



### Prepare Mouse Pseudotime ###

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

mo_Epi_Named@active.ident <- factor(x = mo_Epi_Named@active.ident, 
                                    levels = c( c("Slc1a3+ Stem/Progenitor",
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


scaled_mo_Pseudotime_Lineage <- mo_Pseudotime_Lineage


scaled_mo_Pseudotime_Lineage@reductions$phate@cell.embeddings <- 
  scaled_mo_Pseudotime_Lineage@reductions$phate@cell.embeddings*100

mo_Pseudotime_Lineage$MT_Group <- cut(mo_Pseudotime_Lineage$percent.mt,
                                      breaks = c(-Inf, 10, 20, Inf),
                                      labels = c("10%", "20%", "30%"),
                                      right = TRUE)


bins <- cut_number(mo_Pseudotime_Lineage@meta.data$Pseudotime_Adj , 40) # Evenly distribute bins 

mo_Pseudotime_Lineage@meta.data$Bin <- bins # Metadata for Bins



table <- table(mo_Pseudotime_Lineage@meta.data$Bin ,
               mo_Pseudotime_Lineage@meta.data$MT_Group)    # Create a table of counts

IDs = c("30%", "20%", "10%")

colors <-  c('darkred', 'red' ,'grey')

df <- data.frame(table) 

MT_Group <- ggplot(data = df,                # Dataset to use for plot.  Needs to be a data.frame  
                   aes(x = Var1,              # Variable to plot on the x-axis
                       y = Freq,              # Variable to plot on the y-axis
                       fill = factor(Var2,    # Variable to fill the bars
                                     levels = IDs))) + # Order of the stacked bars
  theme_classic() +               # ggplot2 theme
  # Bar plot
  geom_bar(position = 'fill',     # Position of bars.  Fill means the bars are stacked.
           stat = "identity",     # Height of bars represent values in the data
           size = 1) +            # Size of bars
  # Color scheme
  scale_fill_manual("Location", IDs,
                    values = colors)+
  labs(x = NULL,                     # x-axis label
       y = "Fraction of Cells") +    # y-axis label
  theme(text = element_text(size = 15),                                      # Text size throughout the plot
        axis.text.x = element_text(color = 'black', angle = 60, hjust = 1, size = 11),    # Text color, angle, and horizontal adjustment on x-axis 
        axis.text.y = element_text(color = 'black', hjust = 1))              # Text color and horizontal adjustment on y-axis

ggsave(filename = "FigS5g_mouse_epi_pseudo_MT_group_sample_dist.pdf", plot = MT_Group, width = 10, height = 14, dpi = 600)

MT_Group$data

#### Supp Figure 5H ####

library(speckle)
library(limma)

prop_df <- FetchData(UT_Named, vars = c("cells","Location", "Sample")) %>%
  bind_cols(celltype = Idents(UT_Named)) %>%
  dplyr::count(cells , Location, Sample) %>%
  group_by(Sample) %>%
  mutate(prop = n / sum(n))


all(res$FDR >= res$P.Value)

loc_cols <- c('#0256D0' , '#CE2542')


prop_df <- prop_df %>%
  mutate(Location = factor(Location, levels = c("Proximal", "Distal")))

prop_df <- na.omit(prop_df)

loc_props <- prop_df %>%
  ggplot(aes(x = Location, y = prop, fill = Location)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, color = "black", linewidth = 0.4) +
  geom_jitter(width = 0.15, size = 1.5, color = "black", alpha = .6) +
  facet_wrap(~ cells, scales = "free_y") +
  scale_fill_manual(values = loc_cols) +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.001))+
  theme_minimal(base_size = 12) +
  labs(y = "Proportion", x = NULL) +
  theme(
    legend.position = "none",
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    strip.background = element_rect(fill = "grey90", color = NA),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(filename = "FigS5h_mo_proportion_variability_by_location.pdf", plot = loc_props, width = 14, height = 10, dpi = 600)

source_summary <- prop_df %>%
  group_by(cells, Location) %>%
  summarise(
    Mean = mean(prop, na.rm = TRUE),
    SD = sd(prop, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  )

write.csv(source_summary, "S5h.csv", row.names = FALSE)


#### Supp Figure 5I  ####

res <- propeller(clusters = Idents(UT_Named),
                 sample = UT_Named$Sample,
                 group = UT_Named$Location)  # Location has 4 levels

res$celltype <- rownames(res)
sum(is.na(Idents(UT_Named)))

all(res$FDR >= res$P.Value)

propeller_results <- ggplot(res, aes(x = reorder(celltype, -log10(FDR)), y = -log10(FDR))) +
  geom_col(aes(fill = FDR < 0.05)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  coord_flip() +
  scale_fill_manual(values = c("grey70", "firebrick")) +
  theme_minimal() +
  labs(x = NULL, y = "-log10(FDR)", fill = "FDR < 0.05")+
  geom_text(
    aes(label = formatC(FDR, format = "e", digits = 2)),
    hjust = -0.2
  )

ggsave(filename = "FigS5i_mo_proportion_variability_by_location_propeller_FDR.pdf", plot = propeller_results, width = 8, height = 12, dpi = 600)

propeller_results$data

