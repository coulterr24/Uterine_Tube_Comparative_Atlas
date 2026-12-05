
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


#### Supp Figure 9A ####

## Mouse ##

rainbow20 <- c('#FF0000',
               '#FF6000',
               '#FF8000',
               '#FFA000',
               '#FFC000',
               '#FFE000',
               '#FFFF00',
               '#E0FF00',
               '#C0FF00',
               '#A0FF00',
               '#00FF00',
               '#00FFA0',
               '#00F0FF',
               '#00A0FF',
               '#0020FF',
               '#4000FF',
               '#8000FF',
               '#A000FF',
               '#C000FF',
               '#E000FF')

mo_colors = c(rev(rainbow20),rainbow20)

mo_Pseudotime_Lineage$Sample <- factor(mo_Pseudotime_Lineage$Sample, 
                                       levels = c('mD1', 
                                                  'mD2', 
                                                  'mD4'))


rainbow_pseudo <- DimPlot(mo_Pseudotime_Lineage , reduction = "phate",
                          split.by = "Sample",
                          cols = mo_colors,
                          pt.size = 0.7,
                          shuffle = TRUE,
                          seed = 0,
                          label = F,
                          group.by = "Bin")+    
  NoLegend()




ggsave(filename = "SFig9a_mo_Split_Spurce_PHATE.pdf" , plot = rainbow_pseudo , width = 18, height = 6, dpi =600)
ggsave(filename = "SFig9a_mo_Split_Spurce_PHATE.jpg" , plot = rainbow_pseudo , width = 18, height = 6, dpi =600)

#### Supp Figure 9B ####

## Human ##

colors2 <- c( "#C000FF" , "#A000FF" , "#0020FF" , "#00A0FF", '#00F0FF',"#00FFA0" , 
              "#A0FF00" , "#FFFF00" , "#FFC000" , "#FF8000" , "#FF0000",
              "#FF0000", "#FF0000", "#FF0000", "#FF0000", "#FF0000", "#FF0000",
              "#FF0000", "#FF0000", "#FF0000", "#FF0000", "#FF0000", "#FF0000",
              "#FF0000", '#FF0000',
              '#FF8000','#FFA000','#FFE000','#FFFF00','#C0FF00',
              '#A0FF00','#00FF00','#00FFA0','#00F0FF',
              '#00A0FF','#0020FF','#4000FF','#8000FF',
              '#A000FF','#C000FF')



length(colors2)


hu_Pseudotime_Lineage$Source <- factor(hu_Pseudotime_Lineage$Source, 
                                       levels = c('Nikitin', 
                                                  'Dinh', 
                                                  'Ulrich',
                                                  'Lengyel'))


rainbow_pseudo <- DimPlot(hu_Pseudotime_Lineage , reduction = "phate",
                          split.by = "Source",
                          cols = colors2,
                          pt.size = 0.7,
                          shuffle = TRUE,
                          seed = 0,
                          label = F,
                          group.by = "Bin")+    
  NoLegend()




ggsave(filename = "SFig9b_hu_Split_Source_PHATE.pdf" , plot = rainbow_pseudo , width = 24, height = 6, dpi =600)

ggsave(filename = "SFig9b_hu_Split_Source_PHATE.jpg" , plot = rainbow_pseudo , width = 24, height = 6, dpi =600)

#### Supp Figure 9C ####

## Mouse ##


sample_cols <- c('#E35F77',
                 '#D42745',
                 '#971C31')


table <- table(mo_Pseudotime_Lineage@meta.data$Bin ,
               mo_Pseudotime_Lineage@meta.data$Sample)    # Create a table of counts


df <- data.frame(table) 


IDs <- unique(mo_Pseudotime_Lineage@meta.data$Sample)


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
                    values = sample_cols)+
  labs(x = NULL,                     # x-axis label
       y = "Fraction of Cells") +    # y-axis label
  theme(text = element_text(size = 15),                                      # Text size throughout the plot
        axis.text.x = element_text(color = 'black', angle = 60, hjust = 1, size = 11),    # Text color, angle, and horizontal adjustment on x-axis 
        axis.text.y = element_text(color = 'black', hjust = 1))              # Text color and horizontal adjustment on y-axis


ggsave(filename = "SFig9c_mo_pseudotime_variability_stacked_bar_sample.pdf", plot = sample, width = 14, height = 10, dpi = 600)


#### Supp Figure 9D ####

x <- read.csv('20260723_ID_to_Samples.csv')


hu_Pseudotime_Lineage@meta.data$Samples <- x$Sample[
  match(hu_Pseudotime_Lineage@meta.data$Sample.ID , x$Sample.ID)
]

hu_Pseudotime_Lineage$Samples <- factor(
  hu_Pseudotime_Lineage$Samples, 
  levels = c('Nikitin_33', 'Nikitin_34', 'Nikitin_35', 'Nikitin_36',
             'Nikitin_37', 'Nikitin_38', 
             'Dinh_1', 'Dinh_2', 'Dinh_3', 'Dinh_4', 
             'Dinh_5', 'Dinh_6', 'Dinh_7', 'Dinh_8',
             'Ulrich_1', 'Ulrich_2', 'Ulrich_3', 'Ulrich_4',
             'Lengyel_3', 'Lengyel_4', 'Lengyel_5', 'Lengyel_6',
             'Lengyel_7' ))



sample_cols <- c('#AC8FDF', '#8D63D1', '#7B49CC', '#6332B0', 
                 '#502993', '#3A1E6B',
                 '#B34601', '#8E3900', '#6A2B00',
                 '#74B362', '#558D4E', '#336938', 
                 '#FCD345', '#FBCB21', '#F6C103', '#D4A404', 
                 '#AF8904')


hu_Pseudotime_Lineage$Samples <- droplevels(factor(hu_Pseudotime_Lineage$Samples))

table <- table(hu_Pseudotime_Lineage@meta.data$Bin ,
               hu_Pseudotime_Lineage@meta.data$Samples)    # Create a table of counts


df <- data.frame(table) 


IDs <- unique(hu_Pseudotime_Lineage@meta.data$Samples)
IDs <- IDs[order(IDs)]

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
                    values = sample_cols)+
  labs(x = NULL,                     # x-axis label
       y = "Fraction of Cells") +    # y-axis label
  theme(text = element_text(size = 15),                                      # Text size throughout the plot
        axis.text.x = element_text(color = 'black', angle = 60, hjust = 1, size = 11),    # Text color, angle, and horizontal adjustment on x-axis 
        axis.text.y = element_text(color = 'black', hjust = 1))              # Text color and horizontal adjustment on y-axis



ggsave(filename = "20260914_hu_pseudotime_variability_stacked_bar_sample.pdf", plot = sample, width = 14, height = 10, dpi = 600)


write.csv(sample$data, "S9d_mo.csv", row.names = FALSE)

#### Supp Figure 9E ####

## Mouse ##


mouse_genes <- c('Spdef' , 'Pax8' , 'Trp73' , 'Foxj1' , 'Fam183b')

mo_Pseudotime_Lineage$Source <- factor(mo_Pseudotime_Lineage$Sample, 
                                       levels = c('mD1', 
                                                  'mD2', 
                                                  'mD4'))

scaled_mo_Pseudotime_Lineage <- mo_Pseudotime_Lineage


scaled_mo_Pseudotime_Lineage@reductions$phate@cell.embeddings <- 
  scaled_mo_Pseudotime_Lineage@reductions$phate@cell.embeddings*100




for (gene in mouse_genes) {
  
  plots <- FeaturePlot(
    scaled_mo_Pseudotime_Lineage,
    reduction = "phate",
    features = gene,
    split.by = "Sample",
    pt.size = 0.7,
    combine = FALSE
  )
  
  plots <- lapply(
    plots,
    function(p) {
      p + scale_color_viridis_c(
        option = "F",
        begin = 0.4,
        end = 0.99,
        direction = -1
      )
    }
  )
  
  combined_plot <- CombinePlots(plots)
  
  ggsave(
    filename = paste0("20260914_mo_PHATE_FeaturePlot_", gene, ".jpg"),
    plot = combined_plot,
    width = 10,
    height = 6,
    dpi = 300
  )
}



#### Supp Figure 9F ####

## Human ##

human_genes <- c('SPDEF' , 'PAX8' , 'TP73' , 'FOXJ1' , 'FAM183A')

hu_Pseudotime_Lineage$Source <- factor(hu_Pseudotime_Lineage$Source, 
                                       levels = c('Nikitin', 
                                                  'Dinh', 
                                                  'Ulrich',
                                                  'Lengyel'))



for (gene in human_genes) {
  
  plots <- FeaturePlot(
    hu_Pseudotime_Lineage,
    reduction = "phate",
    features = gene,
    split.by = "Source",
    pt.size = 0.7,
    combine = FALSE
  )
  
  plots <- lapply(
    plots,
    function(p) {
      p + scale_color_viridis_c(
        option = "F",
        begin = 0.4,
        end = 0.99,
        direction = -1
      )
    }
  )
  
  combined_plot <- CombinePlots(plots)
  
  ggsave(
    filename = paste0("20260914_PHATE_FeaturePlot_", gene, ".jpg"),
    plot = combined_plot,
    width = 10,
    height = 6,
    dpi = 300
  )
}

