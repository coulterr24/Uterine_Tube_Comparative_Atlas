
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



#### Load Objects ####

HQ_Cells <- readRDS(file = "20241212_FT_Healthy_Cells_Final.rds", refhook = NULL)


FT_Named <- RenameIdents(HQ_Cells, 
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


#### Supp Figure 4A ####

FT_Named$Source <- factor(
  FT_Named$Source, 
  levels = c("Nikitin", "Dinh", 
             "Ulrich", 'Lengyel')
)

oranges <- c("#FEB24C", "#FD8D3C")
deeper_reds <- c("#A50F15", "#67000D", "#FC4E2A", "#E31A1C")
green <- "#06402b"
blues <- c("#3182BD", "#08519C", "#6BAED6",  "#6A5ACD")
greens <- c("#005824", "#238B45", "#41AE76", "#66C2A4", 
            "#228B22","#98fb98", "#2CFF05" , "#7FFFD4",
            "#CCFF00")


# Combine the colors into one vector
colors <- c(oranges, deeper_reds, green, blues, greens)




table <- table(FT_Named@meta.data$Source ,
               FT_Named@active.ident)    # Create a table of counts

IDs = c("Fibroblast 1",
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
        "Mast")

df <- data.frame(table) 


Source <- ggplot(data = df,                # Dataset to use for plot.  Needs to be a data.frame  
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
        axis.text.y = element_text(color = 'black', hjust = 1)) 


ggsave(filename = "FigS4a_all_cell_human_source_dist.pdf", plot = Source, width = 10, height = 14, dpi = 600)


#### Supp Figure 4B ####

source_cols <- c('#956ED8' , '#FF6902' , '#639F55' , '#FDD037'  )

# UMAP 
source_groups <- DimPlot(object = FT_Named, 
        cols = source_cols,
        reduction = 'umap', 
        group.by = "Source", 
        repel = TRUE, 
        label = F, 
        pt.size = 0.0001, 
        label.size = 5,
        raster = F,
        shuffle = T) + 
  labs(title = 'Colored by Cluster')

ggsave(filename = "20260721_human_source_group_UMAP.pdf", plot = source_groups, width = 10, height = 10, dpi = 600)


#### Supp Figure 4C ####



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

table <- table(FT_Named@meta.data$Samples ,
               FT_Named@active.ident)    # Create a table of counts

IDs = c("Fibroblast 1",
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
        "Mast")

df <- data.frame(table) 


Sample <- ggplot(data = df,                # Dataset to use for plot.  Needs to be a data.frame  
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
        axis.text.y = element_text(color = 'black', hjust = 1)) 


ggsave(filename = "FigS4c_all_cell_human_source_dist.pdf", plot = Sample, width = 10, height = 14, dpi = 600)



#### Supp Figure 4D ####

sample_cols <- c('#AC8FDF', '#8D63D1', '#7B49CC', '#6332B0', 
                 '#502993', '#3A1E6B',
                 '#FFA366', '#FF8E42', '#FF7A1F', '#F86400', 
                 '#D75700', '#B34601', '#8E3900', '#6A2B00',
                 '#74B362', '#558D4E', '#336938', '#123F20',
                 '#FCD345', '#FBCB21', '#F6C103', '#D4A404', 
                 '#AF8904')

sample_groups <- DimPlot(object = FT_Named, 
                         cols = sample_cols,
                         reduction = 'umap', 
                         group.by = "Samples", 
                         repel = TRUE, 
                         label = F, 
                         pt.size = 0.0001, 
                         label.size = 5,
                         raster = F,
                         shuffle = T) + 
  labs(title = 'Colored by Cluster')


ggsave(filename = "FigS4d_human_sample_group_UMAP.pdf", plot = sample_groups, width = 10, height = 10, dpi = 600)

#### Supp Figure 4E ####


FT_Named$Sample.ID <- factor(
  FT_Named$Sample.ID, 
  levels = c('D33','P33','D34','P34','D35','P35','D36','P36','D37',
             'P37','D38','P38',
             'p1','p2','p3','p4','p5l','p5r','p6f','p6a','p6i',
             'p7','p7f','p8',
             'FT1f','FT1a','FT1i','FT2f','FT2a','FT2i','FT3f','FT3a',
             'FT3i','FT4',
             'D3I','D3A','D3F','D4I','D4F','D5I','D5A','D5F','D6I',
             'D6A', 'D6F','D7A','D7F'
  ))


table <- table(FT_Named@meta.data$Sample.ID ,
               FT_Named@active.ident)    # Create a table of counts

IDs = c("Fibroblast 1",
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
        "Mast")

df <- data.frame(table) 



sample_ID <- ggplot(data = df,                # Dataset to use for plot.  Needs to be a data.frame  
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

ggsave(filename = "FigS4e_cell_human_sample_ID_dist.pdf", plot = sample_ID, width = 10, height = 14, dpi = 600)


write.csv(sample_ID$data, "S4e.csv", row.names = FALSE)


#### Supp Figure 4F ####


FT_Named$age_group <- cut(FT_Named$Age,
                          breaks = c(-Inf, 45, 55, Inf),
                          labels = c("Pre-Menopause", "Peri-Menopause", "Menopause"),
                          right = TRUE)

FT_Named$age_group <- factor(FT_Named$age_group, levels = c("Pre-Menopause", "Peri-Menopause", "Menopause"))


FT_Named$cells <- FT_Named@active.ident

prop_df <- FetchData(FT_Named, vars = c("cells","Location", "Preservation", "age_group","Source","Sample.ID","Process")) %>%
  bind_cols(celltype = Idents(FT_Named)) %>%
  dplyr::count(cells , Location, Preservation, age_group, Source, Sample.ID , Process) %>%
  group_by(Sample.ID) %>%
  mutate(prop = n / sum(n))

##Check ##
prop_df %>%
  group_by(Sample.ID) %>%
  summarise(total = sum(prop))


library(speckle)
library(limma)

# design matrix incorporating multiple covariates
x <- propeller(clusters = Idents(FT_Named),
          sample = FT_Named$Sample.ID,
          group = FT_Named$Source)          # primary variable of interest
          #covariates = FT_Named[[c("Preservation","age_group")]])

all(res$FDR >= res$P.Value)

source_cols <- c('#956ED8' , '#FF6902' , '#639F55' , '#FDD037'  )

source_props <- prop_df %>%
  ggplot(aes(x = Source, y = prop, fill = Source)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, color = "black", linewidth = 0.4) +
  geom_jitter(width = 0.15, size = 1.5, color = "black", alpha = .6) +
  facet_wrap(~ cells, scales = "free_y") +
  scale_fill_manual(values = source_cols) +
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


ggsave(filename = "FigS4f_proportion_variability_by_source.pdf", plot = source_props, width = 14, height = 10, dpi = 600)

source_summary <- prop_df %>%
  group_by(cells, Source) %>%
  summarise(
    Mean = mean(prop, na.rm = TRUE),
    SD = sd(prop, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  )

write.csv(source_summary, "S4F.csv", row.names = FALSE)

#### Supp Figure 4G ####

res <- propeller(clusters = Idents(FT_Named),
                 sample = FT_Named$Sample.ID,
                 group = FT_Named$Source)  # Location has 4 levels

res$celltype <- rownames(res)


all(res$FDR >= res$P.Value)



propeller_results <- ggplot(res, aes(x = reorder(celltype, -log10(FDR)), y = -log10(FDR))) +
  geom_col(aes(fill = FDR < 0.05)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  coord_flip() +
  scale_fill_manual(values = c("grey70", "firebrick")) +
  theme_minimal() +
  labs(x = NULL, y = "-log10(FDR)", fill = "FDR < 0.05")

ggsave(filename = "SFig4g_proportion_variability_by_source_propeller_FDR.pdf", plot = propeller_results, width = 8, height = 12, dpi = 600)


propeller_results$data

#### Supp Figure 4H ####


Idents(FT_Named) <- "Location"
Regional <- subset(FT_Named, idents = c("Isthmus","Ampulla","Fimbria"))

Idents(Regional) <- "seurat_clusters"
Regional <- RenameIdents(Regional, 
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
Regional@active.ident <- factor(x = Regional@active.ident, 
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
Regional$Location <- factor(Regional$Location, levels = c('Isthmus', 'Ampulla', 'Fimbria'))



prop_df <- FetchData(Regional, vars = c("cells","Location", "Preservation", "age_group","Source","Sample.ID","Process")) %>%
  bind_cols(celltype = Idents(Regional)) %>%
  dplyr::count(cells , Location, Preservation, age_group, Source, Sample.ID , Process) %>%
  group_by(Sample.ID) %>%
  mutate(prop = n / sum(n))

## Check All Are Equal to 1 ##
prop_df %>%
  group_by(Sample.ID) %>%
  summarise(total = sum(prop))


prop_df <- prop_df %>%
  mutate(Location = factor(Location, levels = c('Isthmus', 'Ampulla', 'Fimbria')))

loc_colors <- c('#A1DBA1' , '#D9B388' , '#D488C5')


location_prop <- prop_df %>%
  ggplot(aes(x = Location, y = prop, fill = Location)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, color = "black", linewidth = 0.4) +
  geom_jitter(width = 0.15, size = 1.5, color = "black", alpha = .6) +
  facet_wrap(~ cells, scales = "free_y") +
  scale_fill_manual(values = loc_colors) +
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

ggsave(filename = "FigS4h_proportion_variability_by_location.pdf", plot = location_prop, width = 14, height = 10, dpi = 600)


source_summary <- prop_df %>%
  group_by(cells, Location) %>%
  summarise(
    Mean = mean(prop, na.rm = TRUE),
    SD = sd(prop, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  )

write.csv(source_summary, "S4H.csv", row.names = FALSE)

### Propeller ###


res <- propeller(clusters = Regional$cells,
                 sample = Regional$Sample.ID,
                 group = Regional$Location)  # Location has 3 levels


res$celltype <- rownames(res)

table(Regional$cells, Regional$Location)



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

propeller_results$data

ggsave(filename = "20260915_proportion_variability_by_location_propeller_FDR.pdf", plot = propeller_results, width = 8, height = 12, dpi = 600)


res1 <- propeller(
  clusters = Idents(Regional),
  sample = Regional$Sample.ID,
  group = Regional$Location
)


#### Supp Figure 4I ####


Idents(Regional) <- "Location"
Fimbria <- subset(Regional, idents = c("Fimbria"))

Idents(Fimbria) <- "cells"

Fimbria@active.ident <- factor(x = Fimbria@active.ident, 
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



prop_df <- FetchData(Fimbria, vars = c("cells","Location", "Preservation", "age_group","Source","Sample.ID","Process")) %>%
  bind_cols(celltype = Idents(Fimbria)) %>%
  dplyr::count(cells , Location, Preservation, age_group, Source, Sample.ID , Process) %>%
  group_by(Sample.ID) %>%
  mutate(prop = n / sum(n))

##Check ##
prop_df %>%
  group_by(Sample.ID) %>%
  summarise(total = sum(prop))


age_cols <- c('#2D90F8' , '#DB85E0' , '#FF000C')


age_prop <- prop_df %>%
  ggplot(aes(x = age_group, y = prop, fill = age_group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, color = "black", linewidth = 0.4) +
  geom_jitter(width = 0.15, size = 1.5, color = "black", alpha = .6) +
  facet_wrap(~ cells, scales = "free_y") +
  scale_fill_manual(values = age_cols) +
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



ggsave(filename = "SFig4i_proportion_variability_by_age.pdf", plot = age_prop, width = 14, height = 10, dpi = 600)


source_summary <- prop_df %>%
  group_by(cells, age_group) %>%
  summarise(
    Mean = mean(prop, na.rm = TRUE),
    SD = sd(prop, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  )

write.csv(source_summary, "S4I.csv", row.names = FALSE)

### Propeller ###


setdiff(levels(Idents(Fimbria)), unique(as.character(Idents(Fimbria))))
Idents(Fimbria) <- droplevels(Idents(Fimbria))

res <- propeller(clusters = Idents(Fimbria),
                 sample = Fimbria$Sample.ID,
                 group = Fimbria$age_group)  # Location has 3 levels


res$celltype <- rownames(res)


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

ggsave(filename = "20260915_proportion_variability_by_age_propeller_FDR.pdf", plot = propeller_results, width = 8, height = 12, dpi = 600)



