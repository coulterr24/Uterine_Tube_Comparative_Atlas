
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


#### Load All Objects ####


Fimb_Epi <- readRDS(file = "20250123_Distal_Epi_Cells.rds", refhook = NULL)


Fimb_Epi_Named <- RenameIdents(Fimb_Epi, 
                               '0' = "PAX8+/LGR5+ Progenitor", 
                               '1' = "KRT7+ Secretory", 
                               '2' = "CFAP299+ Ciliated",
                               '3' = "TPPP3+ Ciliated", 
                               '4' = "KRT5+ Progenitor", 
                               '5' = "APOA1+ Progenitor", 
                               '6' = "TEX14+ Progenitor",
                               '7' = "AGBL4+/MAPK8+ Pre-Ciliated",
                               '8' = "HPSE2+ Progenitor")


Fimb_Epi_Named@active.ident <- factor(x = Fimb_Epi_Named@active.ident, 
                                      levels = 
                                        c("KRT7+ Secretory", 
                                          "TEX14+ Progenitor",
                                          "HPSE2+ Progenitor",
                                          "KRT5+ Progenitor",
                                          "APOA1+ Progenitor",
                                          "PAX8+/LGR5+ Progenitor",
                                          "AGBL4+/MAPK8+ Pre-Ciliated", 
                                          "CFAP299+ Ciliated",
                                          "TPPP3+ Ciliated"))


#### Supp Figure 7A ####

Fimb_Epi_Named$Source <- factor(
  Fimb_Epi_Named$Source, 
  levels = c("Nikitin", "Dinh", 
             "Ulrich", 'Lengyel')
)

epi_cluster_cols <- c("#B20224","#F28D86","#2188F7", '#00A1C6',"#59D1AF",
                      '#35EFEF',"#EA68E1", "#A374B5", "#9000C6")

table <- table(Fimb_Epi_Named@meta.data$Source ,
               Fimb_Epi_Named@active.ident)    # Create a table of counts

df <- data.frame(table) 

IDs <- c("KRT7+ Secretory", 
         "TEX14+ Progenitor",
         "HPSE2+ Progenitor",
         "KRT5+ Progenitor",
         "APOA1+ Progenitor",
         "PAX8+/LGR5+ Progenitor",
         "AGBL4+/MAPK8+ Pre-Ciliated", 
         "CFAP299+ Ciliated",
         "TPPP3+ Ciliated")



source <- ggplot(data = df,                # Dataset to use for plot.  Needs to be a data.frame  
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
                    values = epi_cluster_cols)+
  labs(x = NULL,                     # x-axis label
       y = "Fraction of Cells") +    # y-axis label
  theme(text = element_text(size = 15),                                      # Text size throughout the plot
        axis.text.x = element_text(color = 'black', angle = 60, hjust = 1, size = 11),    # Text color, angle, and horizontal adjustment on x-axis 
        axis.text.y = element_text(color = 'black', hjust = 1))              # Text color and horizontal adjustment on y-axis

ggsave(filename = "FigS7a_epi_cell_human_source_dist.pdf", plot = source, width = 10, height = 14, dpi = 600)

source$data

#### Supp Figure 7B ####


# UMAP 

source_split <- DimPlot(object = Fimb_Epi_Named, 
                        cols = epi_cluster_cols,
                        reduction = 'umap', 
                        split.by = "Source", 
                        repel = TRUE, 
                        label = F, 
                        pt.size = 0.04, 
                        label.size = 5,
                        raster = F,
                        shuffle = T) + 
  labs(title = 'Colored by Cluster')


ggsave(filename = "FigS7b_human_source_split_epi_UMAP.pdf", plot = source_split, width = 24, height = 6, dpi = 600)


#### Supp Figure 7C ####



x <- read.csv('20260723_ID_to_Samples.csv')


Fimb_Epi_Named@meta.data$Samples <- x$Sample[
  match(Fimb_Epi_Named@meta.data$Sample.ID , x$Sample.ID)
]

Fimb_Epi_Named$Samples <- factor(
  Fimb_Epi_Named$Samples, 
  levels = c('Nikitin_33', 'Nikitin_34', 'Nikitin_35', 'Nikitin_36',
             'Nikitin_37', 'Nikitin_38', 
             'Dinh_1', 'Dinh_2', 'Dinh_3', 'Dinh_4', 
             'Dinh_5', 'Dinh_6', 'Dinh_7', 'Dinh_8',
             'Ulrich_1', 'Ulrich_2', 'Ulrich_3', 'Ulrich_4',
             'Lengyel_3', 'Lengyel_4', 'Lengyel_5', 'Lengyel_6',
             'Lengyel_7' ))


Fimb_Epi_Named$Samples <- droplevels(factor(Fimb_Epi_Named$Samples))

table <- table(Fimb_Epi_Named@meta.data$Samples ,
               Fimb_Epi_Named@active.ident)    # Create a table of counts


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
                    values = epi_cluster_cols)+
  labs(x = NULL,                     # x-axis label
       y = "Fraction of Cells") +    # y-axis label
  theme(text = element_text(size = 15),                                      # Text size throughout the plot
        axis.text.x = element_text(color = 'black', angle = 60, hjust = 1, size = 11),    # Text color, angle, and horizontal adjustment on x-axis 
        axis.text.y = element_text(color = 'black', hjust = 1))              # Text color and horizontal adjustment on y-axis


ggsave(filename = "FigS7c_epi_cell_human_sample_dist.pdf", plot = sample, width = 10, height = 14, dpi = 600)


#### Supp Figure 7D ####

sample_cols <- c('#AC8FDF', '#8D63D1', '#7B49CC', '#6332B0', 
                 '#502993', '#3A1E6B',
                 '#B34601', '#8E3900', '#6A2B00',
                 '#74B362', '#558D4E', '#336938', 
                 '#FCD345', '#FBCB21', '#F6C103', '#D4A404', 
                 '#AF8904')

sample_groups <- DimPlot(object = Fimb_Epi_Named, 
                         cols = sample_cols,
                         reduction = 'umap', 
                         group.by = "Samples", 
                         repel = TRUE, 
                         label = F, 
                         pt.size = 0.4, 
                         label.size = 5,
                         raster = F,
                         shuffle = T) + 
  labs(title = 'Colored by Cluster')


ggsave(filename = "FigS7d_human_sample_group_epi_UMAP.pdf", plot = sample_groups, width = 10, height = 10, dpi = 600)


#### Supp Figure 7E ####


library(speckle)
library(limma)

Fimb_Epi_Named$age_group <- cut(Fimb_Epi_Named$Age,
                                breaks = c(-Inf, 45, 55, Inf),
                                labels = c("Pre-Menopause", "Peri-Menopause", "Menopause"),
                                right = TRUE)

Fimb_Epi_Named$age_group <- factor(Fimb_Epi_Named$age_group, levels = c("Pre-Menopause", "Peri-Menopause", "Menopause"))


Fimb_Epi_Named$cells <- Fimb_Epi_Named@active.ident

prop_df <- FetchData(Fimb_Epi_Named, vars = c("cells","Location", "Preservation", "age_group","Source","Sample.ID","Process")) %>%
  bind_cols(celltype = Idents(Fimb_Epi_Named)) %>%
  dplyr::count(cells , Location, Preservation, age_group, Source, Sample.ID , Process) %>%
  group_by(Sample.ID) %>%
  mutate(prop = n / sum(n))



##Check all sum to 1 ##
prop_df %>%
  group_by(Sample.ID) %>%
  summarise(total = sum(prop))

source_cols <- c('#956ED8' , '#FF6902' , '#639F55' , '#FDD037'  )

prop_df <- prop_df %>%
  mutate(Source = factor(Source, levels = c("Nikitin", "Dinh", "Ulrich", "Lengyel")))

source_epi_prop <- prop_df %>%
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

ggsave(filename = "FigS7E_Epi_proportion_variability_by_source.pdf", plot = source_epi_prop, width = 14, height = 10, dpi = 600)


source_summary <- prop_df %>%
  group_by(cells, Source) %>%
  summarise(
    Mean = mean(prop, na.rm = TRUE),
    SD = sd(prop, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  )

write.csv(source_summary, "S7E.csv", row.names = FALSE)


#### Supp Figure 7F ####

res <- propeller(clusters = Fimb_Epi_Named$cells,
                 sample = Fimb_Epi_Named$Sample.ID,
                 group = Fimb_Epi_Named$Source)  # Location has 4 levels

res$celltype <- rownames(res)


all(res$FDR >= res$P.Value)

propeller_results <- ggplot(res, aes(x = reorder(celltype, -log10(FDR)), y = -log10(FDR))) +
  geom_col(aes(fill = FDR < 0.05)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  coord_flip() +
  scale_fill_manual(values = c("grey70", "firebrick")) +
  theme_minimal() +
  labs(x = NULL, y = "-log10(FDR)", fill = "FDR < 0.05")


ggsave(filename = "FigS7F_Epi_proportion_variability_by_source_propeller_FDR.pdf", plot = propeller_results, width = 8, height = 12, dpi = 600)





#### Supp Figure 7G ####


age_cols <- c('#2D90F8' , '#DB85E0' , '#FF000C')

age_epi_prop <- prop_df %>%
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

ggsave(filename = "FigS7g_Epi_proportion_variability_by_age.pdf", plot = age_epi_prop, width = 14, height = 10, dpi = 600)


source_summary <- prop_df %>%
  group_by(cells, age_group) %>%
  summarise(
    Mean = mean(prop, na.rm = TRUE),
    SD = sd(prop, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  )

write.csv(source_summary, "S7G.csv", row.names = FALSE)

### Propeller ###

res <- propeller(clusters = Fimb_Epi_Named$cells,
                 sample = Fimb_Epi_Named$Sample.ID,
                 group = Fimb_Epi_Named$age_group)  # Location has 4 levels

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

propeller_results$data


ggsave(filename = "Epi_proportion_variability_by_age_propeller_FDR.pdf", plot = propeller_results, width = 8, height = 12, dpi = 600)




#### Supp Figure 7H ####


pres_cols <- c('#BFBDBE' ,'#51AD96' , '#F9A61A' )

pres_epi_prop <- prop_df %>%
  ggplot(aes(x = Preservation, y = prop, fill = Preservation)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, color = "black", linewidth = 0.4) +
  geom_jitter(width = 0.15, size = 1.5, color = "black", alpha = .6) +
  facet_wrap(~ cells, scales = "free_y") +
  scale_fill_manual(values = pres_cols) +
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

ggsave(filename = "FigS7h_Epi_proportion_variability_by_preservation.pdf", plot = pres_epi_prop, width = 14, height = 10, dpi = 600)


source_summary <- prop_df %>%
  group_by(cells, Preservation) %>%
  summarise(
    Mean = mean(prop, na.rm = TRUE),
    SD = sd(prop, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  )

write.csv(source_summary, "S7H.csv", row.names = FALSE)


### Propeller ###

res <- propeller(clusters = Fimb_Epi_Named$cells,
                 sample = Fimb_Epi_Named$Sample.ID,
                 group = Fimb_Epi_Named$Preservation)  # Location has 4 levels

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


ggsave(filename = "Epi_proportion_variability_by_preservation_propeller_FDR.pdf", plot = propeller_results, width = 8, height = 12, dpi = 600)


