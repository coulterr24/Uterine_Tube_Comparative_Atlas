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

library(UCell)
library(tidyr)



##### Load All Human Object ####

Human_HQ_Cells <- readRDS(file = "20241212_FT_Healthy_Cells_Final.rds", refhook = NULL)

FT_Named <- RenameIdents(Human_HQ_Cells, 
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


FT_Named$age_group <- cut(FT_Named$Age,
                                breaks = c(-Inf, 45, 55, Inf),
                                labels = c("Pre-Menopause", "Peri-Menopause", "Menopause"),
                                right = TRUE)

#### Supp Fig 14A ####

oranges <- c("#FEB24C", "#FD8D3C")
deeper_reds <- c("#A50F15", "#67000D", "#FC4E2A", "#E31A1C")
green <- "#06402b"
blues <- c("#3182BD", "#08519C", "#6BAED6",  "#6A5ACD")
greens <- c("#005824", "#238B45", "#41AE76", "#66C2A4", 
            "#228B22","#98fb98", "#2CFF05" , "#7FFFD4",
            "#CCFF00")


# Combine the colors into one vector
colors <- c(oranges, deeper_reds, green, blues, greens)


table <- table(FT_Named@meta.data$age_group ,
               FT_Named@active.ident)    # Create a table of counts


IDs <- c("Fibroblast 1",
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




Age <- ggplot(data = df,                # Dataset to use for plot.  Needs to be a data.frame  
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


ggsave(filename = "FigS14a_all_cell_human_age_group_dist.pdf", plot = Age, width = 10, height = 14, dpi = 600)

write.csv(Age$data, "S14a.csv", row.names = FALSE)


#### Supp Fig 14B ####


## Fibroblast Dot Plot ##


Fibro_sub <- subset(FT_Named, idents = c("Fibroblast 1",
                                         "Fibroblast 2"))



Fibro_sub$age_group <- cut(Fibro_sub$Age,
                      breaks = c(-Inf, 45, 55, Inf),
                      labels = c("Pre-Menopause", "Peri-Menopause", "Post-Menopause"),
                      right = TRUE)

Idents(Fibro_sub) <- "age_group"

Fibro_sub <- subset(Fibro_sub, idents = c("Pre-Menopause",
                                         "Post-Menopause"))

Fibro_sub$age_group <- factor(Fibro_sub$age_group, levels = c('Pre-Menopause','Post-Menopause'))


genes <- c('SYNE1',
           'TALAM1',
           'EHBP1',
           'ABCA9',
           'ABCA6',
           'ABCA10',
           'S100A10',
           'CCL2',
           'TNFRSF12A',
           'IFITM1',
           'CRABP2',
           'HSPA1B'
           )


fibro_age_dp <- DotPlot(object = Fibro_sub,                    # Seurat object
                           assay = 'RNA',                        # Name of assay to use.  Default is the active assay
                           features = genes,                 # List of features (select one from above or create a new one)
                           cols =  c('grey','#785AA3'),
                           col.min = 0,                       # Minimum scaled average expression threshold (everything smaller will be set to this)
                           col.max = 2.5,                        # Maximum scaled average expression threshold (everything larger will be set to this)
                           dot.min = 0,                          # The fraction of cells at which to draw the smallest dot (default is 0)
                           dot.scale = 9,                        # Scale the size of the points
                           group.by = NULL,              # How the cells are going to be grouped
                           split.by = NULL,                      # Whether to split the data (if you fo this make sure you have a different color for each variable)
                           scale = TRUE,                         # Whether the data is scaled
                           scale.by = "radius",                  # Scale the size of the points by 'size' or 'radius'
                           scale.min = NA,                       # Set lower limit for scaling
                           scale.max = NA                        # Set upper limit for scaling
)+    
  labs(x = NULL, y = NULL)+
  #scale_color_viridis_c(option="F",begin=.4,end=0.9, direction = -1)
  #scale_fill_continuous(values=c("grey", '#785AA3'))+
  #scale_fill_gradientn(colors=c("#1984c5", "#e2e2e2", "#c23728"))+
  geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.6)+
  #theme_linedraw()+
  guides(x =  guide_axis(angle = 90))+ 
  theme(axis.text.x = element_text(size = 14 , face = "italic"))+
  theme(axis.text.y = element_text(size = 14))+
  scale_y_discrete(limits = levels(Fibro_sub))+
  theme(legend.title = element_text(size = 14))+
  coord_flip()


ggsave(filename = "Sfig14b_Age_Fibrobalst_Dot_Plot_HU.pdf", plot = fibro_age_dp, width = 6, height = 8, dpi = 600)

write.csv(fibro_age_dp$data, "S14b.csv", row.names = FALSE)


#### Supp Fig 14C ####


## Epithelial Dot Plot ##


Epi_sub <- subset(FT_Named, idents = c("Secretory Epithelial 1", 
                                       "Secretory Epithelial 2", 
                                       "Secretory Epithelial 3",
                                       "Ciliated Epithelial"))



Epi_sub$age_group <- cut(Epi_sub$Age,
                         breaks = c(-Inf, 45, 55, Inf),
                         labels = c("Pre-Menopause", "Peri-Menopause", "Post-Menopause"),
                         right = TRUE)

Idents(Epi_sub) <- "age_group"

Epi_sub <- subset(Epi_sub, idents = c("Pre-Menopause",
                                      "Post-Menopause"))

Epi_sub$age_group <- factor(Epi_sub$age_group, levels = c('Pre-Menopause','Post-Menopause'))


genes <- c('EYA2',
           'MEIS2',
           'PTPN13',
           'SEMA4A',
           'KRT15',
           'KRT5',
           'KRT17',
           'CLDN10',
           'NRG3',
           'TAGLN',
           'GPX3',
           'H19'
)


epi_age_dp <- DotPlot(object = Epi_sub,                    # Seurat object
                      assay = 'RNA',                        # Name of assay to use.  Default is the active assay
                      features = genes,                 # List of features (select one from above or create a new one)
                      cols =  c('grey','#785AA3'),
                      col.min = 0,                       # Minimum scaled average expression threshold (everything smaller will be set to this)
                      col.max = 2.5,                        # Maximum scaled average expression threshold (everything larger will be set to this)
                      dot.min = 0,                          # The fraction of cells at which to draw the smallest dot (default is 0)
                      dot.scale = 9,                        # Scale the size of the points
                      group.by = NULL,              # How the cells are going to be grouped
                      split.by = NULL,                      # Whether to split the data (if you fo this make sure you have a different color for each variable)
                      scale = TRUE,                         # Whether the data is scaled
                      scale.by = "radius",                  # Scale the size of the points by 'size' or 'radius'
                      scale.min = NA,                       # Set lower limit for scaling
                      scale.max = NA                        # Set upper limit for scaling
)+    
  labs(x = NULL, y = NULL)+
  #scale_color_viridis_c(option="F",begin=.4,end=0.9, direction = -1)
  #scale_fill_continuous(values=c("grey", '#785AA3'))+
  #scale_fill_gradientn(colors=c("#1984c5", "#e2e2e2", "#c23728"))+
  geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.6)+
  #theme_linedraw()+
  guides(x =  guide_axis(angle = 90))+ 
  theme(axis.text.x = element_text(size = 14 , face = "italic"))+
  theme(axis.text.y = element_text(size = 14))+
  scale_y_discrete(limits = levels(Epi_sub))+
  theme(legend.title = element_text(size = 14))+
  coord_flip()


ggsave(filename = "SFig14c_Age_Epithelial_Dot_Plot_HU.pdf", plot = epi_age_dp, width = 6, height = 8, dpi = 600)

write.csv(epi_age_dp$data, "S14C.csv", row.names = FALSE)


#### Supp Fig 14D ###

## Macrophage Dot Plot ##

Macro_sub <- subset(FT_Named, idents = c("Macrophage"))



Macro_sub$age_group <- cut(Macro_sub$Age,
                           breaks = c(-Inf, 45, 55, Inf),
                           labels = c("Pre-Menopause", "Peri-Menopause", "Post-Menopause"),
                           right = TRUE)

Idents(Macro_sub) <- "age_group"

Macro_sub <- subset(Macro_sub, idents = c("Pre-Menopause",
                                          "Post-Menopause"))

Macro_sub$age_group <- factor(Macro_sub$age_group, levels = c('Pre-Menopause','Post-Menopause'))


genes <- c('F13A1',
           'STARD13',
           'FRMD4A',
           'FILIP1L',
           'AFF3',
           'MRC1',
           'TRAF1',
           'CXCL3',
           'CCL3',
           'TNFAIP8',
           'OLR1',
           'EREG'
)


macro_age_dp <- DotPlot(object = Macro_sub,                    # Seurat object
                        assay = 'RNA',                        # Name of assay to use.  Default is the active assay
                        features = genes,                 # List of features (select one from above or create a new one)
                        cols =  c('grey','#785AA3'),
                        col.min = 0,                       # Minimum scaled average expression threshold (everything smaller will be set to this)
                        col.max = 2.5,                        # Maximum scaled average expression threshold (everything larger will be set to this)
                        dot.min = 0,                          # The fraction of cells at which to draw the smallest dot (default is 0)
                        dot.scale = 9,                        # Scale the size of the points
                        group.by = NULL,              # How the cells are going to be grouped
                        split.by = NULL,                      # Whether to split the data (if you fo this make sure you have a different color for each variable)
                        scale = TRUE,                         # Whether the data is scaled
                        scale.by = "radius",                  # Scale the size of the points by 'size' or 'radius'
                        scale.min = NA,                       # Set lower limit for scaling
                        scale.max = NA                        # Set upper limit for scaling
)+    
  labs(x = NULL, y = NULL)+
  #scale_color_viridis_c(option="F",begin=.4,end=0.9, direction = -1)
  #scale_fill_continuous(values=c("grey", '#785AA3'))+
  #scale_fill_gradientn(colors=c("#1984c5", "#e2e2e2", "#c23728"))+
  geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.6)+
  #theme_linedraw()+
  guides(x =  guide_axis(angle = 90))+ 
  theme(axis.text.x = element_text(size = 14 , face = "italic"))+
  theme(axis.text.y = element_text(size = 14))+
  scale_y_discrete(limits = levels(Macro_sub))+
  theme(legend.title = element_text(size = 14))+
  coord_flip()


ggsave(filename = "SFig14D_Age_Macrophage_Dot_Plot_HU.pdf", plot = macro_age_dp, width = 6, height = 8, dpi = 600)


write.csv(macro_age_dp$data, "S14D.csv", row.names = FALSE)


#### Characterizing the Macrophage Subset ####


## Subset ##


MPhage_Filter <- subset(FT_Named, 
                        idents = c("Macrophage"))

Idents(MPhage_Filter) <- "Location"
MPhage_Filter <- subset(MPhage_Filter, idents = 
                          c("Isthmus" , "Ampulla", "Fimbria"))



## Prepare Data ##
MPhage_Filter <- NormalizeData(object = MPhage_Filter, assay = 'RNA')
MPhage_Filter <- FindVariableFeatures(object = MPhage_Filter, assay = 'RNA', selection.method = 'vst', nfeatures = 2000)
MPhage_Filter <- ScaleData(object = MPhage_Filter, assay = 'RNA')
MPhage_Filter <- RunPCA(object = MPhage_Filter, assay = 'RNA', features = VariableFeatures(object = MPhage_Filter),
                        reduction.name = 'pca_RNA', reduction.key = 'pca_RNA_')


# Calculate the number of PCs that contain some proportion (95%) of the variance
npcs <- function(seu, var.toal=0.95, reduction="pca"){
  if(is.null(seu@reductions[[reduction]])){
    cat("Reduction", reduction, "not found!")
    return(NULL)
  }
  tmp.var <- (seu@reductions[[reduction]]@stdev)^2
  var.cut <- var.toal*sum(tmp.var)
  n.pcs=0
  var.sum = 0
  while(var.sum < var.cut){
    n.pcs = n.pcs + 1
    var.sum <- var.sum + tmp.var[n.pcs]
  }
  return(n.pcs)
}

pcs <- npcs(seu = MPhage_Filter, var.toal = 0.95, reduction = 'pca_RNA')

## Run Harmony ##

gc()

MPhage_Filter <- RunHarmony(MPhage_Filter, 
                            group.by.vars = c("Sample.ID"), 
                            reduction = "pca_RNA", 
                            assay = "RNA", 
                            plot_convergence = TRUE)

## Normal Seurat clustering ##

MPhage_Filter <- FindNeighbors(object = MPhage_Filter, 
                               reduction = "harmony",
                               k.param = 70, 
                               dims = 1:pcs, 
                               graph.name = 'harmony_snn')

MPhage_Filter <- FindClusters(object = MPhage_Filter, 
                              resolution = 0.5, 
                              graph.name = 'harmony_snn')


## Set Python UMAP via reticulate ##

umap.method = 'umap-learn'
metric = 'correlation'

MPhage_Filter <- RunUMAP(object = MPhage_Filter, 
                         reduction = "harmony", dims = 1:pcs)


DimPlot(object = MPhage_Filter, 
        reduction = 'umap', 
        group.by = "Source", 
        repel = TRUE, 
        label = TRUE, 
        pt.size = 0.5, 
        label.size = 5,
        raster = F) + 
  labs(title = 'Colored by Cluster')

### Macrophage Markers ###

MPhageAllMarkers <- FindAllMarkers(MPhage_Filter, 
                                   max.cells.per.ident = 5000)


## Naming ##

macrophage_markers <- c(
  # Pan-macrophage markers
  "CD68", "CD14", "CSF1R", "ITGAM", "ADGRE1",  # F4/80 = Adgre1 in mouse
  
  # M1 macrophage markers
  "NOS2", "TNF", "IL1B", "IL6", "CD86", "HLA-DRA",
  
  # M2 macrophage markers
  "ARG1", "MRC1", "IL10", "TGFB1", "CD163",
  
  # Tissue-resident markers
  "TMEM119", "P2RY12", "CX3CR1",      # Microglia
  "CLEC4F", "MARCO", "VSIG4",         # Kupffer cells
  "PPARG", "ITGAX",        # Alveolar macrophages, ITGAX = CD11c
  "GATA6", "ICAM2",                   # Peritoneal
  "CD207", "EPCAM",                    # Langerhans
  "CCR2"
)


FeaturePlot(MPhage_Filter, features = 'Age', pt.size = 0.75 , raster = F)+
  scale_color_viridis_c(option="F",begin=.2,end=0.99, direction = -1)+
  theme(plot.title = element_text(size = 32,face = "bold.italic"))



features <- c('LYVE1', 'SEMA7A','PLXNC1','ITGB1','ITGA1','CD4' , 'CD3E' , 'MKI67' , 'CCSER1')


features <- c('CD80' , 'CD86' , 'IL1R1' , 'HLA-DRA', #M1
              'ARG1', 'MRC1' ,
              'CD163' , 'TLR1' , 'TLR8',
              'VEGFA'
)

features <- c(  'FCER1A',
                'MRC1' , 
                'APOE' , 
                'CRADD',
                'FCGR3A',
                'EREG' ,
                'IL1R2' , 'S100A8',
                'CD163' ,'VSIG4','MS4A4A', #M2
                'CD68' ,'CD52','PTGS2','IL1A', #M1
                'CD1C', #Dendritic
                'AIF1', #MPhage
                'PTPRC' #Immune
)

features <- c(  'DCN',
                'EPCAM' , 
                'CAPS' , 
                'OVGP1',
                'CD3E',
                'LYVE1',
                'KIT')


all_dp <- DotPlot(object = MPhage_Filter,                    # Seurat object
                  assay = 'RNA',                        # Name of assay to use.  Default is the active assay
                  features = features,                 # List of features (select one from above or create a new one)
                  cols =  c('grey','#785AA3'),
                  col.min = 0,                       # Minimum scaled average expression threshold (everything smaller will be set to this)
                  col.max = 2.5,                        # Maximum scaled average expression threshold (everything larger will be set to this)
                  dot.min = 0,                          # The fraction of cells at which to draw the smallest dot (default is 0)
                  dot.scale = 9,                        # Scale the size of the points
                  group.by = NULL,              # How the cells are going to be grouped
                  split.by = NULL,                      # Whether to split the data (if you fo this make sure you have a different color for each variable)
                  scale = TRUE,                         # Whether the data is scaled
                  scale.by = "radius",                  # Scale the size of the points by 'size' or 'radius'
                  scale.min = NA,                       # Set lower limit for scaling
                  scale.max = NA                        # Set upper limit for scaling
)+    
  labs(x = NULL, y = NULL)+
  #scale_color_viridis_c(option="F",begin=.4,end=0.9, direction = -1)
  #scale_fill_continuous(values=c("grey", '#785AA3'))+
  #scale_fill_gradientn(colors=c("#1984c5", "#e2e2e2", "#c23728"))+
  geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.6)+
  #theme_linedraw()+
  guides(x =  guide_axis(angle = 90))+ 
  theme(axis.text.x = element_text(size = 14 , face = "italic"))+
  theme(axis.text.y = element_text(size = 14))+
  theme(legend.title = element_text(size = 14))+
  coord_flip()

## Subset Again ##

MPhage_Filter2 <- subset(MPhage_Filter, 
                         idents = c("0",
                                    '1',
                                    '2',
                                    '3',
                                    '4',
                                    '6',
                                    '10'))

# 5 - Lymphocyte Doublet 
# 7 - Fibroblast Doublet 
# 10 - Epithelial Doublet 


## Prepare Data ##
MPhage_Filter2 <- NormalizeData(object = MPhage_Filter2, assay = 'RNA')
MPhage_Filter2 <- FindVariableFeatures(object = MPhage_Filter2, assay = 'RNA', selection.method = 'vst', nfeatures = 2000)
MPhage_Filter2 <- ScaleData(object = MPhage_Filter2, assay = 'RNA')
MPhage_Filter2 <- RunPCA(object = MPhage_Filter2, assay = 'RNA', features = VariableFeatures(object = MPhage_Filter2),
                         reduction.name = 'pca_RNA', reduction.key = 'pca_RNA_')


# Calculate the number of PCs that contain some proportion (95%) of the variance
npcs <- function(seu, var.toal=0.95, reduction="pca"){
  if(is.null(seu@reductions[[reduction]])){
    cat("Reduction", reduction, "not found!")
    return(NULL)
  }
  tmp.var <- (seu@reductions[[reduction]]@stdev)^2
  var.cut <- var.toal*sum(tmp.var)
  n.pcs=0
  var.sum = 0
  while(var.sum < var.cut){
    n.pcs = n.pcs + 1
    var.sum <- var.sum + tmp.var[n.pcs]
  }
  return(n.pcs)
}

pcs <- npcs(seu = MPhage_Filter2, var.toal = 0.95, reduction = 'pca_RNA')

## Run Harmony ##

gc()

MPhage_Filter2 <- RunHarmony(MPhage_Filter2, 
                             group.by.vars = c("Sample.ID"), 
                             reduction = "pca_RNA", 
                             assay = "RNA", 
                             plot_convergence = TRUE)

## Normal Seurat clustering ##

MPhage_Filter2 <- FindNeighbors(object = MPhage_Filter2, 
                                reduction = "harmony",
                                k.param = 70, 
                                dims = 1:pcs, 
                                graph.name = 'harmony_snn')

MPhage_Filter2 <- FindClusters(object = MPhage_Filter2, 
                               resolution = 0.5, 
                               graph.name = 'harmony_snn')


## Set Python UMAP via reticulate ##

umap.method = 'umap-learn'
metric = 'correlation'

MPhage_Filter2 <- RunUMAP(object = MPhage_Filter2, 
                          reduction = "harmony", dims = 1:pcs)


DimPlot(object = MPhage_Filter2, 
        reduction = 'umap', 
        group.by = "Location", 
        repel = TRUE, 
        label = TRUE, 
        pt.size = 0.5, 
        label.size = 5,
        raster = F) + 
  labs(title = 'Colored by Cluster')


features <- c(  'FCER1A',
                'MRC1' , 
                'APOE' , 
                'CRADD',
                'FCGR3A',
                'EREG' ,'TIMP1',
                'IL1R2' , 'S100A8',
                'CD163' ,'VSIG4','MS4A4A', #M2
                'CD68' ,'CD52','PTGS2','IL1A', #M1
                'CD1C', #Dendritic
                'AIF1', #MPhage
                'PTPRC' #Immune
)

all_dp <- DotPlot(object = MPhage_Filter2,                    # Seurat object
                  assay = 'RNA',                        # Name of assay to use.  Default is the active assay
                  features = features,                 # List of features (select one from above or create a new one)
                  cols =  c('grey','#785AA3'),
                  col.min = 0,                       # Minimum scaled average expression threshold (everything smaller will be set to this)
                  col.max = 2.5,                        # Maximum scaled average expression threshold (everything larger will be set to this)
                  dot.min = 0,                          # The fraction of cells at which to draw the smallest dot (default is 0)
                  dot.scale = 9,                        # Scale the size of the points
                  group.by = NULL,              # How the cells are going to be grouped
                  split.by = NULL,                      # Whether to split the data (if you fo this make sure you have a different color for each variable)
                  scale = TRUE,                         # Whether the data is scaled
                  scale.by = "radius",                  # Scale the size of the points by 'size' or 'radius'
                  scale.min = NA,                       # Set lower limit for scaling
                  scale.max = NA                        # Set upper limit for scaling
)+    
  labs(x = NULL, y = NULL)+
  #scale_color_viridis_c(option="F",begin=.4,end=0.9, direction = -1)
  #scale_fill_continuous(values=c("grey", '#785AA3'))+
  #scale_fill_gradientn(colors=c("#1984c5", "#e2e2e2", "#c23728"))+
  geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.6)+
  #theme_linedraw()+
  guides(x =  guide_axis(angle = 90))+ 
  theme(axis.text.x = element_text(size = 14 , face = "italic"))+
  theme(axis.text.y = element_text(size = 14))+
  theme(legend.title = element_text(size = 14))+
  coord_flip()



FeaturePlot(MPhage_Filter2, features = 'Age', pt.size = 0.75 , raster = F)+
  scale_color_viridis_c(option="F",begin=.2,end=0.99, direction = -1)+
  theme(plot.title = element_text(size = 32,face = "bold.italic"))


saveRDS(MPhage_Filter2, file = "20250807_AllRegion_MPHAGE.rds")


#### Supp Figure 14E ####


MPhage_Filter2 <- readRDS(file = "20250801_Distal_MPHAGE.rds", refhook = NULL)



MPhage_Named<- RenameIdents(MPhage_Filter2, 
                            '0' = "IL1R2+/S100A8+ M1-like", 
                            '1' = "EREG+ M1-like", 
                            '2' = "APOE+ M2-like",
                            '3' = "MRC1+ M2-like", 
                            '4' = "FCER1A+ Dendritic", 
                            '5' = "FCGR3A+ M1-like", 
                            '6' = "CRADD+ M1-like")

MPhage_Named@active.ident <- factor(x = MPhage_Named@active.ident, 
                                    levels = 
                                      c("IL1R2+/S100A8+ M1-like",
                                        "EREG+ M1-like", 
                                        "FCGR3A+ M1-like", 
                                        "CRADD+ M1-like", 
                                        "APOE+ M2-like",
                                        "MRC1+ M2-like",
                                        "FCER1A+ Dendritic"
                                      ))


colors = c(
  "#0EA5D3",
  "#3B82A6",  
  "#BFDBFE",
  "#1E3A8A",
  "#F87171",
  "#B91C1C", 
  "#F59E0B"  
)

dimplot <- DimPlot(object = MPhage_Named, 
                   reduction = 'umap', 
                   #group.by = "Sample.ID", 
                   cols = colors,
                   repel = TRUE, 
                   #label = TRUE, 
                   pt.size = 0.9, 
                   label.size = 5,
                   raster = F) + 
  labs(title = 'Colored by Cluster')


ggsave(filename = "SFig14E_Human_MPhage_DIMPlot.pdf" , plot = dimplot , width = 12, height = 10, dpi =600)



#### Supp Figure 14F ####


feature <- FeaturePlot(MPhage_Named, features = 'CD163', pt.size = 1.2 , raster = F)+
  scale_color_viridis_c(option="F",begin=.2,end=0.99, direction = -1)+
  theme(plot.title = element_text(size = 32,face = "bold.italic"))

ggsave(filename = "SuppFig14F_Human_MPhage_M2.pdf" , plot = feature , width = 12, height = 10, dpi =600)



#### Supp Figure 14G ####


feature <- FeaturePlot(MPhage_Named, features = 'CD52', pt.size = 1.2 , raster = F)+
  scale_color_viridis_c(option="F",begin=.2,end=0.99, direction = -1)+
  theme(plot.title = element_text(size = 32,face = "bold.italic"))

ggsave(filename = "SuppFig14G_Human_MPhage_M1.pdf" , plot = feature , width = 12, height = 10, dpi =600)

#### Supp Figure 14H ####



### Quantify M2 (CD163) Marker Expression Abundance ###

## MRC1+ Cells ##

plot <- DotPlot(object = MPhage_Named, features = c("MRC1"))

plot_data <- plot$data %>% 
  select(pct.exp, id)

cells <- MPhage_Named@active.ident %>% as.data.table
cluster_cell_number <- cells[, .N, by = cells[,]]

cluster_cell_number <- cluster_cell_number %>% rename(id = ".")


MPhage_Named$M2.group <- "MRC1.neg"
MPhage_Named$M2.group[WhichCells(MPhage_Named, expression = MRC1 > 0)] <- "MRC1.pos"
Idents(MPhage_Named) <- "M2.group"



MPhage_Named$age_group <- factor(MPhage_Named$age_group, levels = c("Pre-Menopause", "Peri-Menopause", "Menopause"))

table <- table(MPhage_Named@meta.data$Sample.ID ,
               MPhage_Named@meta.data$Age ,
               MPhage_Named@active.ident)    # Create a table of counts


write.csv(table, file = "SFig14H_macrophage_M2_human_age_quant_MRC1.csv")



#### Supp Figure 14I ####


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


Fimb_Epi_Named$age_group <- cut(Fimb_Epi_Named$Age,
                                breaks = c(-Inf, 45, 55, Inf),
                                labels = c("Pre-Menopause", "Peri-Menopause", "Menopause"),
                                right = TRUE)

epi_cluster_cols <- c("#B20224","#F28D86","#2188F7", '#00A1C6',"#59D1AF",
                      '#35EFEF',"#EA68E1", "#A374B5", "#9000C6")

table <- table(Fimb_Epi_Named@meta.data$age_group ,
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



age <- ggplot(data = df,                # Dataset to use for plot.  Needs to be a data.frame  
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

ggsave(filename = "FigS14i_epi_cell_human_source_dist.pdf", plot = age, width = 10, height = 14, dpi = 600)

write.csv(age$data, "S14I.csv", row.names = FALSE)


#### Supp Figure 14J ####



features <- c("CSMD3",		
              "APC",	"LRP1B",
              "PRIM2",	 "CREBBP",	 "ANKRD11",	
              "FANCM",		"RAD51C", 
              "GABRA6", "FANCD2", "FAT3", "WWOX",
              "MAP2K4","CDKN2A","RB1","NF1","PTEN",
              "BRCA2", "BRCA1", "TP53", 'KRT8')


epi_age_dp <- DotPlot(object = Epi_sub,                    # Seurat object
                      assay = 'RNA',                        # Name of assay to use.  Default is the active assay
                      features = features,                 # List of features (select one from above or create a new one)
                      cols =  c('grey','#785AA3'),
                      col.min = 0,                       # Minimum scaled average expression threshold (everything smaller will be set to this)
                      col.max = 2.5,                        # Maximum scaled average expression threshold (everything larger will be set to this)
                      dot.min = 0,                          # The fraction of cells at which to draw the smallest dot (default is 0)
                      dot.scale = 9,                        # Scale the size of the points
                      group.by = NULL,              # How the cells are going to be grouped
                      split.by = NULL,                      # Whether to split the data (if you fo this make sure you have a different color for each variable)
                      scale = TRUE,                         # Whether the data is scaled
                      scale.by = "radius",                  # Scale the size of the points by 'size' or 'radius'
                      scale.min = NA,                       # Set lower limit for scaling
                      scale.max = NA                        # Set upper limit for scaling
)+    
  labs(x = NULL, y = NULL)+
  #scale_color_viridis_c(option="F",begin=.4,end=0.9, direction = -1)
  #scale_fill_continuous(values=c("grey", '#785AA3'))+
  #scale_fill_gradientn(colors=c("#1984c5", "#e2e2e2", "#c23728"))+
  geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.6)+
  #theme_linedraw()+
  guides(x =  guide_axis(angle = 90))+ 
  theme(axis.text.x = element_text(size = 14 , face = "italic"))+
  theme(axis.text.y = element_text(size = 14))+
  scale_y_discrete(limits = levels(Epi_sub))+
  theme(legend.title = element_text(size = 14))+
  coord_flip()


ggsave(filename = "SFig14J_Age_Epithelial_Dot_Plot_Tumor_Supps_HU.pdf", plot = epi_age_dp, width = 6, height = 8, dpi = 600)

write.csv(epi_age_dp$data, "S14J.csv", row.names = FALSE)




#### Supp Figure 14K ####


### Epithelial Subset UCell ###

UCell_List <- read.csv("Epi_Age_Gene_Sets.csv")

UCell_Gene_List <- as.list(UCell_List)


Epi_sub <- AddModuleScore_UCell(Epi_sub, features = UCell_Gene_List , maxRank=2500)

HU_signature.names <- paste0(names(UCell_Gene_List), "_UCell")


hu_epi_age <- VlnPlot(Epi_sub, HU_signature.names[2], 
                     #split.by = 'Location', 
                     pt.size = 0,
                     #cols = hu_colors
                     )

ggsave(filename = "SFig14K_Age_Epi_Sub_Migration_VLN.pdf" , plot = hu_epi_age , width = 15, height = 10, dpi =600)



#### Supp Figure 14L ####


hu_epi_age <- VlnPlot(Epi_sub, HU_signature.names[1], 
                      #split.by = 'Location', 
                      pt.size = 0,
                      #cols = hu_colors
)

ggsave(filename = "SFig14L_Age_Epi_Sub_Adhesion_VLN.pdf" , plot = hu_epi_age , width = 15, height = 10, dpi =600)



gene <- HU_signature.names[2]

# Extract expression
plot_data <- FetchData(
  Epi_sub,
  vars = gene
) %>%
  mutate(Cell = Idents(Epi_sub)[rownames(.)])

# Calculate mean and SD per active identity
hu_epi_age_stats <- plot_data %>%
  group_by(Cell) %>%
  summarise(
    Mean = mean(.data[[gene]], na.rm = TRUE),
    SD = sd(.data[[gene]], na.rm = TRUE),
    N = n(),
    .groups = "drop"
  )





