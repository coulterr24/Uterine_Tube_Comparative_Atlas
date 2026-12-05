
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


## Epi Subset (AvF) ##

# If not already prepared, continue to 'Prepare AvF Epithelial Object' code segment #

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


#### Prepare AvF Epithelial Object ####

### Ampulla vs Fimbriae (AvF) ###

## Epi Subset


Epi_Filter <- subset(FT_Named, 
                     idents = c("Secretory Epithelial 1", 
                                "Secretory Epithelial 2",
                                "Secretory Epithelial 3",
                                "Ciliated Epithelial"))





# Need to Normalize and Run PCA before Running Harmony ##

Epi_Filter <- NormalizeData(object = Epi_Filter, assay = 'RNA')
Epi_Filter <- FindVariableFeatures(object = Epi_Filter, assay = 'RNA', selection.method = 'vst', nfeatures = 2000)
Epi_Filter <- ScaleData(object = Epi_Filter, assay = 'RNA')
Epi_Filter <- RunPCA(object = Epi_Filter, assay = 'RNA', features = VariableFeatures(object = Epi_Filter),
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

pcs <- npcs(seu = Epi_Filter, var.toal = 0.95, reduction = 'pca_RNA')

## Run Harmony ##

gc()

Epi_Filter <- RunHarmony(Epi_Filter, 
                         group.by.vars = c("Sample.ID"), 
                         reduction = "pca_RNA", 
                         assay = "RNA", 
                         plot_convergence = TRUE)

## Normal Seurat clustering ##

Epi_Filter <- FindNeighbors(object = Epi_Filter, 
                            reduction = "harmony",
                            k.param = 70, 
                            dims = 1:pcs, 
                            graph.name = 'harmony_snn')

Epi_Filter <- FindClusters(object = Epi_Filter, 
                           resolution = 0.4, 
                           graph.name = 'harmony_snn')


## Set Python UMAP via reticulate ##

umap.method = 'umap-learn'
metric = 'correlation'

Epi_Filter <- RunUMAP(object = Epi_Filter, 
                      reduction = "harmony", dims = 1:pcs)


DimPlot(object = Epi_Filter, 
        reduction = 'umap', 
        group.by = "seurat_clusters", 
        repel = TRUE, 
        label = TRUE, 
        pt.size = 0.5, 
        label.size = 5,
        raster = F) + 
  labs(title = 'Colored by Cluster')


DimPlot(object = Epi_Filter, 
        reduction = 'umap', 
        group.by = "Location", 
        repel = TRUE, 
        label = TRUE, 
        pt.size = 0.5, 
        label.size = 5,
        raster = F) + 
  labs(title = 'Colored by Cluster')



EpiMarkers <- FindAllMarkers(Epi_Filter, 
                             max.cells.per.ident = 5000)




# Remove LQ Cells - 4(Fibroblast) / 6(Basal) / 9 (Endothelial) / 10 (MPhage-like) / 11 (Blood-Like)

Epi_Filter2 <- subset(Epi_Filter, 
                      idents = c("0", 
                                 "1",
                                 "2",
                                 "3",
                                 "5",
                                 "7",
                                 '8'))

## Reprocess 2nd Object ##
# Need to Normalize and Run PCA before Running Harmony ##

Epi_Filter2 <- NormalizeData(object = Epi_Filter2, assay = 'RNA')
Epi_Filter2 <- FindVariableFeatures(object = Epi_Filter2, assay = 'RNA', selection.method = 'vst', nfeatures = 2000)
Epi_Filter2 <- ScaleData(object = Epi_Filter2, assay = 'RNA')
Epi_Filter2 <- RunPCA(object = Epi_Filter2, assay = 'RNA', features = VariableFeatures(object = Epi_Filter2),
                      reduction.name = 'pca_RNA', reduction.key = 'pca_RNA_')


pcs <- npcs(seu = Epi_Filter2, var.toal = 0.95, reduction = 'pca_RNA')

## Run Harmony ##

gc()

Epi_Filter2 <- RunHarmony(Epi_Filter2, 
                          group.by.vars = c("Sample.ID"), 
                          reduction = "pca_RNA", 
                          assay = "RNA", 
                          plot_convergence = TRUE)

## Normal Seurat clustering ##

Epi_Filter2 <- FindNeighbors(object = Epi_Filter2, 
                             reduction = "harmony",
                             k.param = 60, 
                             dims = 1:pcs, 
                             graph.name = 'harmony_snn')

Epi_Filter2 <- FindClusters(object = Epi_Filter2, 
                            resolution = 0.8, 
                            graph.name = 'harmony_snn')


## Set Python UMAP via reticulate ##

umap.method = 'umap-learn'
metric = 'correlation'

Epi_Filter2 <- RunUMAP(object = Epi_Filter2, 
                       reduction = "harmony", dims = 1:pcs)


DimPlot(object = Epi_Filter2, 
        reduction = 'umap', 
        group.by = "seurat_clusters", 
        repel = TRUE, 
        label = TRUE, 
        pt.size = 0.5, 
        label.size = 5,
        raster = F) + 
  labs(title = 'Colored by Cluster')

DimPlot(object = Epi_Filter2, 
        reduction = 'umap', 
        group.by = "Location", 
        repel = TRUE, 
        label = TRUE, 
        pt.size = 0.5, 
        label.size = 5,
        raster = F) + 
  labs(title = 'Colored by Cluster')


saveRDS(Epi_Filter2, file = "20250702_AvF_Epi_Cells.rds")


### Annotation of Epi Cells ###


library(hash)

Epi_Filter2 <- readRDS(file = "20250702_AvF_Epi_Cells.rds", refhook = NULL)

Epi_Filter2$cluster <- Idents(Epi_Filter2)

Fimb_Epi_Filter <- readRDS(file = "20250123_Distal_Epi_Cells.rds", refhook = NULL)


Fimb_Epi_Filter <- RenameIdents(Fimb_Epi_Filter, 
                                '0' = "PAX8+/LGR5+ Progenitor", 
                                '1' = "KRT7+ Secretory", 
                                '2' = "CFAP299+ Ciliated",
                                '3' = "TPPP3+ Ciliated", 
                                '4' = "KRT5+ Progenitor", 
                                '5' = "APOA1+ Progenitor", 
                                '6' = "TEX14+ Progenitor",
                                '7' = "AGBL4+/MAPK8+ Pre-Ciliated",
                                '8' = "HPSE2+ Progenitor")


Fimb_Epi_Filter@active.ident <- factor(x = Fimb_Epi_Filter@active.ident, 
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

ncol(Fimb_Epi_Filter) #15941 cells
#View(epi)
Idents(Fimb_Epi_Filter) <- Fimb_Epi_Filter@active.ident
DimPlot(Fimb_Epi_Filter, reduction = "umap")




#Duplicate net object seurat clusters metadata column###
Celltype_IDs <- as.character(Epi_Filter2@active.ident)
Epi_Filter2$combined_clusters <- Celltype_IDs


##epithelial cells ##
epidf <- data.frame(values=Fimb_Epi_Filter@active.ident)
epidf[] <- lapply(epidf, as.character)

#Match barcodes and replace cell type label based on barcode
epidf_hash <- hash(keys=rownames(epidf), values=epidf$values) #create 'dictionary' of barcodes and cell type ID

for(i in 1:nrow(Epi_Filter2@meta.data)){     #for loop to match barcodes, and if they do, replace with new cell type ID
  if((length(epidf_hash[[colnames(Epi_Filter2)[i]]]) == 1)==TRUE){
    Epi_Filter2@meta.data[i,25] <- epidf_hash[[colnames(Epi_Filter2)[i]]]   #[i,n of metadata]
  }
}

View(Epi_Filter2$combined_clusters)

DimPlot(Epi_Filter2, group.by = 'combined_clusters',
        cols = c('grey','grey','grey','grey','grey','grey',
                 'grey','grey','grey','grey', 'grey',
                 "#B20224", #1
                 "#F28D86", #2
                 "#2188F7", #3
                 '#00A1C6',
                 "#59D1AF", #5
                 '#35EFEF',
                 "#EA68E1", #4
                 "#A374B5", #8
                 "#9000C6"),
        pt.size = .9,
        shuffle = T) #9)

FeaturePlot(Epi_Filter2, features = c("KRT5"), pt.size = 0.75 , raster = F)+
  scale_color_viridis_c(option="F",begin=.4,end=0.99, direction = -1)+
  theme(plot.title = element_text(size = 32,face = "bold.italic"))


Idents(Epi_Filter2) <- Epi_Filter2$combined_clusters

Epi_Filter2 <- RenameIdents(Epi_Filter2, 
                            '0' = "KRT7+ Secretory", 
                            '1' = "PAX8+/LGR5+ Progenitor", 
                            '2' = "CFAP299+ Ciliated",
                            '3' = "TPPP3+ Ciliated", 
                            '4' = "APOA1+ Progenitor", 
                            '5' = "TEX14+ Progenitor", 
                            '6' = "KRT5+ Progenitor",
                            '7' = "KRT5+ Progenitor",                               
                            '8' = "HPSE2+ Progenitor",
                            '9' = "AGBL4+/MAPK8+ Pre-Ciliated",
                            '10' = "PAX8+/LGR5+ Progenitor", 
                            '11' = "TPPP3+ Ciliated",
                            'PAX8+/LGR5+ Progenitor' = "PAX8+/LGR5+ Progenitor", 
                            'KRT7+ Secretory' = "KRT7+ Secretory", 
                            'CFAP299+ Ciliated' = "CFAP299+ Ciliated",
                            'TPPP3+ Ciliated' = "TPPP3+ Ciliated", 
                            'KRT5+ Progenitor' = "KRT5+ Progenitor", 
                            'APOA1+ Progenitor' = "APOA1+ Progenitor", 
                            'TEX14+ Progenitor' = "TEX14+ Progenitor",
                            'AGBL4+/MAPK8+ Pre-Ciliated' = "AGBL4+/MAPK8+ Pre-Ciliated",
                            'HPSE2+ Progenitor' = "HPSE2+ Progenitor")



Epi_Filter2@active.ident <- factor(x = Epi_Filter2@active.ident, 
                                   levels = 
                                     c("KRT7+ Secretory", 
                                       "PAX8+/LGR5+ Progenitor",
                                       "TEX14+ Progenitor",
                                       "HPSE2+ Progenitor",
                                       "APOA1+ Progenitor",
                                       "KRT5+ Progenitor",
                                       "AGBL4+/MAPK8+ Pre-Ciliated", 
                                       
                                       "CFAP299+ Ciliated",
                                       "TPPP3+ Ciliated"))


colors <- c('#35EFEF',
            "#F28D86", #2
            "#2188F7", #3
            "#59D1AF", #5
            '#00A1C6',
            "#EA68E1", #4
            "#B20224", #1
            "#A374B5", #8
            "#9000C6") #9


DimPlot(Epi_Filter2, 
        cols = colors,
        pt.size = .9,
        shuffle = T) #9)

DimPlot(Epi_Filter2, 
        group.by = 'Location',
        pt.size = .9,
        shuffle = T) #9)


saveRDS(Epi_Filter2, file = "20260820_AvF_Epi_Cells_Named.rds")
#### Figure 7F ####


Idents(AvF_Epi_Cells) <- AvF_Epi_Cells$Location
markers <- FindMarkers(AvF_Epi_Cells, 
                       ident.1 = "Fimbria", 
                       ident.2 = "Ampulla",
                       test.use = "wilcox",   # default; see note below on alternatives
                       logfc.threshold = 0.1,
                       min.pct = 0.1)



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

top_fimb$data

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




#### Figure 7G ####

AvF_Epi_Cells <- readRDS(file = "20260820_AvF_Epi_Cells_Named.rds", refhook = NULL)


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

#### Figure 7H ####

CXCL1 <- VlnPlot(
        AvF_Epi_Cells,
        features = 'CXCL1',
        split.by = "Location",
        pt.size = 0,
        cols = colors
        ) 



ggsave(filename = "20260904_CXCL1_Location_vs_CellState.pdf", 
       plot = CXCL1, width = 12, height = 8, dpi = 600)

#### Figure 7I ####

LCN2 <- VlnPlot(
  AvF_Epi_Cells,
  features = 'LCN2',
  split.by = "Location",
  pt.size = 0,
  cols = colors
) 


ggsave(filename = "20260904_LCN2_Location_vs_CellState.pdf", 
       plot = LCN2, width = 12, height = 8, dpi = 600)

#### Figure 7J ####

CXCL8 <- VlnPlot(
  AvF_Epi_Cells,
  features = 'CXCL8',
  split.by = "Location",
  pt.size = 0,
  cols = colors
) 



ggsave(filename = "20260904_CXCL8_Location_vs_CellState.pdf", 
       plot = CXCL8, width = 12, height = 8, dpi = 600)


#### Figure 7K ####

HQ_Distal_Epi_Filter <- readRDS(file = "20250123_Distal_Epi_Cells_pseudotime.rds", refhook = NULL)



## Psuedotime and Lineage Assignment ##

cellID <- rownames(HQ_Distal_Epi_Filter@reductions$phate@cell.embeddings)
phate_embeddings <- HQ_Distal_Epi_Filter@reductions$phate@cell.embeddings
pseudotime_vals <- HQ_Distal_Epi_Filter@meta.data$Pseudotime

combined_data <- data.frame(cellID, phate_embeddings, pseudotime_vals)

# Calculate the Average PHATE_1 Value for Pseudotime Points = 0 #
avg_phate_1 <- mean(phate_embeddings[pseudotime_vals == 0, 1])

# Pseudotime Values lower than avge PHATE_1 Embedding will be Negative to split lineages
combined_data$Split_Pseudo <- ifelse(phate_embeddings[, 1] < avg_phate_1, -pseudotime_vals, pseudotime_vals)

# Define Lineage #
combined_data$lineage <- ifelse(combined_data$phate_1 < avg_phate_1, "Secretory",
                                ifelse(combined_data$phate_1 > avg_phate_1, "Ciliogenic", "Progenitor"))


HQ_Distal_Epi_Filter$Pseudotime_Adj <- combined_data$Split_Pseudo
HQ_Distal_Epi_Filter$Lineage <- combined_data$lineage

## Set Bins ##

Pseudotime_Lineage <- HQ_Distal_Epi_Filter

bins <- cut_number(Pseudotime_Lineage@meta.data$Pseudotime_Adj , 40) # Evenly distribute bins 

Pseudotime_Lineage@meta.data$Bin <- bins # Metadata for Bins


time_ident <- SetIdent(Pseudotime_Lineage, value = Pseudotime_Lineage@meta.data$Bin)

av.exp <- AverageExpression(time_ident, return.seurat = T)$RNA # Calculate Avg log normalized expression

# Calculates Average Expression for Each Bin #
# if you set return.seurat=T, NormalizeData is called which by default performs log-normalization #
# Reported as avg log normalized expression #


features <- c('YAP1', 'WWTR1',
              'TRPV4', 
              'PIEZO1' , 'PIEZO2')

time_ident <- SetIdent(Pseudotime_Lineage, value = Pseudotime_Lineage@meta.data$Bin)

av.exp <- AverageExpression(time_ident, return.seurat = T)$RNA # Calculate Avg log normalized expression

bin_list <- unique(Pseudotime_Lineage@meta.data$Bin) 

plot_info <- as.data.frame(av.exp[features,]) # Call Avg Expression for features


z_score <- transform(plot_info, SD=apply(plot_info,1, mean, na.rm = TRUE))
z_score <- transform(z_score, MEAN=apply(plot_info,1, sd, na.rm = TRUE))

z_score1 <- (plot_info-z_score$MEAN)/z_score$SD



plot_info$y <- rownames(plot_info) # y values as features
z_score1$y <- rownames(plot_info)


plot_info <- gather(data = plot_info, x, expression, bin_list) #set plot
z_score1 <- gather(data = z_score1, x, z_score, bin_list) #set plot




# calculate max and min z-scores
max_z <- max(z_score1$z_score, na.rm = TRUE)
min_z <- min(z_score1$z_score, na.rm = TRUE)

# set color for outliers
outlier_color <- ifelse(z_score1$z_score > max_z | z_score1$z_score < min_z, ifelse(z_score1$z_score > 0, "#AD1F24", "#51A6DC"), "#e2e2e2")




# Set different na.value options for positive and negative values
na_color_pos <- "#AD1F24" # color for positive NA values
na_color_neg <- "#51A6DC" # color for negative NA values

#custom_bin_names <- c(paste0("S", 20:1), paste0("C", 1:20))


custom_bin_names <- c(paste0("B", 1:40))


figure <- ggplot(z_score1, aes(x, y, fill = z_score)) +
  geom_tile(color = "black",
            lwd = 1,
            linetype = 1) +
  scale_fill_gradientn(colors=c("#1984c5", "#e2e2e2", "#c23728"), 
                       name = "Average Expression \nZ-Score", limits = c(-3,3), 
                       na.value = ifelse(is.na(z_score1) & z_score1 > 0, na_color_pos, 
                                         ifelse(is.na(z_score1) & z_score1 < 0, na_color_neg, "grey50")),
                       oob = scales::squish)+
  scale_x_discrete(limits= sort(bin_list) , labels= custom_bin_names)+
  scale_y_discrete(limits= rev(features))+
  labs(title = "Expression of Genes by Pseudotime Bin" ,
       x = element_blank(),
       y = element_blank())+
  theme(text = element_text(size = 12, face = "bold"),                                      # Text size throughout the plot
        axis.text.x = element_text(color = 'black', angle = 0, hjust = 0.5, size = 10, face = "bold"),    # Text color, angle, and horizontal adjustment on x-axis 
        axis.text.y = element_text(color = 'black', hjust = 1, size = 14, face = "bold.italic"))+
  theme(plot.title = element_blank(),
        plot.margin=unit(c(-0.5,1,1,1), "cm"))



### UCell Features ###



Gene_List <- read.csv("UCell_Gene_Lists.csv")

all_gene_list <- as.list(Gene_List)

all_gene_list <- lapply(all_gene_list, function(x) x[x != ""])

Pseudotime_Lineage <- AddModuleScore_UCell(Pseudotime_Lineage, features = all_gene_list , maxRank=6000)

gene_signature.names <- paste0(names(all_gene_list), "_UCell")

VlnPlot(Pseudotime_Lineage, features = gene_signature.names[17], 
        group.by = , 
        pt.size = 0)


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





# Step 1: Compute Bin means
bin_means <- plot_info %>%
  group_by(Bin, Signature) %>%
  summarise(mean_Score = mean(Score, na.rm = TRUE), .groups = "drop")

# Step 2: Compute z-scores of the Bin means
bin_means_z <- bin_means %>%
  group_by(Signature) %>%
  mutate(z_Score = (mean_Score - mean(mean_Score, na.rm = TRUE)) / sd(mean_Score, na.rm = TRUE)) %>%
  ungroup()



# calculate max and min z-scores
max_z <- max(bin_means_z$z_Score, na.rm = TRUE)
min_z <- min(bin_means_z$z_Score, na.rm = TRUE)

# set color for outliers
outlier_color <- ifelse(bin_means_z$z_Score > max_z | bin_means_z$z_Score< min_z, ifelse(bin_means_z$z_Score > 0, "#AD1F24", "#51A6DC"), "#e2e2e2")




# Set different na.value options for positive and negative values
na_color_pos <- "cyan" # color for positive NA values
na_color_neg <- "magenta" # color for negative NA values

#custom_bin_names <- c(paste0("S", 20:1), paste0("C", 1:20))


custom_bin_names <- c(paste0("B", 1:40))


figure2 <- ggplot(bin_means_z, aes(Bin, Signature, fill = z_Score)) +
  geom_tile(color = "black",
            lwd = 1,
            linetype = 1) +
  scale_fill_gradientn(colors=c("cyan", "#e2e2e2", "magenta"), 
                       name = "Average Expression \nZ-Score", limits = c(-3,3), 
  )+
  scale_x_discrete(limits= sort(bin_list) , labels= custom_bin_names)+
  scale_y_discrete(limits= gene_signature.names)+
  labs(title = "Expression of Genes by Pseudotime Bin" ,
       x = element_blank(),
       y = element_blank())+
  theme(text = element_text(size = 12, face = "bold"),                                      # Text size throughout the plot
        axis.text.x = element_text(color = 'black', angle = 0, hjust = 0.5, size = 10, face = "bold"),    # Text color, angle, and horizontal adjustment on x-axis 
        axis.text.y = element_text(color = 'black', hjust = 1, size = 14, face = "bold.italic"))+
  theme(plot.title = element_blank(),
        plot.margin=unit(c(-0.5,1,1,1), "cm"))



library(egg)

psuedotime_lineage <- ggarrange(figure,
                                figure2 , 
                                ncol=1,
                                heights = c((20*length(features)),(20*length(gene_signature.names)),
                                            widths = c(1)),
                                padding = unit(0.01))



ggsave(filename = "Fig7K_pseudotime_maechanotransduction_and_wounding.pdf", 
       plot = psuedotime_lineage, width = 16, height = 20, dpi = 600)


