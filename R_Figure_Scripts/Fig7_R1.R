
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







#### DELETE?####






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


#### Figure 7A ####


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

#### Figure 7B ####

pathway_name <- fgseaRes$pathway[5]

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


#### Figure 7C ####


pathway_name <- fgseaRes$pathway[2]

p <- plotEnrichment(
  pathways[[pathway_name]],
  geneList
)

p$data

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


