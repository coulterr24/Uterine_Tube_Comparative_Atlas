
getwd()
setwd("/local/workdir/cqr3/Injured_Mouse/")
getwd()


#### Load Libraries and Functions ####
library(dplyr) # Click Manually - 1.1.0
library(ggplot2) # Click Manually - 3.4.0
library(patchwork)
library(Seurat) # Click Manually? - 4.3.0
library(harmony) # v 0.1.1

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




#### Prepare Mouse Injury scRNA-seq Object(s) ####
### Load Metadata ###
meta <- read.csv("Injured_Mouse_Metadata_soup.csv")


### Preprocessing for Mouse Injury Dataset ###
# Generate/preprocess objects with Seurat pipeline #
### SoupX ###
soup.list <- list()
soup.mat.list <- list()

num.cores <- 6
cl <- makeCluster(num.cores)

# Load souplist objects from cell ranger outputs
soup.list <- mclapply( 
  as.list(paste0(meta$data.dir,"/outs")),
  FUN = SoupX::load10X,
  keepDroplets=TRUE,
  mc.cores=num.cores
)

soup.list.est <- mclapply(
  soup.list,
  FUN = function(sc){
    return(tryCatch(autoEstCont(sc), error=function(e) NULL))
  },
  mc.cores=num.cores
)

adj.mat.list <- mclapply(
  soup.list.est,
  FUN = function(sc){
    return(tryCatch(adjustCounts(sc), error=function(e) NULL))
  },
  mc.cores=num.cores
)
stopCluster(cl)


#Save adjust matrices to disk!
for(i in 1:length(adj.mat.list)){
  if(!is.null(adj.mat.list[[i]]) & !file.exists(paste0(meta$data.dir[i],"/outs/soupx/matrix.mtx"))){
    DropletUtils:::write10xCounts(
      path=paste0(meta$data.dir[i],"/outs/soupx"), #path to each sample's cellranger count output
      adj.mat.list[[i]]
    )
  }
}

# save Rho values
rhos <- list()
for(i in 1:length(soup.list.est)){
  rhos[[i]] <- mean(soup.list.est[[i]]$metaData$rho)
}
rhos <- do.call(rbind,rhos)
meta$soupx.rho <- rhos

# Save metadata file with the Rho values
write.table(x = meta, 
            file = "Human_FT_Healthy_meta_2_rho.csv",
            sep = ",",
            row.names = FALSE)



## Read in the count matrices ##
mat.list <- list()
soupx.used <- list()

for(i in 1:length(meta$data.dir)){ 
  if(file.exists(paste0(meta$data.dir[i], '/soupx'))){ #first try soupx
    cat("Reading #",i, ": ", meta$data.dir[i], ' \n')
    mat.list[[i]] <- Read10X(data.dir = paste0(meta$data.dir[i],"/soupx"))
    soupx.used[[i]] <- T
  }else if(file.exists(paste0(meta$data.dir[i], '/outs/filtered_feature_bc_matrix'))){ #then try cellranger outputs
    cat("Reading #",i, ": ", meta$data.dir[i], ' \n')
    mat.list[[i]] <- Read10X(data.dir = paste0(meta$data.dir[i], '/outs/filtered_feature_bc_matrix'))
    soupx.used[[i]] <- F
  }else{
    cat("Data not found for # ", i, " (", meta$data.dir[i], ")", "\n")
    soupx.used[[i]] <- NULL
  }
}

meta$soupx.used <- unlist(soupx.used)
cat(sum(unlist(lapply(mat.list, ncol))),"cells (total) loaded...\n")

### Seurat ###
seur.list <- list()

# Initialize Seurat objects
num.cores <- 5 # Can go higher (maybe 15-20 cores) - 5 cores takes ~40min
cl <- makeCluster(num.cores)

seur.list <- mclapply( 
  mat.list,
  FUN = function(mat){
    return(CreateSeuratObject(
      counts = mat, 
      project = 'human_FT'
    ))
  },
  mc.cores = num.cores
)  
stopCluster(cl)

for(i in 1:length(seur.list)){
  cat(' #####################################\n',
      '### Processing dataset number ', i, '###\n',
      '#####################################\n')
  # Add meta data
  for(md in colnames(meta)){
    seur.list[[i]][[md]] <- meta[[md]][i]
  }
  # add %MT
  seur.list[[i]][["percent.mt"]]  <- PercentageFeatureSet(seur.list[[i]], 
                                                           features = c("TrnP","TrnT","CYTB","TrnE","ND6","ND5","TrnL2",   
                                                                        "TrnS2","TrnH","ND4","ND4L","TrnR","ND3","TrnG",
                                                                        "COX3","ATP6","ATP8","TrnK","COX2","TrnD","TrnS1",
                                                                        "COX1","TrnY","TrnC","TrnN","TrnA","TrnW","ND2","TrnM",
                                                                        "TrnQ","TrnI","ND1","TrnL1","mt-Rnr2","TrnV","mt-Rnr1",
                                                                        "TrnF")) # Note: This is a list from ChrM from the Ref Genome (mm39)
  
}

cat((sum(unlist(lapply(mat.list, ncol)))-sum(unlist(lapply(seur.list, ncol)))),"cells (total) removed...\n")

# Preprocess seurat objects
seuPreProcess <- function(seu, assay='RNA', n.pcs=50, res=0.8){
  # NormalizeData(seu) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
  pca.name = paste0('pca_', assay)
  pca.key = paste0(pca.name,'_')
  umap.name = paste0('umap_', assay)
  
  seu = NormalizeData(
    seu
  ) %>% FindVariableFeatures(
    assay = assay,
    selection.method = "vst",
    nfeatures = 2000,
    verbose = F
  ) %>% ScaleData(
    assay = assay
  ) %>% RunPCA(
    assay = assay,
    reduction.name = pca.name,
    reduction.key = pca.key,
    verbose = F,
    npcs = n.pcs
  )
  
  #find pcs to use
  tmp.var <- (seu@reductions[[pca.name]]@stdev)^2
  var.cut <- 0.95*sum(tmp.var)
  j=0
  var.sum = 0
  while(var.sum < 0.95*var.cut){
    j = j + 1
    var.sum <- var.sum + tmp.var[j]
  }
  n.pcs.use = j
  
  # FindNeighbors %>% RunUMAP, FindClusters
  seu <- FindNeighbors(
    seu,
    reduction = pca.name,
    dims = 1:n.pcs.use,
    force.recalc = TRUE,
    verbose = FALSE
  ) %>% RunUMAP(
    reduction = pca.name,
    dims = 1:n.pcs.use,
    reduction.name=umap.name
  )
  
  seu@reductions[[umap.name]]@misc$n.pcs.used <- n.pcs.use
  
  seu <- FindClusters(object = seu,resolution = res)
  seu[[paste0('RNA_res.',res)]] <- as.numeric(seu@active.ident)
  
  return(seu)
}

seur.list <- lapply(seur.list, seuPreProcess)


### Identify Multiplet Rate w/ Linear Model ###

estimateDoubletRate <- function(seur.list, doublet.dist=NULL){
  if(is.null(doublet.dist)){
    doublet.dist <- data.frame(cells.recovered=c(500, 1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000),
                               multi.rate=     c(0.4,  0.8,  1.6,  2.3,  3.1,  3.9,  4.6,  5.4,  6.1,  6.9,   7.6)
    )
  }
  
  fit <- lm(multi.rate~cells.recovered, data = doublet.dist)
  fit.func <- function(x){
    return(as.numeric(fit$coefficients['cells.recovered']*x + fit$coefficients['(Intercept)']))
  }
  
  ncells.list <- lapply(seur.list, ncol)
  out.list <- lapply(ncells.list, fit.func)
  return(unlist(out.list))
}

meta$Multiplet_Rate <- estimateDoubletRate(seur.list)

### DoubletFinder on RNA for Eack Individual Dataset ###

bcmvn <- list()
pK <- list()
homotypic.prop <- list()
nExp_poi <- list()
nExp_poi.adj <- list()

## Prepare Doublet Estimation ##

for(i in 1:length(seur.list)){
  cat(' --------------------------------------------\n',
      '--- DoubletFinder for dataset number ', i, '---\n',
      '--------------------------------------------\n')
  
  ## pK Identification (no ground-truth)
  bcmvn[[i]]<- paramSweep_v3(             
    # pN-pK parameter sweeps on a 10,000-cell subset
    seu=seur.list[[i]], 
    PCs = 1:seur.list[[i]]@reductions$umap_RNA@misc$n.pcs.used, 
  ) %>% summarizeSweep(
    # computing the bimodality coefficient across pN and pK parameter space
    GT = FALSE
  ) %>% find.pK() 
  # Computes and visualizes the mean-variance normalized bimodality coefficient (BCmvn) score for each pK value tested during doubletFinder_ParamSweep
  
  ## Pull out max of bcmvn
  pK[[i]] <- as.numeric(as.character(bcmvn[[i]]$pK[bcmvn[[i]]$BCmetric==max(bcmvn[[i]]$BCmetric)])) # ugly, but functional...
  
  ## Homotypic Doublet Proportion Estimate
  homotypic.prop[[i]] <- modelHomotypic(seur.list[[i]]$seurat_clusters) 
  
  nExp_poi[[i]] <- round(meta$Multiplet_Rate[i]/100*length(colnames(seur.list[[i]])))  # Rate is 0.0242 for 5k "Target for Cell Recovery"
  nExp_poi.adj[[i]] <- round(nExp_poi[[i]]*(1-homotypic.prop[[i]]))
}

## Run DoubletFinder ##

for(i in 1:length(seur.list)){
  seur.list[[i]] <- 
    doubletFinder_v3( # just changed it so the output metadata column name is customizable
      seu=seur.list[[i]], 
      PCs = 1:seur.list[[i]]@reductions$umap_RNA@misc$n.pcs.used,
      pN = 0.25, #default value
      pK= pK[[i]], 
      nExp = nExp_poi.adj[[i]],  
      reuse.pANN = F
    )
}



### Merging and Integration ###
## Merge datasets ##

# Add a prefix to the cell IDs so that cell IDs are NOT merged when the datasets are merged
Sample.ID <- meta$Sample

# Merge the datasets together
All.merged <- merge(seur.list[[1]], y = seur.list[2], add.cell.ids = Sample.ID[1:2])

# Save as RDS file
saveRDS(All.merged, file = "20260824_Injured_Mouse_All_Cells.rds")

# Load RDS
All.merged <- readRDS(file = "20260824_Injured_Mouse_All_Cells.rds", refhook = NULL)


### Seurat workflow + Harmony integration ###

# Need to normalize and run PCA before running Harmony
All.merged <- NormalizeData(object = All.merged, assay = 'RNA')
All.merged <- FindVariableFeatures(object = All.merged, assay = 'RNA', selection.method = 'vst', nfeatures = 2000)
All.merged <- ScaleData(object = All.merged, assay = 'RNA')
All.merged <- RunPCA(object = All.merged, assay = 'RNA', features = VariableFeatures(object = All.merged),
                     reduction.name = 'pca_RNA', reduction.key = 'pca_RNA_')

# Determine the 'dimensionality' of the dataset
ElbowPlot(All.merged,
          reduction = 'pca_RNA',
          ndims = 50) 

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

max_pcs <- npcs(seu = All.merged, var.toal = 0.95, reduction = 'pca_RNA')

# Run Harmony
gc()

#All.merged <- RunHarmony(All.merged, 
#                         group.by.vars = "Sample", 
#                         reduction = "pca_RNA", 
#                         assay = "RNA", 
#                         plot_convergence = TRUE)

# Normal Seurat clustering
All.merged <- FindNeighbors(object = All.merged, 
                            reduction = "pca_RNA",
                            k.param = 70, 
                            dims = 1:max_pcs, 
                            graph.name = 'no_harmony')

All.merged <- FindClusters(object = All.merged, 
                           resolution = 0.7, 
                           graph.name = 'no_harmony')

# Set Python UMAP via reticulate
umap.method = 'umap-learn'
metric = 'correlation'

All.merged <- RunUMAP(object = All.merged, 
                      reduction = "pca_RNA", 
                      dims = 1:max_pcs)

# UMAP 
DimPlot(object = All.merged, 
        reduction = 'umap',
        group.by = 'Injury_Status',
        repel = TRUE, 
        label = TRUE, 
        pt.size = 0.0001, 
        label.size = 5,
        raster = F) + 
  labs(title = 'Colored by Cluster')

VlnPlot(object = All.merged, features = 'Cdk1', 
        group.by = 'Injury_Status')

DotPlot(object = All.merged, features = 'Wwtr1', 
        group.by = 'Injury_Status')

FeaturePlot(object = All.merged,features = "Wwtr1")

## Function to Reduce Meta Data Columns ##

df <- as.data.frame(All.merged@meta.data)

Classify_Doublets <- select(df, contains("DF.c"))
Classify_Doublets2 <- data.frame(na.omit(unlist(Classify_Doublets)))

DF_values <- select(df, contains("pANN_0"))
pANN_Values <- data.frame(na.omit(unlist(DF_values)))

df$Classify_Doublets <- Classify_Doublets2[,1]
df$DF_values <- pANN_Values[,1]

df$Classify_Doublets 
df$DF_values


df <- df[,!names(df) %in% colnames(Classify_Doublets)]
df <- df[,!names(df) %in% colnames(DF_values)]

df


All.merged@meta.data <- df

## Save File ##

saveRDS(All.merged, file = "20260824_Injured_Mouse_LQ_Cells.rds")


LQ_Cells <- readRDS(file = "20260824_Injured_Mouse_LQ_Cells.rds", refhook = NULL)


FeaturePlot(All.merged, features = 'Spdef')+
  scale_color_viridis_c(option="F",begin=.4,end=0.99, direction = -1)+
  theme(plot.title = element_text(size = 32,face = "bold.italic"))

FeaturePlot(All.merged, features = 'percent.mt' , raster=FALSE)+
  scale_color_viridis_c(option="F",begin=.4,end=0.99, direction = -1)+
  theme(plot.title = element_text(size = 32,face = "bold"))

FeaturePlot(All.merged, features = 'nCount_RNA', raster=FALSE)+
  scale_color_viridis_c(option="F",begin=.4,end=0.99, direction = -1)+
  theme(plot.title = element_text(size = 32,face = "bold"))

FeaturePlot(All.merged, features = 'nFeature_RNA', raster=FALSE)+
  scale_color_viridis_c(option="F",begin=.4,end=0.99, direction = -1)+
  theme(plot.title = element_text(size = 32,face = "bold"))

DimPlot(object = All.merged, 
        reduction = 'umap', 
        group.by = "seurat_clusters", 
        repel = TRUE, 
        label = T, 
        pt.size = 0.0001, 
        label.size = 5,
        raster = F,
        shuffle = T) + 
  labs(title = 'Colored by Cluster')


### Remove low_quality cells ###

HQ_Cells <- subset(All.merged, subset = percent.mt < 30 &
                     nFeature_RNA > 200 & nCount_RNA > 750 )



# Save as RDS file
saveRDS(HQ_Cells, file = "20260824_Injured_Mouse_HQ_Cells.rds")

# Load RDS
HQ_Cells <- readRDS(file = "20260824_Injured_Mouse_HQ_Cells.rds", refhook = NULL)


### Seurat workflow + Harmony integration (without doublets) ###

# Need to normalize and run PCA before running Harmony
HQ_Cells <- NormalizeData(object = HQ_Cells, assay = 'RNA')
HQ_Cells <- FindVariableFeatures(object = HQ_Cells, assay = 'RNA', selection.method = 'vst', nfeatures = 2000)
HQ_Cells <- ScaleData(object = HQ_Cells, assay = 'RNA')
HQ_Cells <- RunPCA(object = HQ_Cells, assay = 'RNA', features = VariableFeatures(object = HQ_Cells),
                   reduction.name = 'pca_RNA', reduction.key = 'pca_RNA_')

# Determine the 'dimensionality' of the dataset
ElbowPlot(HQ_Cells,
          reduction = 'pca_RNA',
          ndims = 50) 

# Calculate the number of PCs that contain some proportion (95%) of the variance
max_pcs <- npcs(seu = HQ_Cells, var.toal = 0.95, reduction = 'pca_RNA')


# Normal Seurat clustering
HQ_Cells <- FindNeighbors(object = HQ_Cells, 
                          reduction = "pca_RNA", 
                          k.param = 70, 
                          dims = 1:max_pcs, 
                          graph.name = 'no_harmony')

HQ_Cells <- FindClusters(object = HQ_Cells, resolution = 0.7, 
                         graph.name = 'no_harmony')

# Set Python UMAP via reticulate
umap.method = 'umap-learn'
metric = 'correlation'

HQ_Cells <- RunUMAP(object = HQ_Cells, 
                    reduction = "pca_RNA", 
                    dims = 1:max_pcs)

# UMAP 
DimPlot(object = HQ_Cells, 
        reduction = 'umap', 
        group.by = "seurat_clusters", 
        repel = TRUE, 
        label = TRUE, 
        pt.size = 0.01, 
        label.size = 5,
        raster = F) + 
  labs(title = 'Colored by Cluster')


DimPlot(object = HQ_Cells, 
        reduction = 'umap', 
        group.by = "Injury_Status", 
        repel = TRUE, 
        label = TRUE, 
        pt.size = 0.01, 
        label.size = 5,
        raster = F,
        shuffle = T) + 
  labs(title = 'Colored by Cluster')



FeaturePlot(HQ_Cells, features = 'Postn')+
  scale_color_viridis_c(option="F",begin=.4,end=0.99, direction = -1)+
  theme(plot.title = element_text(size = 32,face = "bold.italic"))



HQ_Cells_Markers <- FindAllMarkers(HQ_Cells,
                           max.cells.per.ident = 5000)

write.csv(HQ_Cells_Markers, file = "20260824_All_Cell_Injury_Markers.csv")



Ov_Named <- RenameIdents(HQ_Cells, 
                         '0' = "Fibroblast 1", 
                         '1' = "Fibroblast 2", 
                         '2' = "Fibroblast 3",
                         '3' = "Fibroblast 4", 
                         '4' = "Secretory Epithelial", 
                         '5' = "Stem-like Epithelial", 
                         '6' = "T/NK Cell",
                         '7' = "Ciliated Epithelial",
                         '8' = "Intermediate Epithelial", 
                         '9' = "Epithelial/Fibroblast", 
                         '10' = "Smooth Muscle", 
                         '11' = "Erythrocyte")


Ov_Named@active.ident <- factor(x = Ov_Named@active.ident, 
                                levels = 
                                  c("Fibroblast 1",
                                    "Fibroblast 2", 
                                    "Fibroblast 3",
                                    "Fibroblast 4", 
                                    "Smooth Muscle",
                                    "Epithelial/Fibroblast", 
                                    "Secretory Epithelial", 
                                    "Stem-like Epithelial", 
                                    "Intermediate Epithelial",
                                    "Ciliated Epithelial",
                                    "T/NK Cell",
                                    "Erythrocyte"))



saveRDS(Ov_Named, file = "20260826_Mouse_Injury_All_Named_Cells.rds")


#### Figure 8A ####

Ov_Named <- readRDS(file = "20260826_Mouse_Injury_All_Named_Cells.rds", 
                    refhook = NULL)


Fibroblasts <- c('#FFA500' , '#F76512' ,'#FF8030', '#EFB261')   # Oranges
Muscle <- c('#FF2C2C') # Reds
FiboEpi <- "#FFE0B3" # Reddish Brown
Epi <-c('#CCCCFF','#8A2BE2','#604791','#DF73FF') # Blues/Purples
Immune <- c( "#238B45","#FC86AA") # Contrast


colors <- c(Fibroblasts, Muscle, FiboEpi, Epi, Immune)


p1 <- DimPlot(
  Ov_Named,
  reduction='umap',
  cols=colors,
  pt.size = 0.5,
  label.size = 4,
  label.color = "black",
  repel = TRUE,
  label=F) +
  NoLegend() +
  labs(x="UMAP_1",y="UMAP_2")

LabelClusters(p1, id="ident", color = "black", repel = T , size = 4, box.padding = .75)

ggsave(filename = "20260825_Mouse_Injury_umap.pdf", plot = p1, width = 12, height = 8, dpi = 600)



#### Figure 8B ####


features <- c("Dcn","Col1a1",           # Fibroblasts    
              "Ramp3", "Htra3", "Plac9a", "Slit2", 
              "Cacna1d", "Sfrp2" , "Pi16", "Ccl11",
              "Acta2","Myh11","Myl9", "Actg2",   # Smooth Muscle
              "Epcam","Krt8",           # Epithelial
              "Ovgp1",  "Upk1a",              # Secretory Epithelial
              "Slc1a3","Pax8","Itga6",         # Stem-like Epithelial 
              "Trp73", "Agbl4", "Dnah12", # Intermediate Epithelial
              "Foxj1", "Fam183b", "Tppp3"  ,          # Ciliated Epithelial
              "Ptprc",                  # Immune                            
              "Cd8a","Cd4","Cd3e",      # T-Cell                            
              "Klrc1","Runx3",          # T/NK Cell
              "Ccl5", "Cd52",
              "Hbb-bs", "Hba-a1") # Erythrocytes



all_dp <- DotPlot(object = Ov_Named,                    # Seurat object
                  assay = 'RNA',                        # Name of assay to use.  Default is the active assay
                  features = features,                  # List of features (select one from above or create a new one)
                  cols =  c('grey','#FFA500'),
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
  scale_y_discrete(limits = rev(levels(Ov_Named)))+
  theme(legend.title = element_text(size = 14))



               
               


ggsave(filename = "20260825_All_Markers_Dot_Plot_Mouse_Injury.pdf", plot = all_dp, width = 18, height = 10, dpi = 600)

#### Figure 8C ####

### Fibroblast Subset ###

Ov_Named <- readRDS(file = "20260826_Mouse_Injury_All_Named_Cells.rds", 
                    refhook = NULL)



Fibro_Injury <- subset(Ov_Named, idents = c("Fibroblast 1",
                                            "Fibroblast 2",
                                            "Fibroblast 3",
                                            "Fibroblast 4"))
                                    



Fibro_Injury$Injury_Status <- 
  factor(Fibro_Injury$Injury_Status, levels = c('Not Injured', 
                                     'Injured'))

colors <- c('grey' , '#f0132c')

Fibro_Injured_POSTN <- VlnPlot(Fibro_Injury, features = "Postn", 
                       split.by = 'Injury_Status', 
                       pt.size = 0,
                       cols = colors)


POSTN_data <- FetchData(
  Fibro_Injury,
  vars = c("Postn", "Injury_Status")
) %>%
  mutate(Cell = Idents(Fibro_Injury)[rownames(.)])

POSTN_stats <- POSTN_data %>%
  group_by(Cell, Injury_Status) %>%
  summarise(
    Mean = mean(Postn, na.rm = TRUE),
    SD = sd(Postn, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  )

POSTN_stats


ggsave(filename = "20260825_Injury_Fibro_Postn_Vln.pdf", 
       plot = Fibro_Injured_POSTN, width = 12, height = 8, dpi = 600)


#### Figure 8H ####

### Epithelial Subset ###

Ov_Named <- readRDS(file = "20260826_Mouse_Injury_All_Named_Cells.rds", 
                    refhook = NULL)



Epi_Injury <- subset(Ov_Named, idents = c("Secretory Epithelial", 
                                            "Stem-like Epithelial", 
                                            "Intermediate Epithelial",
                                            "Ciliated Epithelial"))



# Need to Normalize and Run PCA before Running Harmony ##

Epi_Injury <- NormalizeData(object = Epi_Injury, assay = 'RNA')
Epi_Injury <- FindVariableFeatures(object = Epi_Injury, assay = 'RNA', selection.method = 'vst', nfeatures = 2000)
Epi_Injury <- ScaleData(object = Epi_Injury, assay = 'RNA')
Epi_Injury <- RunPCA(object = Epi_Injury, assay = 'RNA', features = VariableFeatures(object = Epi_Injury),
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

pcs <- npcs(seu = Epi_Injury, var.toal = 0.95, reduction = 'pca_RNA')

## Normal Seurat clustering ##

Epi_Injury <- FindNeighbors(object = Epi_Injury, 
                                   reduction = "pca_RNA",
                                   k.param = 70, 
                                   dims = 1:pcs, 
                                   graph.name = 'no_harmony')

Epi_Injury <- FindClusters(object = Epi_Injury, 
                                  resolution = 0.4, 
                                  graph.name = 'no_harmony')


## Set Python UMAP via reticulate ##

umap.method = 'umap-learn'
metric = 'correlation'

Epi_Injury <- RunUMAP(object = Epi_Injury, 
                             reduction = "pca_RNA", dims = 1:pcs)


Epi_Injury <- subset(Epi_Injury, idents = c("0",
                                          "1",
                                          "2",
                                          "3"))



Epi_Injury_Named <- RenameIdents(Epi_Injury, 
                         '0' = "Secretory", 
                         '1' = "Stem/Progenitor", 
                         '2' = "Ciliated",
                         '3' = "Pre-ciliated")


Epi_Injury_Named@active.ident <- factor(x = Epi_Injury_Named@active.ident, 
                                levels = 
                                  c("Secretory",
                                    "Stem/Progenitor", 
                                    "Pre-ciliated",
                                    "Ciliated"))



saveRDS(Epi_Injury_Named, file = "20260826_Mouse_Injury_Epi_Named_Cells.rds")

### Skip Preparation of Object ###

Epi_Injury_Named <- readRDS(file = "20260826_Mouse_Injury_Epi_Named_Cells.rds", 
                    refhook = NULL)


epi_injured_umap <- DimPlot(object = Epi_Injury_Named,                # Seurat object  
                    reduction = 'umap',                 # Axes for the plot (UMAP, PCA, etc.) 
                    repel = TRUE,                       # Whether to repel the cluster labels
                    label = FALSE,                       # Whether to have cluster labels 
                    cols = c("#B20224", 
                             "#35EFEF", 
                             "#EA68E1", 
                             "#9000C6"), 
                    
                    pt.size = 0.6,                      # Size of each dot is (0.1 is the smallest)
                    label.size = 0.5) +                   # Font size for labels    
  # You can add any ggplot2 1customizations here
  labs(title = 'Colored by Cluster')+        # Plot title
  NoLegend() +
  labs(x="UMAP_1",y="UMAP_2")

ggsave(filename = "20260826_Mouse_Injury_epi_umap.pdf", 
       plot = epi_injured_umap, width = 12, height = 8, dpi = 600)



#### Figure 8I ####

distal_features <- c("Krt8","Epcam",
                     "Upk1a", "Thrsp","Spdef",
                     "Slc1a3","Cd44","Sox9",
                     "Ovgp1","Sox17","Pax8", "Egr1",
                     "Itga6", 
                     "Prom1", "Agbl4", "Trp73", "Mapk10",
                     "Foxj1","Fam183b")



epi_dp <- DotPlot(object = Epi_Injury_Named,                    # Seurat object
                  assay = 'RNA',                        # Name of assay to use.  Default is the active assay
                  features = distal_features,                  # List of features (select one from above or create a new one)
                  cols =  c('grey','#FFA500'),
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
  scale_y_discrete(limits = rev(levels(Epi_Injury_Named)))+
  theme(legend.title = element_text(size = 14))

  

write.csv(epi_dp$data, "Fig8I.csv", row.names = FALSE)

ggsave(filename = "20260826_Injury_epi_dot_plot.pdf", plot = epi_dp, width = 8.3, height = 4.0625, dpi = 600)


#### Figure 8J ####


cell_types <- levels(Idents(Epi_Injury_Named))  # or unique(Lengyel_AvF_Epi_Named$cells) if stored in metadata

marker_results <- list()

# Find differentially expressed markers in each epithelial cell label #

for (ct in cell_types) {
  
  message("Running: ", ct)
  
  sub_obj <- subset(Epi_Injury_Named, idents = ct)
  Idents(sub_obj) <- sub_obj$Injury_Status   # switch ident to Location for this comparison
  
  # skip if either group has too few cells
  cell_counts <- table(Idents(sub_obj))
  if (!all(c("Injured", "Not Injured") %in% names(cell_counts)) || 
      any(cell_counts[c("Injured","Not Injured")] < 3)) {
    message("  Skipping ", ct, "  insufficient cells in one group")
    next
  }
  
  markers <- FindMarkers(sub_obj, 
                         ident.1 = "Injured", 
                         ident.2 = "Not Injured",
                         test.use = "wilcox",   # default; see note below on alternatives
                         logfc.threshold = 0.1,
                         min.pct = 0.1)
  
  markers$gene <- rownames(markers)
  markers$cell_type <- ct
  
  marker_results[[ct]] <- markers
  
  # save individually
  write.csv(markers, 
            file = paste0("InjuredVsUninjured_", gsub("[/ ]", "_", ct), "_markers.csv"),
            row.names = FALSE)
}


all_markers <- bind_rows(marker_results, .id = "cell_type")

write.csv(all_markers, "InjuredVsUninjured_allCellTypes_markers.csv", row.names = FALSE)


### Plot Effect Size ###

state_summary <- all_markers %>%
  group_by(cell_type) %>%
  summarise(
    n_effect_gt1 = sum(avg_log2FC > .75, na.rm = TRUE)
  ) %>%
  arrange(desc(n_effect_gt1))

effect_epi <- ggplot(
  state_summary,
  aes(
    x = reorder(cell_type, n_effect_gt1),
    y = n_effect_gt1
  )
) +
  geom_col(
    fill = "#D73027",
    width = 0.7
  ) +
  geom_text(
    aes(label = n_effect_gt1),
    hjust = -0.15,
    size = 3.5
  ) +
  coord_flip() +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    x = "Epithelial cell state",
    y = "Genes with |log2FC| > 0.75"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    plot.margin = margin(5.5, 15, 5.5, 5.5)
  )

effect_epi$data


ggsave(filename = "20260826_epi_cell_state_upregulated genes.pdf", plot = effect_epi, width = 8.3, height = 4.0625, dpi = 600)


#### Figure 8K ####

### Epithelial Features of Mouse Injury and Human Fimbriae Tile Plot ###

## Load Samples ##

AvF_Epi_Cells <- readRDS(file = 
                           "../human_FT_samples/All_Healthy_Human_FT/20260820_AvF_Epi_Cells_Named.rds", 
                         refhook = NULL)

x <- read.csv('../human_FT_samples/All_Healthy_Human_FT/20260723_ID_to_Samples.csv')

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



Epi_Injury_Named <- readRDS(file = 
                              "20260826_Mouse_Injury_Epi_Named_Cells.rds", 
                            refhook = NULL)


colors <- c('grey' , '#f0132c')

colors <- c("#B20224", 
            "#35EFEF", 
            "#EA68E1", 
            "#9000C6")


### Ciliated ###

# Load Differenatial marker Plots #

DEs_Injury <- read.csv('Mouse_Injury_Features/InjuredVsUninjured_Ciliated_markers.csv')

DEs_Fimbria <- read.csv('Human_Fimbria_Features/20260820_FimbriaVsAmpulla_CFAP299+_Ciliated_markers.csv')



# Rank Order # 
DEs_Fimbria <- DEs_Fimbria[order(DEs_Fimbria$avg_log2FC, decreasing = TRUE), ]

DEs_Fimbria$rank <- seq_len(nrow(DEs_Fimbria))

DEs_Fimbria <- DEs_Fimbria[DEs_Fimbria$avg_log2FC > 0, ]

DEs_Fimbria <- DEs_Fimbria %>%
  mutate(norm_rank = 1 - (rank - 1) / (n() - 1))



DEs_Injury <- DEs_Injury[order(DEs_Injury$avg_log2FC, decreasing = TRUE), ]

DEs_Injury$rank <- seq_len(nrow(DEs_Injury))

DEs_Injury <- DEs_Injury[DEs_Injury$avg_log2FC > 0, ]

DEs_Injury <- DEs_Injury %>%
  mutate(norm_rank = 1 - (rank - 1) / (n() - 1))

DEs_Injury$gene <- toupper(DEs_Injury$gene)




shared_genes <- intersect(
  DEs_Fimbria$gene,
  DEs_Injury$gene
)


rank_comparison <- DEs_Fimbria %>%
  select(gene, 
         avg_log2FC_Fimbria = avg_log2FC, 
         norm_rank_fimbria = norm_rank) %>%
  inner_join(
    DEs_Injury %>%
      select(gene, 
             avg_log2FC_Injury = avg_log2FC,
             norm_rank_injury = norm_rank),
    by = "gene"
  )



rank_comparison <- rank_comparison %>%
  mutate(shared_rank = norm_rank_fimbria + norm_rank_injury)



top20 <- rank_comparison[order(rank_comparison$shared_rank, decreasing = TRUE), ][1:20, ]

tile_df <- rbind(
  data.frame(
    gene = top20$gene,
    condition = "Fimbria",
    avg_log2FC = top20$avg_log2FC_Fimbria
  ),
  data.frame(
    gene = top20$gene,
    condition = "Injury",
    avg_log2FC = top20$avg_log2FC_Injury
  )
)

gene_order <- top20$gene[order(top20$shared_rank, decreasing = TRUE)]

tile_df$gene <- factor(tile_df$gene, levels = rev(gene_order))

tops <- ggplot(tile_df, aes(x = condition, y = gene, fill = avg_log2FC)) +
  geom_tile() +
  scale_fill_gradient(
    low = "white",
    high = "#9000C6",
    limits = c(0,1.5)
  ) +
  theme_classic() +
  labs(
    x = NULL,
    y = NULL,
    fill = "avg log2FC"
  )


ggsave(filename = "20261002_Cilia_Top20_Injury_Fimb_Genes.pdf", 
       plot = tops, width = 8, height = 12, dpi = 600)



### Pre-Ciliated ###

# Load Differenatial marker Plots #

DEs_Injury <- read.csv('Mouse_Injury_Features/InjuredVsUninjured_Pre-ciliated_markers.csv')

DEs_Fimbria <- read.csv('Human_Fimbria_Features/20260820_FimbriaVsAmpulla_AGBL4+_MAPK8+_Pre-Ciliated_markers.csv')

# Mouse Pre-Ciliated #
pre_ciliated_mo <- subset(Epi_Injury_Named, 
                          idents = c("Pre-ciliated"))

# Human Pre-Ciliated #

pre_ciliated_hu <- subset(AvF_Epi_Cells, 
                          idents = c("AGBL4+/MAPK8+ Pre-Ciliated"))

Idents(pre_ciliated_hu) <- pre_ciliated_hu$Location

pre_ciliated_hu@active.ident <- factor(x=pre_ciliated_hu@active.ident,
                                       levels = c("Ampulla" , "Fimbria"))

# Rank Order # 
DEs_Fimbria <- DEs_Fimbria[order(DEs_Fimbria$avg_log2FC, decreasing = TRUE), ]

DEs_Fimbria$rank <- seq_len(nrow(DEs_Fimbria))

DEs_Fimbria <- DEs_Fimbria[DEs_Fimbria$avg_log2FC > 0, ]

DEs_Fimbria <- DEs_Fimbria %>%
  mutate(norm_rank = 1 - (rank - 1) / (n() - 1))



DEs_Injury <- DEs_Injury[order(DEs_Injury$avg_log2FC, decreasing = TRUE), ]

DEs_Injury$rank <- seq_len(nrow(DEs_Injury))

DEs_Injury <- DEs_Injury[DEs_Injury$avg_log2FC > 0, ]

DEs_Injury <- DEs_Injury %>%
  mutate(norm_rank = 1 - (rank - 1) / (n() - 1))

DEs_Injury$gene <- toupper(DEs_Injury$gene)




shared_genes <- intersect(
  DEs_Fimbria$gene,
  DEs_Injury$gene
)


rank_comparison <- DEs_Fimbria %>%
  select(gene, 
         avg_log2FC_Fimbria = avg_log2FC, 
         norm_rank_fimbria = norm_rank) %>%
  inner_join(
    DEs_Injury %>%
      select(gene, 
             avg_log2FC_Injury = avg_log2FC,
             norm_rank_injury = norm_rank),
    by = "gene"
  )



rank_comparison <- rank_comparison %>%
  mutate(shared_rank = norm_rank_fimbria + norm_rank_injury)



top20 <- rank_comparison[order(rank_comparison$shared_rank, decreasing = TRUE), ][1:20, ]

tile_df <- rbind(
  data.frame(
    gene = top20$gene,
    condition = "Fimbria",
    avg_log2FC = top20$avg_log2FC_Fimbria
  ),
  data.frame(
    gene = top20$gene,
    condition = "Injury",
    avg_log2FC = top20$avg_log2FC_Injury
  )
)

gene_order <- top20$gene[order(top20$shared_rank, decreasing = TRUE)]

tile_df$gene <- factor(tile_df$gene, levels = rev(gene_order))

tops <- ggplot(tile_df, aes(x = condition, y = gene, fill = avg_log2FC)) +
  geom_tile() +
  scale_fill_gradient(
    low = "white",
    high = "#EA68E1",
    limits = c(0,1.5)
  ) +
  theme_classic() +
  labs(
    x = NULL,
    y = NULL,
    fill = "avg log2FC"
  )


ggsave(filename = "20261002_Pre_Cilia_Top20_Injury_Fimb_Genes.pdf", 
       plot = tops, width = 8, height = 12, dpi = 600)




### Progenitor ###

# Load Differenatial marker Plots #

DEs_Injury <- read.csv('Mouse_Injury_Features/InjuredVsUninjured_Stem_Progenitor_markers.csv')

DEs_Fimbria <- read.csv('Human_Fimbria_Features/20260820_FimbriaVsAmpulla_PAX8+_LGR5+_Progenitor_markers.csv')

# Rank Order # 
DEs_Fimbria <- DEs_Fimbria[order(DEs_Fimbria$avg_log2FC, decreasing = TRUE), ]

DEs_Fimbria$rank <- seq_len(nrow(DEs_Fimbria))

DEs_Fimbria <- DEs_Fimbria[DEs_Fimbria$avg_log2FC > 0, ]

DEs_Fimbria <- DEs_Fimbria %>%
  mutate(norm_rank = 1 - (rank - 1) / (n() - 1))



DEs_Injury <- DEs_Injury[order(DEs_Injury$avg_log2FC, decreasing = TRUE), ]

DEs_Injury$rank <- seq_len(nrow(DEs_Injury))

DEs_Injury <- DEs_Injury[DEs_Injury$avg_log2FC > 0, ]

DEs_Injury <- DEs_Injury %>%
  mutate(norm_rank = 1 - (rank - 1) / (n() - 1))

DEs_Injury$gene <- toupper(DEs_Injury$gene)




shared_genes <- intersect(
  DEs_Fimbria$gene,
  DEs_Injury$gene
)


rank_comparison <- DEs_Fimbria %>%
  select(gene, 
         avg_log2FC_Fimbria = avg_log2FC, 
         norm_rank_fimbria = norm_rank) %>%
  inner_join(
    DEs_Injury %>%
      select(gene, 
             avg_log2FC_Injury = avg_log2FC,
             norm_rank_injury = norm_rank),
    by = "gene"
  )



rank_comparison <- rank_comparison %>%
  mutate(shared_rank = norm_rank_fimbria + norm_rank_injury)



top20 <- rank_comparison[order(rank_comparison$shared_rank, decreasing = TRUE), ][1:20, ]

tile_df <- rbind(
  data.frame(
    gene = top20$gene,
    condition = "Fimbria",
    avg_log2FC = top20$avg_log2FC_Fimbria
  ),
  data.frame(
    gene = top20$gene,
    condition = "Injury",
    avg_log2FC = top20$avg_log2FC_Injury
  )
)

gene_order <- top20$gene[order(top20$shared_rank, decreasing = TRUE)]

tile_df$gene <- factor(tile_df$gene, levels = rev(gene_order))

tops <- ggplot(tile_df, aes(x = condition, y = gene, fill = avg_log2FC)) +
  geom_tile() +
  scale_fill_gradient(
    low = "white",
    high = "#009E9E",
    limits = c(0,1.5)
  ) +
  theme_classic() +
  labs(
    x = NULL,
    y = NULL,
    fill = "avg log2FC"
  )


ggsave(filename = "20261002_Progenitor_Top20_Injury_Fimb_Genes.pdf", 
       plot = tops, width = 8, height = 12, dpi = 600)



### Secretory ###

# Load Differenatial marker Plots #

DEs_Injury <- read.csv('Mouse_Injury_Features/InjuredVsUninjured_Secretory_markers.csv')

DEs_Fimbria <- read.csv('Human_Fimbria_Features/20260820_FimbriaVsAmpulla_KRT7+_Secretory_markers.csv')

# Rank Order # 
DEs_Fimbria <- DEs_Fimbria[order(DEs_Fimbria$avg_log2FC, decreasing = TRUE), ]

DEs_Fimbria$rank <- seq_len(nrow(DEs_Fimbria))

DEs_Fimbria <- DEs_Fimbria[DEs_Fimbria$avg_log2FC > 0, ]

DEs_Fimbria <- DEs_Fimbria %>%
  mutate(norm_rank = 1 - (rank - 1) / (n() - 1))



DEs_Injury <- DEs_Injury[order(DEs_Injury$avg_log2FC, decreasing = TRUE), ]

DEs_Injury$rank <- seq_len(nrow(DEs_Injury))

DEs_Injury <- DEs_Injury[DEs_Injury$avg_log2FC > 0, ]

DEs_Injury <- DEs_Injury %>%
  mutate(norm_rank = 1 - (rank - 1) / (n() - 1))

DEs_Injury$gene <- toupper(DEs_Injury$gene)




shared_genes <- intersect(
  DEs_Fimbria$gene,
  DEs_Injury$gene
)


rank_comparison <- DEs_Fimbria %>%
  select(gene, 
         avg_log2FC_Fimbria = avg_log2FC, 
         norm_rank_fimbria = norm_rank) %>%
  inner_join(
    DEs_Injury %>%
      select(gene, 
             avg_log2FC_Injury = avg_log2FC,
             norm_rank_injury = norm_rank),
    by = "gene"
  )



rank_comparison <- rank_comparison %>%
  mutate(shared_rank = norm_rank_fimbria + norm_rank_injury)



top20 <- rank_comparison[order(rank_comparison$shared_rank, decreasing = TRUE), ][1:20, ]

tile_df <- rbind(
  data.frame(
    gene = top20$gene,
    condition = "Fimbria",
    avg_log2FC = top20$avg_log2FC_Fimbria
  ),
  data.frame(
    gene = top20$gene,
    condition = "Injury",
    avg_log2FC = top20$avg_log2FC_Injury
  )
)

gene_order <- top20$gene[order(top20$shared_rank, decreasing = TRUE)]

tile_df$gene <- factor(tile_df$gene, levels = rev(gene_order))

tops <- ggplot(tile_df, aes(x = condition, y = gene, fill = avg_log2FC)) +
  geom_tile() +
  scale_fill_gradient(
    low = "white",
    high = "#B20224",
    limits = c(0,1.5)
  ) +
  theme_classic() +
  labs(
    x = NULL,
    y = NULL,
    fill = "avg log2FC"
  )

tops$data

ggsave(filename = "20261002_Secretory_Top20_Injury_Fimb_Genes.pdf", 
       plot = tops, width = 8, height = 12, dpi = 600)







