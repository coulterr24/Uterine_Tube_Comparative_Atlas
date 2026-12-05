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



##### Load All Objects ####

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







Mouse_HQ_Cells <- readRDS(file = "20220805_Mouse_HQ_Cells.rds" , refhook = NULL)

Idents(Mouse_HQ_Cells) <- "Location"
Mouse_HQ_Cells <- subset(Mouse_HQ_Cells, idents = c("Distal","Proximal"))
Idents(Mouse_HQ_Cells) <- "seurat_clusters"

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


#### Figure 6A ####




Macro_sub <- subset(FT_Named, idents = c("Macrophage"))



Idents(Macro_sub) <-  "Location"

Macro_sub <- subset(Macro_sub, idents = c("Isthmus",
                                          "Ampulla",
                                          "Fimbria"))

Macro_sub@active.ident <- factor(Macro_sub$Location, levels = c("Isthmus",
                                                                "Ampulla",
                                                                "Fimbria"))


genes <- c('CCL20',
           'TIMP1',
           'LGALS1',
           'LIMK2',
           'ADGRG3',
           'FCGR3B',
           'CD163',
           'C1QB',
           'MRC1'
)


macro_reg_dp <- DotPlot(object = Macro_sub,                    # Seurat object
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


ggsave(filename = "Fig6a_Reg_Macrophage_Dot_Plot_HU.pdf", plot = macro_reg_dp, width = 6, height = 8, dpi = 600)





#### Figure 6B ####



Fibro_sub <- subset(FT_Named, idents = c("Fibroblast 1",
                                         "Fibroblast 2"))



Idents(Fibro_sub) <-  "Location"

Fibro_sub <- subset(Fibro_sub, idents = c("Isthmus",
                                          "Ampulla",
                                          "Fimbria"))

Fibro_sub@active.ident <- factor(Fibro_sub$Location, levels = c("Isthmus",
                                                                "Ampulla",
                                                                "Fimbria"))


genes <- c('KCND2',
           'POSTN',
           'KCNIP4',
           'NEGR1',
           'SCARA5',
           'CFD',
           'NOVA1',
           'GREB1L',
           'MYH11'
)


fibro_reg_dp <- DotPlot(object = Fibro_sub,                    # Seurat object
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


ggsave(filename = "Fig6B_Reg_Fibrobalst_Dot_Plot_HU.pdf", plot = fibro_reg_dp, width = 6, height = 8, dpi = 600)



#### Figure 6C ####



FT_sub <- subset(FT_Named, idents = c("Macrophage"))



FT_sub$Location <- factor(FT_sub$Location, levels = c('Isthmus', 'Ampulla', 'Fimbria'))



Mphage_CCL20 <- VlnPlot(FT_sub, features = "CCL20", 
                        group.by = 'Location', 
                        #slot = "counts",
                        pt.size = 0)

ggsave(filename = "Fig6C_human_CCL20_MPhage_cells_violin.pdf" , plot = Mphage_CCL20 , width = 15, height = 10, dpi =600)






#### Figure 6D ####




UT_sub <- subset(UT_Named, idents = c("Macrophage"))



UT_sub$Location <- factor(UT_sub$Location, levels = c('Proximal', 'Distal'))



Mphage_Ccl20 <- VlnPlot(UT_sub, features = "Ccl20", 
                        group.by = 'Location', 
                        #slot = "counts",
                        pt.size = 0)

ggsave(filename = "Fig6d_mouse_Ccl20_MPhage_cells_violin.pdf" , plot = Mphage_Ccl20 , width = 15, height = 10, dpi =600)




#### Figure 6E ####


FT_sub <- subset(FT_sub, idents = c("Fibroblast 1",
                                    "Fibroblast 2"))



FT_sub$Location <- factor(FT_sub$Location, levels = c('Isthmus', 'Ampulla', 'Fimbria'))

colors <- c('#C71585' , '#8A2BE2' , '#4B00FF')

Fibro_POSTN <- VlnPlot(FT_sub, features = "POSTN", 
                       group.by = 'Location', 
                       pt.size = 0,
                       cols = colors)


ggsave(filename = "Fig6E_human_fibro_POSTN_vln.pdf" , plot = Fibro_POSTN , width = 15, height = 10, dpi =600)



#### Figure 6F ####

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

UT_sub <- subset(UT_Named, idents = c("Fibroblast 1",
                                      "Fibroblast 2",
                                      "Fibroblast 3"))

Idents(UT_sub) <- "Location"

UT_sub <- subset(UT_sub, idents = c('Proximal', 'Distal'))


UT_sub$Location <- factor(UT_sub$Location, levels = c('Proximal', 'Distal'))


UT_sub_POSTN <- VlnPlot(UT_sub, features = "Postn", 
                        group.by = 'Location', 
                        pt.size = 0)

ggsave(filename = "Fig6F_mouse_fibro_POSTN_vln.pdf" , plot = UT_sub_POSTN , width = 15, height = 10, dpi =600)


