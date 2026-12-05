getwd()
setwd("/local/workdir/cqr3/human_FT_samples/All_Healthy_Human_FT/")
getwd()


#### Load Libraries and Functions ####
library(dplyr) # Click Manually - 1.1.0
library(ggplot2) # Click Manually - 3.4.0
library(patchwork) # Click V 1.1.2
library(Seurat) # Click Manually? - 4.3.0
library(harmony)

library(cowplot) # Click Manually - 1.1.0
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
library(grid)

#### Load All Cell Objects ####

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

Mouse_HQ_Cells <- readRDS(file = "20220810_Filtered_Distal_MO_Cells.rds" , refhook = NULL)

UT_Named <- RenameIdents(Mouse_HQ_Cells, 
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


UT_Named@active.ident <- factor(x = UT_Named@active.ident, 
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

UT_Named <- SetIdent(UT_Named, value = UT_Named@active.ident)



UT_Named <- subset(UT_Named, 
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



#### Supp Figure 6A ####

mo_features <- c("Fkbp5",
                 "Msln","Lrrn4",   
                 "Kit" ,"Aif1", "Jchain",
                 "Cd3e",
                 "Ptprc", 
                 "Krt8", "Epcam",
                 "Lyve1", "Vwf",
                 "Mcam",
                 "Acta2","Myh11", 
                 "Col1a1","Vim")               


hu_features <- c( "FKBP5",
                  "MSLN", "LRRN4",
                  "KIT", "AIF1", "JCHAIN",
                  "CD3E",
                  "PTPRC",
                  "KRT8", "EPCAM",
                  "LYVE1", "VWF",
                  "MCAM",
                  "ACTA2", "MYH11",
                  "COL1A1", "VIM")            

mo_dp <- DotPlot(object = UT_Named,                    # Seurat object
                 assay = 'RNA',                        # Name of assay to use.  Default is the active assay
                 features = mo_features,                  # List of features (select one from above or create a new one)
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
  scale_y_discrete(limits = levels(UT_Named))+
  theme(legend.title = element_text(size = 14))+
  coord_flip()



ggsave(filename = "SFig6amo_all_distal_mouse_canonical_dotplot.pdf", plot = mo_dp, width = 10, height = 10, dpi = 600)




hu_dp <- DotPlot(object = FT_Named,                    # Seurat object
                 assay = 'RNA',                        # Name of assay to use.  Default is the active assay
                 features = hu_features,                  # List of features (select one from above or create a new one)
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
  scale_y_discrete(limits = levels(FT_Named))+
  theme(legend.title = element_text(size = 14))+
  coord_flip()



ggsave(filename = "SFigSab_all_human_canonical_dotplot.pdf", plot = hu_dp, width = 10, height = 10, dpi = 600)


write.csv(mo_dp$data, "S6a_mo.csv", row.names = FALSE)

write.csv(hu_dp$data, "S6a_hu.csv", row.names = FALSE)



#### Load Epi Cell Objects ####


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
                                                                                 "Ciliated 1",
                                                                                 "Ciliated 2",
                                                                                 "Fibroblast-like")))











Hu_Epi <- readRDS(file = "20250123_Distal_Epi_Cells.rds" , refhook =  NULL)


Hu_Epi_Named <- RenameIdents(Hu_Epi, 
                             '0' = "PAX8+/LGR5+ Progenitor", 
                             '1' = "KRT7+ Secretory", 
                             '2' = "CFAP299+ Ciliated",
                             '3' = "TPPP3+ Ciliated", 
                             '4' = "KRT5+ Progenitor", 
                             '5' = "APOA1+ Progenitor", 
                             '6' = "TEX14+ Progenitor",
                             '7' = "AGBL4+/MAPK8+ Pre-ciliated",
                             '8' = "HPSE2+ Progenitor")



Hu_Epi_Named@active.ident <- factor(x = Hu_Epi_Named@active.ident, 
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


#### Supp Figure 6B ####


mo_features <- c("Fam183b",
                 "Myb", "Gmnc", "Mcidas",
                 "Prom1", "Trp73",
                 "Slc1a3", "Krt17", "Itga6",
                 "Spdef", "Upk1a", "Krt7",
                 "Foxj1", "Ovgp1")      


hu_features <- c("FAM183A",
                 "MYB", "GMNC", "MCIDAS", 
                 "PROM1", "TP73",
                 "SLC1A3", "KRT17", "ITGA6",
                 "SPDEF", "UPK1A", "KRT7",
                 "FOXJ1", "OVGP1")            

mo_dp <- DotPlot(object = Mo_Epi_Named,                    # Seurat object
                 assay = 'RNA',                        # Name of assay to use.  Default is the active assay
                 features = mo_features,                  # List of features (select one from above or create a new one)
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
  scale_y_discrete(limits = levels(Mo_Epi_Named))+
  theme(legend.title = element_text(size = 14))+
  coord_flip()



ggsave(filename = "SFig6bmo_epi_distal_mouse_canonical_dotplot.pdf", plot = mo_dp, width = 10, height = 10, dpi = 600)




hu_dp <- DotPlot(object = Hu_Epi_Named,                    # Seurat object
                 assay = 'RNA',                        # Name of assay to use.  Default is the active assay
                 features = hu_features,                  # List of features (select one from above or create a new one)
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
  scale_y_discrete(limits = levels(Hu_Epi_Named))+
  theme(legend.title = element_text(size = 14))+
  coord_flip()



ggsave(filename = "SFig6bhu_epi_human_canonical_dotplot.pdf", plot = hu_dp, width = 10, height = 10, dpi = 600)



write.csv(mo_dp$data, "S6b_mo.csv", row.names = FALSE)

write.csv(hu_dp$data, "S6b_hu.csv", row.names = FALSE)




