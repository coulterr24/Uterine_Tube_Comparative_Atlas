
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


table(Mo_Epi_Named$Sample)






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



table(Hu_Epi_Named$Sample.ID)

#### Supp Figure 11A ####


mo_features <- c("Itga6",
                 "Robo1","Mylk",   
                 "Pla2r1", "Fn1")               


hu_features <- c( "ITGA6","FKBP5",
                  "ROBO1","MYLK",   
                  "PLA2R1", "FN1")              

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



ggsave(filename = "SFIG11a_all_distal_mouse_dotplot.pdf", plot = mo_dp, width = 10, height = 10, dpi = 600)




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



ggsave(filename = "SFIG11A_all_distal_human_dotplot.pdf", plot = hu_dp, width = 10, height = 10, dpi = 600)



