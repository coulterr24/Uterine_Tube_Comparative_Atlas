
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

#### Load Objects ####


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



#### Supp Figure 12A ####

## Quantify CO-Expression - ROBO1 ##

ALDH_genes <- c(
  "ALDH1A1", "ALDH1A2", "ALDH1A3", "ALDH1B1",
  "ALDH1L1", "ALDH1L2", "ALDH2", "ALDH3A1",
  "ALDH3A2", "ALDH3B1", "ALDH3B2", "ALDH4A1",
  "ALDH5A1", "ALDH6A1", "ALDH7A1", "ALDH8A1",
  "ALDH9A1", "ALDH16A1", "ALDH18A1"
)

# Get expression
expr <- FetchData(
  Hu_Epi_Named,
  vars = c("ROBO1", ALDH_genes)
)

# Define ROBO1+ cells
robo1_positive <- expr$ROBO1 > 0

# Calculate number of ROBO1+ cells that are also positive for each ALDH
ALDH_counts <- sapply(
  ALDH_genes,
  function(gene) {
    sum(
      robo1_positive & expr[[gene]] > 0
    )
  }
)

ALDH_counts

ALDH_results <- data.frame(
  ALDH = ALDH_genes,
  ROBO1_ALDH_cells = sapply(
    ALDH_genes,
    function(gene) {
      sum(robo1_positive & expr[[gene]] > 0)
    }
  ),
  Percent_ROBO1_cells_ALDH_positive = sapply(
    ALDH_genes,
    function(gene) {
      mean(
        expr[[gene]][robo1_positive] > 0
      ) * 100
    }
  )
)

ALDH_results



aldh_percent <-ggplot(
  ALDH_results,
  aes(
    x = reorder(ALDH, Percent_ROBO1_cells_ALDH_positive),
    y = Percent_ROBO1_cells_ALDH_positive
  )
) +
  geom_col() +
  coord_flip() +
  labs(
    x = "ALDH gene",
    y = "% of ROBO1+ cells expressing ALDH",
    title = "ALDH expression among ROBO1+ cells"
  ) +
  theme_classic()


ggsave(filename = "SFig12A_Ranked_ROBO1_ALDH_Gene_Coexpression.pdf", plot = aldh_percent, width = 8, height = 12, dpi = 600)



#### Supp Figure 12B ####


## Quantify CO-Expression - PLA2R1 ##


ALDH_genes <- c(
  "ALDH1A1", "ALDH1A2", "ALDH1A3", "ALDH1B1",
  "ALDH1L1", "ALDH1L2", "ALDH2", "ALDH3A1",
  "ALDH3A2", "ALDH3B1", "ALDH3B2", "ALDH4A1",
  "ALDH5A1", "ALDH6A1", "ALDH7A1", "ALDH8A1",
  "ALDH9A1", "ALDH16A1", "ALDH18A1"
)

# Get expression
expr <- FetchData(
  Hu_Epi_Named,
  vars = c("PLA2R1", ALDH_genes)
)

# Define ROBO1+ cells
pla2r1_positive <- expr$PLA2R1 > 0

# Calculate number of ROBO1+ cells that are also positive for each ALDH
ALDH_counts <- sapply(
  ALDH_genes,
  function(gene) {
    sum(
      pla2r1_positive & expr[[gene]] > 0
    )
  }
)

ALDH_counts

ALDH_results <- data.frame(
  ALDH = ALDH_genes,
  PLA2R1_ALDH_cells = sapply(
    ALDH_genes,
    function(gene) {
      sum(pla2r1_positive & expr[[gene]] > 0)
    }
  ),
  Percent_PLA2R1_cells_ALDH_positive = sapply(
    ALDH_genes,
    function(gene) {
      mean(
        expr[[gene]][pla2r1_positive] > 0
      ) * 100
    }
  )
)

ALDH_results



aldh_percent <-ggplot(
  ALDH_results,
  aes(
    x = reorder(ALDH, Percent_PLA2R1_cells_ALDH_positive),
    y = Percent_PLA2R1_cells_ALDH_positive
  )
) +
  geom_col() +
  coord_flip() +
  labs(
    x = "ALDH gene",
    y = "% of PLA2R1+ cells expressing ALDH",
    title = "ALDH expression among PLA2R1+ cells"
  ) +
  theme_classic()


ggsave(filename = "SFig12B_Ranked_PLA2R1_ALDH_Gene_Coexpression.pdf", plot = aldh_percent, width = 8, height = 12, dpi = 600)

