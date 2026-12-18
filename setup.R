

# Load all packages 
library(tidyverse)
library(readxl)
library(reshape2)
library(ggrepel)
library(arrow)
library(plotly)

library(limma)
library(ComplexHeatmap)
library(circlize)



# CRAN packages 
pkg_cran <- c("tidyverse", 
              "readxl", 
              "reshape2", 
              "ggrepel", 
              "arrow", 
              "plotly")

## Check if packages are installed and do so if not 
for (i in pkg_cran) {
  if (!require(i)) {
    install.packages(i)
  }
}



# Bioconductor packages 
pkg_bioc <- c("limma", 
              "ComplexHeatmap", 
              "circlize")

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

for (i in pkg_bioc) {
  if (!require(i)) {
    BiocManager::install(i)
  }
}




# For pSILAC analysis 
library(msArrow)
library(msTools)
library(pSILACms)


# Github packages 
if (require(pak)) install.packages("pak")

if (require(msArrow))
  pak::pkg_install("nicohuttmann/msArrow@b3c2b77")

if (require(msTools))
  pak::pkg_install("nicohuttmann/msTools@7122455")

if (require(pSILACms))
  pak::pkg_install("nicohuttmann/pSILACms@8a39cdf")

