# Respirasome proteostasis

This repository contains the code used to analyze the data for the manuscript "Post-assembly proteostasis of the respiratory chain is independent of respirasome organization", corresponding to thermal proteome profiling (TPP), solubility proteome profiling (SPP), and temporal proteome profiling experiments. 


###  1\_TPP\_wt\_versus\_ki\_Figure\_1

This directory provides the input datasets and code for generating input data for gpmelt analysis, as well as code for the post-statistical analysis for Figures 1A, 1B, and S1.

* The input datasets, obtained from FragPipe v20.0, correspond to the files ending with “protein.tsv”.
* Metadata for analyzing the glucose or galactose dataset.
* Output from pre-processing for gpmelt analysis
* Output datasets from gpmelt analysis
* Code for pre-processing, post-gpmelt analysis and Figures (.Rmd)
* Mitocarta datasets for respirasome subunit annotation


###  2\_SILAC\_wt\_versus\_ki\_2\_Figure\_1

This directory contains the code to analyze the pSILAC data. 
* The report_silac.parquet file necessary for the analysis can be downloaded separately from PRIDE. 
* The four scripts (1) import and annotate the data, (2) process precursors to protein groups, (3) corrects the SILAC fractions by cell cycle times, and (4) differentially analyzes protein turnover between the genotypes by the F-statistic approach. 

###  3\_SPP\_mito\_stress\_Figure\_2

This directory provides the  datasets and code for the SPP analysis of mitochondrial stressors, related to Figures 2B and 2C.

* The input datasets, obtained from FragPipe v20.0, correspond to the files ending with “protein.tsv”; we use the prefix “Total” for the total proteome and “Soluble” for the soluble proteome.
* Mitocarta datasets for respirasome subunit annotation.
* Metadata for data import.
* Code for preprocessing data and limma analysis (.Rmd).
* Output from limma analysis, used for the volcano and heatmaps.

4_TFAM_mouse_heart_skm_Figure_3_and_4

###  4\_TFAM\_mmouse\_heart\_skm\_Figure\_3\_and\_4

This directory provides the datasets and code for the temporal proteome profiling analysis of mouse heart and skeletal muscle (skm) for Figure 3F, 3G, 4A, 4B, S2B, S2C, and S2D.

* The input datasets, Spectronaut version 18.5, correspond to the files starting with “LFQ”.
* Mitocarta datasets for respirasome subunit annotation.
* Code for preprocessing and limma analysis (.Rmd).
* Output from limma analysis, used for the volcano and heatmaps.
