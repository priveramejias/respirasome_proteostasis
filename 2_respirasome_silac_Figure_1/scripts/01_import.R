
#
# 01
# Import of raw data and meta information
#


# ---- Load libraries ----
library(tidyverse)
library(arrow)

library(msArrow)
library(msTools)


# ---- Create data structure ----
Datasets <- list()
Analysis <- list()
Info <- list()



# ---- Add analysis parameters ---- 
Info$files <- c(Precursors = "data/report_silac.parquet")

.get_defaults()

Info$defaults$save_dir <- "data/RData/Datasets"



# ---- Extract data to datasets ---- 
import_diann_channel(file = Info$files["Precursors"], 
                     name = "Precursors", 
                     channel = "SILAC", 
                     filter_by = Proteotypic == 1 & Decoy == 0 & 
                       Lib.Q.Value < 0.01, 
                     observation_names = list(pattern = "(?<=supercomplex_).+"), 
                     variables_data = "SILAC", 
                     data_frames = "default", 
                     preview_precursors = "top100", 
                     preview_format = "wide_obs", 
                     save_dir = Info$defaults$save_dir)

save.image("data/RData/00.RData") 

load("data/RData/00.RData")

# ---- Add info to datasets ---- 

# Annotate samples 
get_observations_data("observations", 
                      dataset = "Precursors") %>% 
  mutate(Sugar = strsplit_keep(observations, "_", 1), 
         Genotype = strsplit_keep(observations, "_", 2), 
         Group = paste(Sugar, Genotype, sep = "_"), 
         Pulse_time_point = strsplit_keep(observations, "_", 3), 
         Pulse_time = as.numeric(substring(Pulse_time_point, 2)), 
         Replicate = strsplit_keep(observations, "_", 4)) %>% 
  save_observations_data(column = c("Sugar", 
                                    "Genotype", 
                                    "Group", 
                                    "Pulse_time_point", 
                                    "Pulse_time", 
                                    "Replicate"), 
                         dataset = "Precursors")

# Flag contaminants cRAP in Protein.Ids
walk(get_dataset_names(), 
     \(dataset)
     get_variables_data(c("Protein.Group"), 
                        dataset = dataset) %>% 
       mutate(contam = str_detect(strsplit_keep_first(Protein.Group, ";"), 
                                  "cRAP")) %>% 
       save_variables_data("contam", 
                           dataset = dataset))


cleanMem()
cleanup()

# ---- Save data image ----
save.image("data/RData/01_import.RData")
