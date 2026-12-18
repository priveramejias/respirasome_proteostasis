
#
# 02
# Filter precursors and combine SILAC ratios to peptides and protein groups 
#


# ---- Load libraries ----
library(tidyverse)
library(arrow)

library(msArrow)
library(msTools)

library(pSILACms)


# ---- Load image ---- 
load("data/RData/01_import.RData")



# ---- Add peptide and protein group datasets ---- 
.add_dataset("Peptides", save_dir = Info$defaults$save_dir)
.add_dataset("Protein.Groups", save_dir = Info$defaults$save_dir)


## Peptides ---- 

# add peptides template 
get_variables_data(dataset = "Precursors") %>% 
  summarise(Channels = paste(Channel, collapse = ""), 
            Stripped.Sequence = unique(Stripped.Sequence), 
            Protein.Group = unique(Protein.Group), 
            Genes = unique(Genes), 
            Protein.Names = unique(Protein.Names), 
            contam = any(contam), 
            .by = "PTM.Modified.Sequence") %>% 
  dplyr::rename(variables = PTM.Modified.Sequence) %>% 
  save_variables_data(c("Channels",
                        "Stripped.Sequence",
                        "Protein.Group",
                        "Genes",
                        "Protein.Names",
                        "contam"), 
                      dataset = "Peptides")

# add sample template  
get_observations_data(dataset = "Precursors") %>% 
  save_observations_data(dataset = "Peptides")


## Protein.Groups ---- 

# add protein groups template 
get_variables_data(dataset = "Peptides") %>% 
  summarise(Genes = unique(Genes), 
            Protein.Names = unique(Protein.Names), 
            n_sequences = n(), 
            contam = any(contam), 
            .by = "Protein.Group") %>% 
  dplyr::rename(variables = Protein.Group) %>% 
  save_variables_data(c("Genes",
                        "Protein.Names",
                        "n_sequences",
                        "contam"), 
                      dataset = "Protein.Groups")

# add sample template 
get_observations_data(dataset = "Peptides") %>% 
  save_observations_data(dataset = "Protein.Groups")



# ---- Calculate precursor Fraction light (L / L + H) ---- 
data_pr_SILAC <- get_data_frame("Ms1.Normalised", 
                                variables = Channel != "", 
                                observations = Pulse_time > 0, 
                                dataset = "Precursors") %>% 
  add_variables_data(c("Precursor.Channel.Group", 
                       "Channel", 
                       "Protein.Group"), 
                     dataset = "Precursors") %>% 
  pivot_wider(id_cols = c(observations, 
                          Precursor.Channel.Group, 
                          Protein.Group), 
              names_from = Channel, 
              values_from = Ms1.Normalised, 
              values_fill = 0) %>% 
  #rename(variables = Precursor.Channel.Group) %>% 
  mutate(Total = H + L, 
         Fraction_L = L / Total) 


# Check distributions
if (interactive()) {
  data_pr_SILAC %>%
    dplyr::filter(!is.na(Fraction_L)) %>%
    collect() %>%
    add_observations_data(c("Pulse_time", "Group"), 
                          dataset = "Precursors") %>%
    ggplot(aes(Fraction_L)) +
    geom_density() + 
    facet_grid(vars(Pulse_time))
}


# ---- Filter and combine precursors to peptides ---- 
data_pep_SILAC <- data_pr_SILAC %>%
  add_variables_data("PTM.Modified.Sequence", 
                     by = c("Precursor.Channel.Group"), 
                     dataset = "Precursors") %>%
  add_observations_data(c("Pulse_time", "Group"), 
                        dataset = "Precursors") %>%
  mutate(fit = ifelse(is_SILAC_ratio(Fraction_L), "fit", "NA")) %>%
  # filter_... functions test for number of data points and consecutive time 
  # points and modify the `fit` column, which is later filtered for 
  filter_minimum_datapoints(value_col = "Fraction_L",
                            group_cols = "Group", 
                            variables_col = "Precursor.Channel.Group") %>%
  filter_consecutive_timepoints(value_col = "Fraction_L",
                                group_cols = "Group", 
                                variables_col = "Precursor.Channel.Group") %>%
  dplyr::filter(fit == "fit") %>%
  #mutate(variables = PTM.Modified.Sequence) %>%
  summarise(Fraction_L = mean(Fraction_L, na.rm = T),
            Total = sum(Total, na.rm = T), 
            fit = "fit",
            .by = c(observations,
                    PTM.Modified.Sequence,
                    Protein.Group, 
                    Pulse_time,
                    Group)) %>% 
  relocate(variables = PTM.Modified.Sequence, 
           .before = 1)


# Inspect peptide data and Fraction_L distribution plots 
if (interactive()) {
  # Check data 
  data_pep_SILAC %>% 
    head() %>% 
    collect() 
  
  # Plot unfiltered peptide light fractions 
  data_pep_SILAC %>% 
    collect() %>% 
    ggplot(aes(Fraction_L)) + 
    geom_density() + 
    facet_grid(vars(Pulse_time))
  
  # Plot filtered peptide light fractions 
  data_pep_SILAC %>% 
    collect() %>% 
    filter(is_SILAC_ratio(Fraction_L)) %>% 
    ggplot(aes(Fraction_L)) + 
    geom_density() + 
    facet_grid(vars(Pulse_time))
  
  
  # Save peptides light fractions 
  data_pep_SILAC %>% 
    get_data() %>% 
    filter(Total > 0) %>% 
    dplyr::select(observations, variables, Fraction_L) %>% 
    save_data_frame(name = "Fraction_L_Ms1", 
                    dataset = "Peptides", 
                    save_dir = Info$defaults$save_dir)
}



# Example plot of peptide profiles for Tp53/P02340 
if (interactive()) {
  ggplot() + 
    geom_point(aes(x = Pulse_time, y = Fraction_L, color = variables), 
               get_data_frame("Fraction_L_Ms1", 
                              dataset = "Peptides") %>% 
                 add_variables_data("Protein.Group", dataset = "Peptides") %>% 
                 add_observations_data(c("Pulse_time", 
                                         "Group"), 
                                       dataset = "Peptides") %>% 
                 filter(Protein.Group == "P02340", is_SILAC_ratio(Fraction_L))) + 
    geom_line(aes(x = Pulse_time, y = Fraction_L, color = variables), 
              get_data_frame("Fraction_L_Ms1", 
                             dataset = "Peptides") %>% 
                add_variables_data("Protein.Group", dataset = "Peptides") %>% 
                add_observations_data(c("Pulse_time", 
                                        "Group"), dataset = "Peptides") %>% 
                filter(Protein.Group == "P02340", is_SILAC_ratio(Fraction_L)) %>% 
                summarise(Fraction_L = median(Fraction_L), 
                          .by = c(variables, Pulse_time, Group))) + 
    theme_classic() + 
    facet_wrap(vars(Group))
}


# ---- Combine peptides to protein groups ----
# mean of peptide Fraction_L
data_protein_SILAC <- data_pep_SILAC %>% 
  arrange(Protein.Group) %>% 
  summarise(Fraction_L_mean = mean(Fraction_L, na.rm = T), 
            n_peptides = n(), 
            .by = c(observations, 
                    Pulse_time, 
                    Group, 
                    Protein.Group)) %>% 
  dplyr::filter(n_peptides > 1) 


# Save protein group SILAC ratios 
data_protein_SILAC %>% 
  dplyr::select(observations, 
                variables = Protein.Group, 
                Fraction_L = Fraction_L_mean) %>% 
  save_data_frame(name = "Fraction_L_Ms1", 
                  dataset = "Protein.Groups", 
                  save_dir = Info$defaults$save_dir)

if (interactive()) {
  # Check number of protein observations 
  get_data_frame("Fraction_L_Ms1", 
                 dataset = "Protein.Groups") %>% 
    count(variables) %>% 
    ggplot(aes(x = n)) + 
    geom_bar()
  
  get_data_frame("Fraction_L_Ms1", 
                 dataset = "Protein.Groups") %>% 
    count(observations) %>% 
    ggplot(aes(y = n)) + 
    geom_boxplot()
}


cleanMem()
cleanup()

# ---- Save data image ----
save.image("Data/RData/02_preprocessing.RData")
