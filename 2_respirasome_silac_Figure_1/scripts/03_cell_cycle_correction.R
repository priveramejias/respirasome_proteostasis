
#
# 03
# Calculate raw protein half-lives and to correct for cell proliferation 
#


# ---- Load libraries ----
library(tidyverse)
library(arrow)

library(msArrow)
library(msTools)
library(pSILACms)


# ---- Load image ---- 
load("data/RData/02_preprocessing.RData")


# ---- Fit protein groups Fraction_L to estimate cell cycle time per group ---- 

# Add protein groups raw data 
Analysis$Protein_TO_raw <- list()

Analysis$Protein_TO_raw$data <- 
  get_data_frame("Fraction_L_Ms1", 
                 observations = observations != "galactose_WT_t8_rep1_R1", 
                 dataset = "Protein.Groups") %>% 
  add_observations_data(c("Pulse_time", "Group"), dataset = "Protein.Groups") %>% 
  mutate(fit = ifelse(is_SILAC_ratio(Fraction_L), "fit", "NA")) %>% 
  filter_minimum_datapoints(value_col = "Fraction_L", 
                            group_cols = "Group") %>% 
  filter_consecutive_timepoints(value_col = "Fraction_L", 
                                group_cols = "Group") %>% 
  write_data(file = "data", 
             dir = "data/RData/Analysis/Protein_TO_raw")


# Fit lm to log Fraction_L
Analysis$Protein_TO_raw$fit <- Analysis$Protein_TO_raw$data %>% 
  get_data() %>% 
  dplyr::filter(fit == "fit") %>% 
  nest(.by = c("variables", "Group")) %>% 
  mutate(model = map(data, 
                     \(x) tryCatch(
                       {
                         # fitting function definition 
                         lm(log(Fraction_L) ~ Pulse_time + 0, 
                            data = x)
                       }, 
                       error = function(cond) NA, 
                       warning = function(cond) NA))) %>% 
  write_data(file = "fit", 
             dir = "Analysis/Protein_TO_raw")

# Extract model parameters 
Analysis$Protein_TO_raw$parameters <- Analysis$Protein_TO_raw$fit %>% 
  get_data() %>% 
  extract_fit_parameters_lm(id_cols = c("variables", "Group"), 
                            x_col = "Fraction_L") %>% 
  write_data(file = "parameters", 
             dir = "Analysis/Protein_TO_raw")

# Check data 
if (interactive()) {
  
  # R2 values by rank and by group 
  Analysis$Protein_TO_raw$parameters %>% 
    get_data() %>% 
    mutate(rank = rank(rsq), 
           .by = "Group") %>% 
    ggplot(aes(x = rank, y = rsq, color = Group)) + 
    geom_point(shape = 16, size = 0.1) + 
    scale_color_embl() + 
    coord_cartesian(ylim = c(0, 1)) 
  
  # R2 distributions 
  Analysis$Protein_TO_raw$parameters %>% 
    get_data() %>% 
    ggplot(aes(x = rsq, color = Group)) + 
    geom_density() + 
    scale_color_embl() 
  
  # half-life distributions on log10 scale 
  Analysis$Protein_TO_raw$parameters %>% 
    get_data() %>% 
    ggplot(aes(x = t_half, color = Group)) + 
    geom_density() + 
    scale_color_embl() + 
    scale_x_log10()
  
  # half-life distributions 
  Analysis$Protein_TO_raw$parameters %>% 
    get_data() %>% 
    ggplot(aes(x = t_half, color = Group)) + 
    geom_density() + 
    scale_color_embl() + 
    scale_x_continuous(limits = c(0, 200)) + 
    coord_cartesian(xlim = c(0, 50))
  
  # Boxplots of protein groups Fraction_L values by pulse time and group 
  Analysis$Protein_TO_raw$data %>% 
    get_data() %>% 
    ggplot(aes(Pulse_time, Fraction_L, 
               fill = Group, 
               group = interaction(Pulse_time, Group))) + 
    geom_boxplot() + 
    coord_cartesian(xlim = c(0, 25), 
                    ylim = c(0, 1))
}


# Identify reference proteins for cell cycle calibration  
data_refprots <- Analysis$Protein_TO_raw$parameters %>% 
  get_data() %>% 
  # Longest-lived proteins first 
  arrange(desc(t_half)) %>% 
  # Remove proteins with incomplete data points and suboptimal fit 
  filter(n >= 11, rsq >= 0.95) %>% 
  # Rank reference proteins by half life 
  mutate(rank = rank(desc(t_half)), 
         .by = "Group")


# Show distribution of top100 longest lived proteins
if (interactive()) {
  data_refprots %>% 
    mutate(top100 = rank <= 100) %>% 
    select(variables, Group, top100) %>% 
    left_join(get_data(Analysis$Protein_TO_raw$data), 
              by = join_by(variables, Group)) %>% 
    ggplot(aes(Pulse_time, Fraction_L, group = factor(Pulse_time))) + 
    geom_violin(data = . %>% filter(!top100)) + 
    geom_violin(data = . %>% filter(top100), 
                fill = "red", alpha = 0.5) + 
    facet_grid(vars(Group)) 
}

# Extract and save estimated cell doubling times 
data_refprots %>% 
  filter(rank <= 100) %>% 
  summarise(t_cc100 = mean(t_half), 
            .by = "Group") %>% 
  full_join(get_observations_data(c("Group"), 
                                  dataset = "Protein.Groups"), 
            ., 
            by = "Group") %>% 
  save_observations_data("t_cc100", 
                         "Protein.Groups", 
                         save_dir = Info$defaults$save_dir)


## Correct values for cell division/protein dilution ---- 

# Top 50 cell cycle times 
# Analysis$Protein_TO_cc50$data <- get_data(Analysis$Protein_TO_raw$data) %>% 
#   add_observations_data("t_cc50", dataset = "Protein.Groups") %>% 
#   mutate(Fraction_Old_c = Fraction_L * 2 ^ (Pulse_time / t_cc50)) %>% 
#   mutate(Fraction_Old = case_when(Fraction_Old_c < 0 ~ 0,
#                                   Fraction_Old_c > 1 ~ 1,
#                                   .default = Fraction_Old_c)) %>% 
#   mutate(fit = ifelse(is_SILAC_ratio(Fraction_Old), "fit", "NA")) %>% 
#   #filter_SILAC_plateaus_0(group_cols = "Group") %>% 
#   filter_SILAC_plateaus_1(group_cols = "Group")  %>% 
#   filter_minimum_datapoints(group_cols = "Group") %>% 
#   filter_consecutive_timepoints(group_cols = "Group") %>% 
#   write_data(file = "data", 
#              dir = "Analysis/Protein_TO_cc50")



# Top 100 cell cycle times 
Analysis$Protein_TO_cc100$data <- get_data(Analysis$Protein_TO_raw$data) %>% 
  add_observations_data("t_cc100", dataset = "Protein.Groups") %>% 
  mutate(Fraction_Old_c = Fraction_L * 2 ^ (Pulse_time / t_cc100)) %>% 
  mutate(Fraction_Old = case_when(Fraction_Old_c < 0 ~ 0,
                                  Fraction_Old_c > 1 ~ 1,
                                  .default = Fraction_Old_c)) %>% 
  mutate(fit = ifelse(is_SILAC_ratio(Fraction_Old), "fit", "NA")) %>% 
  filter_SILAC_plateaus_1(group_cols = "Group")  %>% 
  filter_minimum_datapoints(group_cols = "Group") %>% 
  filter_consecutive_timepoints(group_cols = "Group") %>% 
  write_data(file = "data", 
             dir = "Analysis/Protein_TO_cc100")


# Check data 
if (interactive()) {
Analysis$Protein_TO_cc100$data %>% 
  get_data() 
  
  # Fraction L after cell cycle correction 
  Analysis$Protein_TO_cc100$data %>% 
    get_data() %>% 
    ggplot(aes(Pulse_time, Fraction_L, 
               fill = Group, 
               group = interaction(Pulse_time, Group))) + 
    geom_boxplot() + 
    coord_cartesian(xlim = c(0, 25), 
                    ylim = c(0, 1))
}


cleanMem()
cleanup()

# ---- Save data image ----
save.image("data/RData/03_cell_cycle_correction.RData")
