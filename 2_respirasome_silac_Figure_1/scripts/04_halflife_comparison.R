
#
# 04
# Compare protein half-lives between genotypes using the F-statistic approach
#


# ---- Load libraries ----
library(tidyverse)
library(arrow)

library(msArrow)
library(msTools)
library(pSILACms)

library(plotly)


# ---- Load image ---- 
load("data/RData/03_cell_cycle_correction.RData")


# ---- F-statistic approach to identify differing half-lives ---- 

## Fit protein profiles individually for genotype x carbon source groups ----
Analysis$Protein_diff_TO_Sugar$fit_individual <- Analysis$Protein_TO_cc100$data%>% 
  get_data() %>% 
  add_observations_data("Sugar", dataset = "Protein.Groups") %>% 
  dplyr::filter(fit == "fit") %>% 
  dplyr::filter(length(unique(Group)) == 2, 
                .by = c(variables, Pulse_time, Sugar)) %>% 
  select(observations, 
         Pulse_time, 
         Group, 
         variables, 
         Fraction_L) %>% 
  nest(.by = c("variables", "Group")) %>% 
  mutate(model = map(data, 
                     \(x) tryCatch(
                       {
                         lm(log(Fraction_L) ~ Pulse_time + 0, 
                            data = x)
                       }, 
                       error = function(cond) NA, 
                       warning = function(cond) NA))) %>% 
  write_data(file = "fit_individual", 
             dir = "data/RData/Analysis/Protein_TO_cc100")

# Extract fit parameters 
Analysis$Protein_diff_TO_Sugar$parameters_individual <- 
  Analysis$Protein_diff_TO_Sugar$fit_individual %>% 
  get_data() %>% 
  extract_fit_parameters_lm(id_cols = c("variables", "Group")) %>% 
  write_data(file = "parameters_groups_individual", 
             dir = "data/RData/Analysis/Protein_diff_TO_Sugar")


## Fit combined protein turnover profiles (within each sugar group) ---- 
Analysis$Protein_diff_TO_Sugar$fit_combined <- Analysis$Protein_TO_raw$data %>% 
  get_data() %>% 
  add_observations_data("Sugar", dataset = "Protein.Groups") %>% 
  dplyr::filter(fit == "fit") %>% 
  dplyr::filter(length(unique(Group)) == 2, 
                .by = c(variables, Pulse_time, Sugar)) %>% 
  select(observations, 
         Pulse_time, 
         Sugar, 
         variables, 
         Fraction_L) %>% 
  nest(.by = c("variables", "Sugar")) %>% 
  mutate(model = map(data, 
                     \(x) tryCatch(
                       {
                         lm(log(Fraction_L) ~ Pulse_time + 0, 
                            data = x)
                       }, 
                       error = function(cond) NA, 
                       warning = function(cond) NA))) %>% 
write_data(file = "fit_combined", 
           dir = "data/RData/Analysis/Protein_TO_cc100")


# Collect fit parameters for F-statistic 
data_F <- bind_rows(Analysis$Protein_diff_TO_Sugar$fit_individual %>% 
                      get_data() %>% 
                      mutate(Sugar = strsplit_keep_first(Group, "_"), 
                             Genotype = strsplit_keep_last(Group, "_")), 
                    Analysis$Protein_diff_TO_Sugar$fit_combined %>%  
                      get_data() %>% 
                      mutate(Genotype = "null")) %>% 
  mutate(rss = map_dbl(model, \(x) deviance(x)), 
         n_obs = map_dbl(model, \(x) nobs(x))) %>% 
  select(-c(data, model)) %>% 
  pivot_wider(id_cols = c("variables", "Sugar"), 
              names_from = "Genotype", 
              values_from = c("rss", "n_obs")) %>% 
  write_data(file = "parameters_groups_combined", 
             dir = "data/RData/Analysis/Protein_diff_TO_Sugar")

# Do calculations 
{
  
  data_Fdiff <- get_data(data_F) %>% 
    mutate(rss_alt = rss_WT + rss_KI,
           rss_diff = rss_null - rss_alt, 
           .after = "rss_null") %>% 
    filter(!is.na(rss_diff) & !is.na(rss_alt)) %>% 
    filter(rss_diff > 0 & rss_alt > 0 & n_obs_WT >= 3 & n_obs_KI >= 3) 
  
  
  scalingFactors <- data_Fdiff %>% 
    summarise(M = median(rss_diff, na.rm = T), 
              V = mad(rss_diff, na.rm = T)^2, 
              .by = "Sugar") %>%
    mutate(s0_sq = 1/2 * V/M)
  
  data_Fdiff_scaled <- data_Fdiff %>% 
    full_join(scalingFactors, by = "Sugar") %>% 
    mutate(rss_null = rss_null / s0_sq, 
           rss_alt = rss_alt / s0_sq, 
           rss_diff = rss_diff/ s0_sq)
  
  
  data_Fdiff_scaled %>% 
    ggplot(aes(x = rss_diff)) + 
    geom_density() + 
    scale_x_continuous(limits = c(0, 10)) + 
    coord_cartesian(xlim = c(0, 10)) + 
    facet_grid(vars(Sugar))
  
  data_Fdiff_scaled %>% 
    ggplot(aes(x = rss_alt)) + 
    geom_density() + 
    scale_x_continuous(limits = c(0, 20)) + 
    coord_cartesian(xlim = c(0, 20)) + 
    facet_grid(vars(Sugar))
  
  data_Fdiff_scaled %>% 
    ggplot(aes(x = rss_null)) + 
    geom_density() + 
    scale_x_continuous(limits = c(0, 20)) + 
    coord_cartesian(xlim = c(0, 20)) + 
    facet_grid(vars(Sugar))
  
  
  
  
  data_Fdiff_scaled_df <- data_Fdiff_scaled %>%
    filter(!is.na(rss_diff) & !is.na(rss_alt)) %>% 
    filter(rss_diff > 0 & rss_alt > 0) %>% 
    mutate(d1 = MASS::fitdistr(x = rss_diff, densfun = "chi-squared", start = list(df = 2))[["estimate"]],
           d2 = MASS::fitdistr(x = rss_alt, densfun = "chi-squared", start = list(df = 2))[["estimate"]], 
           .by = "Sugar")
  
  
  data_Fdiff_scaled_df <- data_Fdiff_scaled %>%
    filter(!is.na(rss_diff) & !is.na(rss_alt)) %>% 
    filter(rss_diff > 0 & rss_alt > 0) %>% 
    mutate(bin = case_when(
      n_obs_null == 24 ~ 1, 
      n_obs_null > 18 ~ 2, 
      n_obs_null > 15 ~ 3, 
      n_obs_null > 10 ~ 4, 
      n_obs_null > 7 ~ 5, 
      .default = 6)) %>% 
    mutate(d1 = MASS::fitdistr(x = rss_diff, densfun = "chi-squared", start = list(df = 2))[["estimate"]],
           d2 = MASS::fitdistr(x = rss_alt, densfun = "chi-squared", start = list(df = 2))[["estimate"]], 
           .by = c("Sugar", "bin"))
  
  data_Fstat <- data_Fdiff_scaled_df %>% 
    mutate(fStat = (rss_diff/d1) / (rss_alt/d2),
           p.value = 1 - pf(fStat, df1 = d1, df2 = d2), 
           .by = "Sugar") %>%
    mutate(p.adjust = p.adjust(p.value, "BH"), .by = "Sugar")
  
  
  ggplot(data_Fstat) +
    geom_density(aes(x = fStat), fill = "steelblue", alpha = 0.5) +
    geom_line(aes(x = fStat, 
                  y = df(fStat, df1 = d1, df2 = d2)), 
              color = "darkred", linewidth = 1.5) +
    theme_bw() +
    # Zoom in to small values to increase resolution for the proteins under H0:
    xlim(c(0, 0.01)) + 
    facet_grid(vars(Sugar))
  
  
  ggplot(data_Fstat) +
    geom_histogram(aes(x = p.value, y = after_stat(density)), 
                   fill = "steelblue", alpha = 0.5, boundary = 0) +
    geom_line(aes(x = p.value, y = dunif(p.value)), 
              color = "darkred", linewidth = 1.5) +
    theme_bw() + 
    facet_grid(vars(Sugar))
  
  
  topHits <- data_Fstat %>% 
    filter(p.adjust <= 0.001) %>%
    arrange(-fStat) %>% 
    add_variables_data("Genes", dataset = "Protein.Groups")
  
  }


# Save results data ready for Volcano plot etc. 
Analysis$Protein_diff_TO_Sugar$Results_sugar <- 
  Analysis$Protein_diff_TO_Sugar$parameters_individual %>% 
  get_data() %>% 
  mutate(Sugar = strsplit_keep_first(Group, "_"), 
         Genotype = strsplit_keep_last(Group, "_")) %>% 
  pivot_wider(id_cols = c("variables", "Sugar"), 
              names_from = "Genotype", 
              values_from = c("rsq", "n", "slope", "t_half", "t_mean")) %>% 
  #filter(rsq_WT > 0.9 & rsq_KI > 0.9) %>% 
  inner_join(data_Fstat, 
             by = c("variables", "Sugar")) %>% 
  #filter(rss_diff > 0 & rss_alt > 0 & n_obs_WT >= 9 & n_obs_KI >= 9) %>% 
  add_variables_data("Genes", dataset = "Protein.Groups") %>% 
  arrange(-fStat) %>% 
  mutate(significant = ifelse(p.adjust <= 0.01, "yes", "no")) %>% 
  write_data(file = "Results_sugar", 
             dir = "data/RData/Analysis/Protein_diff_TO_Sugar")

# Inspect the results data frame 
get_data(Analysis$Protein_diff_TO_Sugar$Results_sugar)



# ---- Plot turnover differences for both sugars ---- 

# Load mito pathway annotations 
mitopathway <- read_tsv("data/mito_pathways_mouse.tsv")

complex_I <- mitopathway %>% 
  dplyr::filter(MitoPathway == "CI subunits") %>% 
  dplyr::select(Genes) %>% 
  unique() %>% 
  pull()

complex_III <- mitopathway %>% 
  dplyr::filter(MitoPathway == "CIII subunits") %>% 
  dplyr::select(Genes) %>% 
  unique() %>% 
  pull()

complex_IV <- mitopathway %>% 
  dplyr::filter(MitoPathway == "CIV subunits") %>% 
  dplyr::select(Genes) %>% 
  unique() %>% 
  pull()




i <- "glucose"
i <- "galactose"

ggplot() +
  geom_point(data = get_data(Analysis$Protein_diff_TO_Sugar$Results_sugar)%>%
               filter(Sugar == i),
             aes(x = log2(t_half_KI / t_half_WT), 
                 y = -log10(p.value), 
                 # color = significant, 
                 Genes = Genes),alpha = 0.5, color = "lightgrey")+
  geom_point(data = get_data(Analysis$Protein_diff_TO_Sugar$Results_sugar) %>%
               filter(Sugar == i,
                      Genes  %in% complex_I),
             aes(x = log2(t_half_KI / t_half_WT), 
                 y = -log10(p.value) 
                 # color = significant, 
             ), colour = "black", 
             fill= "#FF5757", alpha = 0.8, height = 0.1, pch=21, size = 2) +
  geom_point(data =get_data(Analysis$Protein_diff_TO_Sugar$Results_sugar) %>%
               filter(Sugar == i,
                      Genes  %in% complex_III),
             aes(x = log2(t_half_KI / t_half_WT), 
                 y = -log10(p.value) 
                 # color = significant, 
             ), colour = "black", 
             fill= "#3493FF", alpha = 0.8, height = 0.1, pch=21, size = 2)+
  geom_point(data = get_data(Analysis$Protein_diff_TO_Sugar$Results_sugar)%>%
               filter(Sugar == i,
                      Genes  %in% complex_IV),
             aes(x = log2(t_half_KI / t_half_WT), 
                 y = log2(fStat + 1) 
                 # color = significant, 
             ), colour = "black", 
             fill= "#58508d", alpha = 0.8, height = 0.1, pch=21, size = 2)+
  theme_bw() + 
  theme(panel.grid = element_blank(),
        aspect.ratio = 1,
        text = element_text(size = 10, color = "black"),
        axis.text = element_text(size = 10, colour = "black"),
        axis.title = element_text(size = 10, color = "black")) +
  lims(x =c(-3, 3),
       y = c(0, 13)) +
  #ggtitle(paste0(i, "")) +
  geom_hline(yintercept = -log10(0.01),
             linetype = "dashed")



if (interactive()) {
  
  plotly::ggplotly()
  
}




