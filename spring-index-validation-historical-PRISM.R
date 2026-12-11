# Validating Spring Indices: How well do the Spring Index predictions line up
# with Nature's Notebook observations?
# 11 Dec 2026

# This scripts takes the file with historical validation results and cleans it
# up - removing NCEP results, any duplicate or problematic entries, and 
# observations after day 225 (~mid Aug; latest predicted DOY in historical data 
# is 206 and 95% of predicted DOYs before day 150)

# After this is done, we can start adding validation results from recent year
# or two.

library(lubridate)
library(stringr)
library(dplyr)
library(ggplot2)

# Load file with historical data (1981+)
output_files <- list.files("output", full.names = TRUE) 
historical_file <- str_subset(output_files, "PRISM-NCEP-obs_2025")
historical <- read.csv(historical_file)

# Remove NCEP predictions (and rows that have no PRISM pred/preddiff)
historical <- historical %>%
  select(-contains("NCEP")) %>%
  filter(!is.na(PRISMObsPredDiff))

# Quick check that PRISM diff values calculated correctly:
historical <- historical %>%
  mutate(prismdiff = first_yes_doy - PRISMPred)

table(historical$PRISMObsPredDiff - historical$prismdiff) # No!
table(abs(historical$PRISMObsPredDiff - historical$prismdiff) > 1) # 25
# There's a problem. Values within 1 could be the result of rounding error
# But there 25 values that differ by 5 or more (up to 287!)

# Did these problems occur in one year or more often?
historical  <- historical %>%
  mutate(prob = if_else(abs(PRISMObsPredDiff - prismdiff) > 1, 1, 0))
historical %>%
  group_by(first_yes_year) %>%
  summarize(nobs = n(),
            nprob = sum(prob)) %>%
  data.frame()
# All but one in 2019. One issue 2022.

# For now, will remove these rows from historical dataframe
historical <- historical %>%
  filter(prob == 0) 
# Now, values in the PRISMObsPredDiff column don't match up with Obs-Pred
# exactly due to rounding since some predictions aren't whole numbers. However,
# the values are always within one.

# Remove and rename some columns
historical <- historical %>%
  select(-c(prismdiff, prob)) %>%
  rename(Pred = PRISMPred,
         ObsMinusPred = PRISMObsPredDiff)

# Remove observations past day 225
historical <- historical %>%
  filter(first_yes_doy <= 225)

# Check that there's only one entry per plant, per phenophase, per year
length(unique(historical$indivID_ppID_year)); nrow(historical)
historical %>%
  group_by(individual_id, phenophase_id, first_yes_year) %>%
  summarize(nobs = n(), .groups = "drop") %>%
  filter(nobs > 1)
# Strange. Same plant, with slightly different longitudes. Will keep the earlier
# observation (orjust pick one if they're the same date)
historical <- historical %>%
  arrange(indivID_ppID_year, first_yes_doy) %>%
  distinct(indivID_ppID_year, .keep_all = TRUE)

# How much data in each year?
historical %>%
  group_by(first_yes_year) %>%
  summarize(obs_bloom = sum(Phenophase == "Bloom"),
            obs_leaf = sum(Phenophase == "Leaf")) %>%
  data.frame()
# From 2009-2023, ~200-300+ observations for bloom or leaf each year
# Only 4 observations in 2024. None in 2025. 

# Will delete observations in 2024 and recreate them in another script. 
historical <- historical %>%
  filter(first_yes_year < 2024)

# Few checks:
ggplot(historical) +
  geom_histogram(aes(x = ObsMinusPred), binwidth = 1)
quantile(historical$ObsMinusPred, 
         probs = c(0, 0.025, 0.05, 0.1, 0.5, 0.9, 0.95, 0.975, 1))
# On average, 2 days earlier than predicted (ObsMinusPred = -2)
# 95% of observations were within 30 days
# 80% of observations within 16 days

# Are the ones that are really off because they didn't have a prior no?
summary(historical$ObsMinusPred)
historical %>%
  filter(!is.na(numdays_since_prior_no)) %>%
  pull(ObsMinusPred) %>%
  summary()
# Doesn't look like it. 

# Write to file
write.csv(historical,
          "output/PRISM-Predictions-1981-2023.csv",
          row.names = FALSE)
