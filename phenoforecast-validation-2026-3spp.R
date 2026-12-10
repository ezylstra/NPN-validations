# Validating PhenoForecasts: How well do PhenoForecast model predictions line up
# with Nature's Notebook observations?
# 10 December 2026

# Just focusing on 3 species for 2026 (species that had 2026 forecasts):
# Emerald ash borer, Japanese beetle, Spotted lanternfly

# Steps: 
# Download status observations for each species and phenophase
# Obtain AGDD value associated with observation location and date
# Use AGDD value to predict whether the species-phenophase is present or not
# Compare predictions with observations

library(rnpn)
library(lubridate)
library(stringr)
library(dplyr)
library(tidyr)
library(terra)
library(degday)
library(ggplot2)

# Tibble options
options(
  tibble.print_max = Inf, # print every row when there are more than this many rows
  tibble.print_min = Inf, # number of rows to show whne there are more than print_max
  pillar.width = Inf      # print every column 
)

# Today
today <- Sys.Date()
# Year
yr <- year(today)

# Files with temperature data
tmin_rast <- paste0("PRISM/tmin-", yr, ".rds")
tmax_rast <- paste0("PRISM/tmax-", yr, ".rds")

# Logical to identify whether temperature data should be overwritten
replace_prism <- FALSE

# First, we'll need daily minimum/maximum temperatures for the year of interest
# if they haven't already been downloaded or if they need to be overwritten. 
# We'll get data from PRISM at 4-km resolution.
if (!file.exists(tmin_rast) | replace_prism) {
  tmp_variable <- "tmin"
  source("prism-download.R")
}
if (!file.exists(tmax_rast) | replace_prism) {
  tmp_variable <- "tmax"
  source("prism-download.R")
}

# Load weather data
tmin <- readRDS(tmin_rast)
tmax <- readRDS(tmax_rast)

# Load phenoforecast validation matrix (removing notes column)
pf <- read.csv("phenoforecast-matrix-2026-3spp.csv") %>%
  select(-notes) %>%
  rename(php = phenophase_description)

# Format GDD start date, gdd type, and pred upper bound
# Add columns to hold validation results
pf <- pf %>%
  mutate(gdd_startdate = ydm(paste0(yr, "-", gdd_startdate))) %>%
  mutate(gdd_method = case_when(
    gdd_method == "simple average" ~ "simp_avg",
    gdd_method == "double sine" ~ "dbl_sine",
    gdd_method == "single triangle" ~ "sng_tri",
    gdd_method == "single sine" ~ "sng_sine",
    .default = NA
  )) %>%
  mutate(gdd_upper = ifelse(is.na(gdd_upper), Inf, gdd_upper))

# # Download observations 
# obs_dl <- npn_download_status_data(
#   request_source = "erinz", 
#   years = yr, 
#   species_ids = unique(pf$species_id)
# ) %>% data.frame()
# 
# # Clean up and simplify
# obs <- obs_dl %>%
#   mutate(obsdate = ymd(observation_date)) %>%
#   select(site_id, latitude, longitude, species_id, common_name, phenophase_id,
#          phenophase_description, obsdate, day_of_year, 
#          phenophase_status) %>%
#   rename(site = site_id,
#          lat = latitude,
#          lon = longitude,
#          php = phenophase_description, 
#          doy = day_of_year,
#          status = phenophase_status)

# Save to file
# write.csv(obs, "output/nn-observations-2026-3spp.csv", row.names = FALSE)

# Load NN 2026 observations and format date
obs <- read.csv("output/nn-observations-2026-3spp.csv") %>%
  mutate(obsdate = ymd(obsdate))

# Remove species-phenophase observations that won't be part of validations
obs <- obs %>%
  filter(paste0(species_id, php) %in% paste0(pf$species_id, pf$php))

# Add more-general "stage" assignment to observations (eg, to account for 
# times when adult presence is confirmed by a stage other than "Adults", like
# "Individuals in a trap")
obs <- obs %>%
  left_join(distinct(pf, stage, php), by = "php")

# Summarize data for each species (excluding -1 status observations)
obs %>%
  filter(status >= 0) %>%
  group_by(common_name) %>%
  summarize(nsites = n_distinct(site),
            ndates = n_distinct(obsdate),
            nsitedates = n_distinct(paste0(site, obsdate)),
            nphpA = n_distinct(php[stage == "adult"]),
            npnpN = n_distinct(php[stage == "nymph"]),
            seenA = ifelse(sum(status[stage == "adult"]) > 0, 1, 0),
            seenN = ifelse(sum(status[stage == "nymph"]) > 0, 1, 0)) %>%
  data.frame()
  # JB only observed at one site
  # EAB, SL observed at 5, 8 sites, respsectively

# Collapse information across phenophases within stage
# Remove any observations with unknown status (if any remain)
obss <- obs %>%
  group_by(common_name, species_id, site, lat, lon, stage, obsdate, doy) %>%
  summarize(status_stage = max(status), .groups = "drop") %>%
  data.frame() %>%
  rename(status = status_stage) %>%
  filter(status >= 0)

# Quick summaries of status by species-stage
obss %>%
  count(common_name, species_id, stage, status) %>%
  pivot_wider(names_from = status, values_from = n, values_fill = 0)
  # No observations of EAB.
  # 5-10 observations of other species-stages.

# Simplify phenoforecast matrix to stage; add columns for validation summaries
pfs <- pf %>%
  select(-php) %>%
  distinct() %>%
  mutate(n_obs = NA,
         n_positive = NA,
         n_correct = NA,
         accuracy = NA, # true pos + true neg / n
         n_pred1_obs0 = NA, # false positive
         n_pred0_obs1 = NA, # false negative
         n_pred0_obs0 = NA, # correct: negative
         n_pred1_obs1 = NA) # correct: positive

# List to hold observations with AGDD values and validation results
obs_validated <- list()

# Loop through each species-stage combination
for (i in 1:nrow(pfs)) {
  message("Evaluating data for ", pfs$common_name[i], " ", 
             str_to_lower(pfs$stage[i]), "s")
  
  obs1 <- obss %>%
    filter(common_name == pfs$common_name[i],
           stage == pfs$stage[i])
    
  # If no observations (positive or negative) this year, skip
  if (nrow(obs1) == 0) {
    pfs$n_obs[i] <- 0
    message("There are no reports (positive or negative) for ", 
            pfs$common_name[i], " ", pfs$stage[i], "s in ", yr)
    next
  } 

  # If there are no observations of live individuals this year, print message
  # but continue with calculations
  if (sum(obs1$status) == 0) {
    message("There are no observations of live ", pfs$common_name[i], " ",
            pfs$stage[i], "s in ", yr)
  }
  
  # Summarize information by site
  locs <- obs1 %>%
    group_by(site, lat, lon) %>%
    summarize(last_date = max(obsdate), .groups = "drop")
  locsv <- vect(locs, geom = c("lon", "lat"), crs = "epsg:4326")
  locsv <- terra::project(locsv, crs(tmin))

  # Extract daily min temperatures for each site
  tmins_all <- terra::extract(tmin, locsv, ID = FALSE) %>%
    mutate(site = locsv$site) %>%
    tidyr::pivot_longer(cols = -site, 
                        names_to = "obsdate",
                        values_to = "tmin") %>%
    mutate(obsdate = str_remove_all(obsdate, "tmin_")) %>%
    mutate(obsdate = ymd(obsdate))
  
  # Extract daily max temperatures for each site
  tmaxs_all <- terra::extract(tmax, locsv, ID = FALSE) %>%
    mutate(site = locsv$site) %>%
    tidyr::pivot_longer(cols = -site, 
                        names_to = "obsdate",
                        values_to = "tmax") %>%
    mutate(obsdate = str_remove_all(obsdate, "tmax_")) %>%
    mutate(obsdate = ymd(obsdate))
  
  # Merge min and max temperatures
  tminmax <- left_join(tmins_all, tmaxs_all, by = c("site", "obsdate"))
  
  # Remove any sites that don't have temperature data because they aren't in the 
  # US (don't have PRISM for other areas) or are missing data
  tminmax <- tminmax %>%
    group_by(site) %>%
    mutate(ndates = sum(!is.na(tmin))) %>%
    ungroup() %>%
    filter(ndates == length(unique(tmins_all$obsdate))) %>%
    select(-ndates)
  locs <- locs %>%
    filter(site %in% unique(tminmax$site))
  obs1 <- obs1 %>%
    filter(site %in% unique(tminmax$site))
  
  # If no observations for this stage (positive or negative) this year
  # with temperature data, skip
  if (nrow(obs1) == 0) {
    pfs$n_obs[i] <- 0
    message("There are 0 observations of ", pfs$common_name[i], " ",
            pfs$stage[i], "s with temperature data in ", yr)
    next
  }
  
  # Warning if any tmin > tmax 
  if (sum(tminmax$tmin > tminmax$tmax) > 0) {
    warning("One or more dates with tmin > tmax!")
  }
  
  # Loop through sites and calculate daily AGDD values
  for (j in 1:nrow(locs)) {
    minmax <- filter(tminmax, site == locs$site[j])
    # Calculate daily GDD values for each day in year
    gdd <- dd_calc(
      daily_min = minmax$tmin,
      daily_max = minmax$tmax,
      thresh_low = pfs$base_temp[i],
      thresh_up = pfs$upper_temp[i], # NA and NULL produce same results
      method = pfs$gdd_method[i],
      cumulative = FALSE,
      quiet = TRUE
    )
    minmax$gdd <- gdd
    # Calculate AGDD values from accumulation start date onwards (set GDD = 0)
    # before start date (if not 1 Jan)
    minmax <- minmax %>%
      mutate(agdd_working = ifelse(obsdate < pfs$gdd_startdate[i], 0, gdd)) %>%
      mutate(agdd = cumsum(agdd_working)) %>%
      select(-agdd_working)
    
    if (j == 1) {
      minmax_all <- minmax
    } else {
      minmax_all <- rbind(minmax_all, minmax)
    }
  }
  
  # Append AGDD values to observation dataframe
  obs1 <- obs1 %>%
    left_join(select(minmax_all, site, obsdate, agdd),
              by = c("site", "obsdate"))
  # Remove observations that don't have AGDD values (because the obsdate is 
  # after PRISM data download)
  obs1 <- obs1 %>%
    filter(!is.na(agdd))

  # Predict whether species-phenophase should be present based on GDD model
  obs1 <- obs1 %>%
    mutate(pred = ifelse(agdd >= pfs$gdd_lower[i] &
                           agdd <= pfs$gdd_upper[i],
                         1, 0))
  
  # Identify when prediction was correct, false positives, false negatives
  obs1 <- obs1 %>%
    mutate(correct = ifelse(status == pred, 1, 0),
           pred1_obs0 = ifelse(pred == 1 & status == 0, 1, 0),
           pred0_obs1 = ifelse(pred == 0 & status == 1, 1, 0),
           pred0_obs0 = ifelse(pred == 0 & status == 0, 1, 0),
           pred1_obs1 = ifelse(pred == 1 & status == 1, 1, 0))
  
  # Calculate accuracy rate, number of false positives/negatives and add
  # to phenoforecast dataframe
  pfs$n_obs[i] <- nrow(obs1)
  pfs$n_positive[i] <- sum(obs1$status)
  pfs$n_pred0_obs0[i] <- sum(obs1$pred0_obs0)
  pfs$n_pred1_obs1[i] <- sum(obs1$pred1_obs1)
  pfs$n_pred1_obs0[i] <- sum(obs1$pred1_obs0)
  pfs$n_pred0_obs1[i] <- sum(obs1$pred0_obs1)

  # Save observations with AGDD values and validation results
  obs_validated[[i]] <- obs1 %>%
    mutate(gdd_lower = pfs$gdd_lower[i],
           gdd_upper = pfs$gdd_upper[i],
           .before = pred)
}

# Combine observations across species-stages and write to file
obs_validated <- bind_rows(obs_validated) %>%
  arrange(common_name, stage, site, obsdate)
write.csv(obs_validated,
          paste0("output/nn-observations-with-validations-", yr, "-3spp.csv"),
          row.names = FALSE)

pfs <- pfs %>%
  mutate(n_correct = n_pred0_obs0 + n_pred1_obs1) %>%
  mutate(accuracy = round(n_correct/n_obs, 4))

# Write to file
write.csv(pfs, 
          paste0("output/phenoforecast-validation-", yr, ".csv"),
          row.names = FALSE)

# Create bar graph
pf_fig <- pfs %>%
  filter(n_obs > 0) %>%
  select(common_name, stage, n_obs, n_positive, n_correct, accuracy,
         n_pred1_obs0, n_pred0_obs1, n_pred0_obs0, n_pred1_obs1) %>%
  mutate(group = paste0(common_name, ": ", stage)) %>%
  arrange(desc(n_obs), desc(n_correct))
group_in_order <- pf_fig$group

pf_figl <- pf_fig %>%
  select(group, accuracy, contains("n_pred")) %>%
  pivot_longer(cols = contains("n_pred"),
               names_to = "type",
               values_to = "count") %>%
  mutate(group = factor(group, levels = group_in_order)) %>%
  mutate(type = factor(type,
                       levels = c("n_pred0_obs1",
                                  "n_pred1_obs0",
                                  "n_pred1_obs1",
                                  "n_pred0_obs0")))

pf_summaries <- pf_figl %>%
  group_by(group) %>%
  summarize(accuracy = round(accuracy[1] *100),
            total_count = sum(count)) %>%
  mutate(acc_label = paste0(accuracy, "%"),
         y = total_count + 4)

barchart <- ggplot(pf_figl, aes(x = group, y = count, fill = type)) + 
  geom_bar(stat = "identity", color = "white", linewidth = 0.2) +
  scale_fill_manual(values = c("#B4480C",   # predicted no, reported yes
                               "#F09A45",   # predicted yes, reported no
                               "#2A5CA8",   # predicted and reported yes
                               "#5AA0EC"),  # predicted and reported no
                    labels = c("Mismatch (predicted no, reported yes)",
                               "Mismatch (predicted yes, reported no)",
                               "Correct (predicted and reported yes)",
                               "Correct (predicted and reported no)")) +
  geom_text(data = pf_summaries, 
            aes(x = group, y = y, label = acc_label, fill = NULL), 
            vjust = 0, hjust = 0.50, size = 9/.pt) +
  labs(y = "Count") +
  theme_bw() +
  theme(legend.position = "inside",
        legend.position.inside = c(0.77, 0.8),
        legend.title = element_blank(),
        panel.grid = element_blank(),
        # axis.text.x = element_text(angle = 45, hjust=1),
        axis.title.x = element_blank()) +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 20))

ggsave(paste0("output/phenoforecast-validation-", yr, "-fig.png"),
       barchart,
       dpi = 600,
       width = 10,
       height = 5,
       units = "in")
