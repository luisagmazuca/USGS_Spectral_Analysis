#===========================================
# 01 - Correct the data preparation pipeline
#===========================================
#1. Classify the imported files
library(tidyverse)
library(here)

file_inventory <- mineral_files %>%
  mutate(
    sample = basename(file),
    
    file_type = case_when(
      str_detect(sample, "^errorbars_for_") ~ "Error bars",
      str_detect(sample, "^splib07a_") &
        str_detect(sample, "_AREF\\.txt$") ~ "Reflectance",
      TRUE ~ "Other"
    ),
    
    instrument = str_extract(
      sample,
      "ASDFR|ASDNG"
    )
  )

file_inventory %>%
  count(file_type, instrument)

#2. Separate reflectance and uncertainty files
reflectance_files <- file_inventory %>%
  filter(file_type == "Reflectance")

errorbar_files <- file_inventory %>%
  filter(file_type == "Error bars")

nrow(reflectance_files)
nrow(errorbar_files)

#3. Create the cleaned reflectance dataset
clean_mineral_data <- all_mineral_data %>%
  semi_join(
    reflectance_files,
    by = c("source_file" = "file")
  )

dim(clean_mineral_data)

#===========================================
# 02 - Correct the metadata extraction
#===========================================
clean_mineral_data <- clean_mineral_data %>%
  mutate(
    instrument_quality = str_extract(
      sample,
      "(ASDFR|ASDNG)[a-z](?=_AREF)"
    ),
    
    instrument = str_extract(
      instrument_quality,
      "ASDFR|ASDNG"
    ),
    
    quality_code = str_extract(
      instrument_quality,
      "[a-z]$"
    ),
    
    specimen = str_remove(
      sample,
      paste0("^splib07a_", mineral, "_")
    ),
    
    specimen = str_remove(
      specimen,
      "_(ASDFR|ASDNG)[a-z]_AREF\\.txt$"
    )
  )

#Check the corrected metadata
clean_mineral_data %>%
  distinct(
    mineral,
    sample,
    specimen,
    instrument,
    instrument_quality,
    quality_code
  ) %>%
  print(n = 52)

#Also verify that no instrument or quality codes are missing
clean_mineral_data %>%
  distinct(sample, instrument, quality_code) %>%
  summarise(
    missing_instrument = sum(is.na(instrument)),
    missing_quality = sum(is.na(quality_code))
  )
#===========================================
# 03 - Correct specimen-group identifiers
#===========================================
clean_mineral_data <- clean_mineral_data %>%
  mutate(
    specimen_group = str_extract(
      specimen,
      paste(
        "HS[0-9]+",
        "GDS[0-9]+",
        "WS[0-9]+",
        "ML[0-9]+-[0-9]+",
        "CM[0-9]+",
        "KGa-[0-9]+",
        "CU[0-9]+-[0-9]+[A-Z]?",
        sep = "|"
      )
    ),
    
    group_id = if_else(
      !is.na(specimen_group),
      paste(mineral, specimen_group, sep = "_"),
      NA_character_
    )
  )

#Create the corrected metadata table
clean_sample_metadata <- clean_mineral_data %>%
  distinct(
    mineral,
    sample,
    specimen,
    specimen_group,
    group_id,
    instrument,
    instrument_quality,
    quality_code
  )

print(clean_sample_metadata, n = 52)

#Check for unidentified specimens
clean_sample_metadata %>%
  filter(is.na(specimen_group))
#===========================================
# 04 - Investigate the two instrument configurations
#===========================================
#1. Search for additional reference files
asd_reference_files <- list.files(
  here("data/raw"),
  pattern = "(Wavelengths|Bandpass).*ASD",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

basename(asd_reference_files)

#Specifically search for ASDNG references
asdng_reference_files <- list.files(
  here("data/raw"),
  pattern = "(ASDNG|NextGeneration|Next_Generation)",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

basename(asdng_reference_files) %>%
  str_subset(
    regex(
      "Wavelength|Bandpass",
      ignore_case = TRUE
    )
  )

basename(
  list.files(
    here("data/raw"),
    pattern = "(Wavelengths|Bandpass).*ASD",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )
)

#2. Examine the distribution of instruments
instrument_inventory <- clean_sample_metadata %>%
  count(mineral, instrument) %>%
  pivot_wider(
    names_from = instrument,
    values_from = n,
    values_fill = 0
  )

instrument_inventory

#3. Create instrument-specific datasets
asdfr_data <- clean_mineral_data %>%
  filter(instrument == "ASDFR")

asdng_data <- clean_mineral_data %>%
  filter(instrument == "ASDNG")

dim(asdfr_data)
dim(asdng_data)
#===========================================
# 05 - Determine the effective sample size
#===========================================
specimen_inventory <- clean_sample_metadata %>%
  group_by(mineral) %>%
  summarise(
    n_spectra = n(),
    
    n_specimen_groups = n_distinct(
      specimen_group,
      na.rm = TRUE
    ),
    
    unidentified_specimens = sum(
      is.na(specimen_group)
    ),
    
    n_instruments = n_distinct(instrument),
    
    .groups = "drop"
  ) %>%
  arrange(desc(n_specimen_groups))

specimen_inventory
#===========================================
# 06 - Recalculate SNV normalization
#===========================================
clean_mineral_data <- clean_mineral_data %>%
  group_by(source_file) %>%
  mutate(
    spectrum_mean = mean(
      reflectance,
      na.rm = TRUE
    ),
    
    spectrum_sd = sd(
      reflectance,
      na.rm = TRUE
    ),
    
    reflectance_snv = if_else(
      is.finite(spectrum_sd) & spectrum_sd > 0,
      (reflectance - spectrum_mean) / spectrum_sd,
      NA_real_
    )
  ) %>%
  ungroup()

#Validate the results
snv_validation <- clean_mineral_data %>%
  group_by(mineral, sample) %>%
  summarise(
    snv_mean = mean(
      reflectance_snv,
      na.rm = TRUE
    ),
    
    snv_sd = sd(
      reflectance_snv,
      na.rm = TRUE
    ),
    
    invalid_values = sum(
      !is.finite(reflectance_snv)
    ),
    
    .groups = "drop"
  )

summary(snv_validation)

#check whether any spectra have very small standard deviations before normalization
clean_mineral_data %>%
  distinct(mineral, sample, spectrum_sd) %>%
  arrange(spectrum_sd) %>%
  slice_head(n = 10)
#===========================================
# 07 - Regenerate the spectral plots
#===========================================
ggplot(
  clean_mineral_data,
  aes(
    x = wavelength,
    y = reflectance,
    group = source_file,
    color = instrument
  )
) +
  geom_line(
    alpha = 0.75,
    linewidth = 0.5
  ) +
  facet_wrap(~ mineral, ncol = 3) +
  scale_color_manual(
    values = c(
      "ASDFR" = "steelblue",
      "ASDNG" = "darkorange"
    )
  ) +
  labs(
    title = "Cleaned Mineral Spectral Signatures",
    subtitle = "Error-bar files excluded; ASDNG alignment provisional",
    x = "Wavelength (µm)",
    y = "Absolute Reflectance",
    color = "Instrument"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

#SNV-normalized reflectance
ggplot(
  clean_mineral_data,
  aes(
    x = wavelength,
    y = reflectance_snv,
    group = source_file,
    color = instrument
  )
) +
  geom_line(
    alpha = 0.75,
    linewidth = 0.5
  ) +
  facet_wrap(~ mineral, ncol = 3) +
  scale_color_manual(
    values = c(
      "ASDFR" = "steelblue",
      "ASDNG" = "darkorange"
    )
  ) +
  labs(
    title = "Cleaned Normalized Mineral Spectral Signatures",
    subtitle = "SNV normalization by spectrum",
    x = "Wavelength (µm)",
    y = "Standardized Reflectance",
    color = "Instrument"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

#===========================================
# 08 - Compare instruments using Gypsum
#===========================================
gypsum_instrument_comparison <- clean_mineral_data %>%
  filter(
    mineral == "Gypsum",
    str_detect(specimen, "^HS333\\.3B")
  )

#Plot the two measurements
ggplot(
  gypsum_instrument_comparison,
  aes(
    x = wavelength,
    y = reflectance,
    color = instrument,
    group = source_file
  )
) +
  geom_line(linewidth = 0.8) +
  labs(
    title = "Comparison of ASD Instrument Configurations",
    subtitle = "Gypsum HS333.3B — provisional wavelength alignment",
    x = "Wavelength (µm)",
    y = "Absolute Reflectance",
    color = "Instrument"
  ) +
  theme_minimal()
#===========================================
# 09 - Save the corrected datasets
#===========================================
# Refresh instrument-specific data after normalization
asdfr_data <- clean_mineral_data %>%
  filter(instrument == "ASDFR")

asdng_data <- clean_mineral_data %>%
  filter(instrument == "ASDNG")

# Save datasets
saveRDS(
  clean_mineral_data,
  here("data/processed/mineral_spectra_clean.rds")
)

saveRDS(
  asdfr_data,
  here("data/processed/mineral_spectra_asdfr.rds")
)

saveRDS(
  asdng_data,
  here("data/processed/mineral_spectra_asdng_provisional.rds")
)

write_csv(
  clean_sample_metadata,
  here("data/processed/mineral_metadata_clean.csv")
)

write_csv(
  errorbar_files,
  here("data/processed/errorbar_file_inventory.csv")
)

write_csv(
  specimen_inventory,
  here("data/processed/specimen_inventory.csv")
)

#================================================================
#Gypsum Instrument Comparision
#Quantify the provisional instrument agreement
gypsum_pair <- clean_mineral_data %>%
  filter(
    mineral == "Gypsum",
    str_detect(specimen, "^HS333\\.3B")
  ) %>%
  select(
    channel,
    wavelength,
    instrument,
    reflectance,
    reflectance_snv
  ) %>%
  pivot_wider(
    names_from = instrument,
    values_from = c(reflectance, reflectance_snv)
  )

#Calculate the correlation, RMSE, and mean difference
instrument_agreement <- gypsum_pair %>%
  summarise(
    correlation_raw = cor(
      reflectance_ASDFR,
      reflectance_ASDNG
    ),
    
    correlation_snv = cor(
      reflectance_snv_ASDFR,
      reflectance_snv_ASDNG
    ),
    
    rmse_raw = sqrt(mean(
      (reflectance_ASDFR - reflectance_ASDNG)^2
    )),
    
    rmse_snv = sqrt(mean(
      (reflectance_snv_ASDFR -
         reflectance_snv_ASDNG)^2
    )),
    
    mean_difference = mean(
      reflectance_ASDNG - reflectance_ASDFR
    )
  )

instrument_agreement
