# ===============================
# 01 - Import all ten minerals
# ===============================
#1. Create a file inventory with mineral labels
library(tidyverse)

selected_minerals <- c(
  "Actinolite",
  "Albite",
  "Quartz",
  "Calcite",
  "Dolomite",
  "Gypsum",
  "Kaolinite",
  "Hematite",
  "Muscovite",
  "Goethite"
)

mineral_files <- map_dfr(
  selected_minerals,
  function(m) {
    
    matched_files <- asd_spectra$file[
      str_detect(
        basename(asd_spectra$file),
        fixed(
          paste0("_", m, "_"),
          ignore_case = TRUE
        )
      )
    ]
    
    tibble(
      mineral = rep(m, length(matched_files)),
      file = matched_files
    )
  }
)

dim(mineral_files)

mineral_files %>%
  count(mineral, sort = TRUE)

#2. Import all spectra
all_mineral_data <- map2_dfr(
  mineral_files$file,
  mineral_files$mineral,
  
  function(file, mineral_name) {
    
    spectrum <- import_spectrum(
      file = file,
      wavelength = wavelength,
      bandpass = bandpass
    )
    
    if (is.null(spectrum)) {
      return(NULL)
    }
    
    spectrum %>%
      mutate(
        mineral = mineral_name,
        source_file = file
      )
  }
)

dim(all_mineral_data)
glimpse(all_mineral_data)

#3. Extract sample metadata
all_mineral_data <- all_mineral_data %>%
  mutate(
    specimen = str_remove(
      sample,
      paste0("^splib07a_", mineral, "_")
    ),
    
    specimen = str_remove(
      specimen,
      "_ASDFR[^_]*_AREF\\.txt$"
    ),
    
    instrument_quality = str_match(
      sample,
      "_(ASDFR[^_]*)_AREF"
    )[, 2],
    
    quality_code = str_remove(
      instrument_quality,
      "^ASDFR"
    ),
    
    specimen_group = str_extract(
      specimen,
      "^HS[0-9]+"
    )
  )

#Inspect the metadata
all_sample_metadata <- all_mineral_data %>%
  distinct(
    mineral,
    sample,
    specimen,
    specimen_group,
    instrument_quality,
    quality_code
  )

print(all_sample_metadata, n = 64)

#Identify specimens that do not follow the HS naming convention
all_sample_metadata %>%
  filter(is.na(specimen_group)) %>%
  select(mineral, specimen, sample)

#====================================================
# 02 - Perform quality control on the expanded dataset
#====================================================
all_mineral_quality <- all_mineral_data %>%
  group_by(mineral, sample) %>%
  summarise(
    total_channels = n(),
    
    missing_reflectance =
      sum(is.na(reflectance)),
    
    missing_percentage =
      100 * mean(is.na(reflectance)),
    
    min_reflectance =
      min(reflectance, na.rm = TRUE),
    
    max_reflectance =
      max(reflectance, na.rm = TRUE),
    
    outside_range = sum(
      reflectance < 0 | reflectance > 1,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

print(all_mineral_quality, n = 64)

#Identify potentially problematic spectra
problematic_spectra <- all_mineral_quality %>%
  filter(
    total_channels != 2151 |
      missing_reflectance > 0 |
      outside_range > 0 |
      !is.finite(min_reflectance) |
      !is.finite(max_reflectance)
  )

problematic_spectra

#Also verify whether any files failed to import
failed_imports <- mineral_files %>%
  anti_join(
    all_mineral_data %>%
      distinct(source_file),
    by = c("file" = "source_file")
  )

failed_imports

#Quality-code distribution
all_sample_metadata %>%
  count(mineral, quality_code) %>%
  pivot_wider(
    names_from = quality_code,
    values_from = n,
    values_fill = 0
  )

#===========================================
# 03 - Apply SNV normalization
#===========================================
all_mineral_data <- all_mineral_data %>%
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

#Validate the normalization
snv_validation <- all_mineral_data %>%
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
    
    .groups = "drop"
  )

summary(snv_validation)

#===========================================
# 04 - Visualize the ten mineral classes
#===========================================
ggplot(
  all_mineral_data,
  aes(
    x = wavelength,
    y = reflectance,
    group = source_file,
    color = mineral
  )
) +
  geom_line(
    alpha = 0.7,
    linewidth = 0.4
  ) +
  facet_wrap(~ mineral, ncol = 3) +
  labs(
    title = "Spectral Signatures of Selected Minerals",
    subtitle = "USGS Spectral Library Version 7",
    x = "Wavelength (µm)",
    y = "Absolute Reflectance"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

#SNV-normalized spectral signatures
ggplot(
  all_mineral_data,
  aes(
    x = wavelength,
    y = reflectance_snv,
    group = source_file,
    color = mineral
  )
) +
  geom_line(
    alpha = 0.7,
    linewidth = 0.4
  ) +
  facet_wrap(~ mineral, ncol = 3) +
  labs(
    title = "Normalized Mineral Spectral Signatures",
    subtitle = "Standard Normal Variate normalization",
    x = "Wavelength (µm)",
    y = "Standardized reflectance"
  ) +
  theme_minimal() +
  theme(legend.position = "none")
#===========================================
# 05 - Save the processed dataset
#===========================================
library(here)

dir.create(
  here("data/processed"),
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  all_mineral_data,
  here("data/processed/mineral_spectra.rds")
)

write_csv(
  all_sample_metadata,
  here("data/processed/mineral_metadata.csv")
)

write_csv(
  all_mineral_quality,
  here("data/processed/mineral_quality_control.csv")
)

#For future scripts load the processed data:
#all_mineral_data <- readRDS(
#  here("data/processed/mineral_spectra.rds")
#)
