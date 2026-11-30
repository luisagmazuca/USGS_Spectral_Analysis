# ===============================
# 01 - Build the initial spectral dataset
# ===============================
# I will use the Actinolite sample as a trial example
library(tidyverse)

actinolite_data <- tibble(
  sample = basename(sample_file),
  channel = seq_along(wavelength),
  wavelength = wavelength,
  reflectance = reflectance,
  bandpass = bandpass
)

head(actinolite_data)
summary(actinolite_data)
# ===============================
# -2 - Plot the spectral signature
# ===============================
ggplot(actinolite_data, aes(x = wavelength, y = reflectance)) +
  geom_line(color = "steelblue", linewidth = 0.5) +
  labs(
    title = "Spectral Signature of Actinolite",
    subtitle = "USGS Spectral Library Version 7",
    x = "Wavelength (µm)",
    y = "Absolute Reflectance"
  ) +
  theme_minimal()
# ===============================
# 03 - Check the data quality
# ===============================
actinolite_data %>%
  summarise(
    total_channels = n(),
    missing_reflectance = sum(is.na(reflectance)),
    min_reflectance = min(reflectance, na.rm = TRUE),
    max_reflectance = max(reflectance, na.rm = TRUE),
    min_wavelength = min(wavelength),
    max_wavelength = max(wavelength)
  )

#Also check for unusual reflectance values

actinolite_data %>%
  filter(
    !is.na(reflectance),
    reflectance < 0 | reflectance > 1
  )

summary(actinolite_data)
head(actinolite_data)
# ===============================
# 04 - Compare multiple Actionolite samples
# ===============================
#1. Identify all Actinolite ASD files
# Identify all Actinolite ASD spectra
actinolite_files <- asd_spectra$file[
  grepl(
    "_Actinolite_",
    basename(asd_spectra$file),
    ignore.case = TRUE
  )
]

# Count the files
length(actinolite_files)

# Inspect the filenames
basename(actinolite_files)

#2. Import all Actinolite spectra
#Define import_spectrum() function

import_spectrum <- function(file, wavelength, bandpass) {
  
  # Read reflectance values, skipping the first header line
  reflectance <- scan(
    file,
    what = numeric(),
    skip = 1,
    quiet = TRUE
  )
  
  # Verify that the number of channels matches
  if (length(reflectance) != length(wavelength)) {
    warning("Channel mismatch: ", basename(file))
    return(NULL)
  }
  
  if (length(reflectance) != length(bandpass)) {
    warning("Bandpass mismatch: ", basename(file))
    return(NULL)
  }
  
  # Replace invalid values with NA
  reflectance[reflectance <= -1e30] <- NA_real_
  
  # Create a tidy dataset
  tibble(
    sample = basename(file),
    channel = seq_along(wavelength),
    wavelength = wavelength,
    reflectance = reflectance,
    bandpass = bandpass
  )
}

# Import all Actinolite spectra
actinolite_list <- lapply(
  actinolite_files,
  import_spectrum,
  wavelength = wavelength,
  bandpass = bandpass
)

# Combine into one dataset
actinolite_all <- bind_rows(actinolite_list)

# Inspect dimensions and structure
dim(actinolite_all)
glimpse(actinolite_all)

#Extract information from the filenames:
actinolite_all <- actinolite_all %>%
  mutate(
    mineral = str_match(
      sample, "^splib07a_(.+?)_HS"
    )[, 2],
    
    specimen = str_match(
      sample, "_(HS[^_]+)_ASDFR"
    )[, 2],
    
    instrument_quality = str_match(
      sample, "_(ASDFR[^_]+)_AREF"
    )[, 2]
  )

#Check the extracted information
actinolite_all %>%
  distinct(sample, mineral, specimen, instrument_quality)

#3. Compare the spectral signatures
#plot all imported Actinolite spectra:
ggplot(
  actinolite_all,
  aes(
    x = wavelength,
    y = reflectance,
    group = sample,
    color = sample
  )
) +
  geom_line(alpha = 0.65, linewidth = 0.45) +
  labs(
    title = "Actinolite Spectral Signatures",
    subtitle = "Comparison of ASD measurements",
    x = "Wavelength (µm)",
    y = "Absolute Reflectance",
    color = "Sample"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

#calculate the mean and standard deviation at each wavelength
actinolite_summary <- actinolite_all %>%
  group_by(wavelength) %>%
  summarise(
    mean_reflectance = mean(reflectance, na.rm = TRUE),
    sd_reflectance = sd(reflectance, na.rm = TRUE),
    n = sum(!is.na(reflectance)),
    .groups = "drop"
  )

#Plot the mean spectrum with a ±1 standard deviation band
ggplot(
  actinolite_summary,
  aes(x = wavelength, y = mean_reflectance)
) +
  geom_ribbon(
    aes(
      ymin = mean_reflectance - sd_reflectance,
      ymax = mean_reflectance + sd_reflectance
    ),
    alpha = 0.2
  ) +
  geom_line(linewidth = 0.7) +
  labs(
    title = "Mean Actinolite Spectral Signature",
    subtitle = "Mean reflectance ± 1 standard deviation",
    x = "Wavelength (µm)",
    y = "Absolute Reflectance"
  ) +
  theme_minimal()

#4. Examine sample representation
#iow. how many measurements we have for each specimen and quality class
actinolite_all %>%
  distinct(sample, specimen, instrument_quality) %>%
  count(instrument_quality, name = "number_of_spectra")

actinolite_all %>%
  distinct(sample, specimen) %>%
  count(specimen, name = "number_of_spectra") %>%
  arrange(desc(number_of_spectra))

#Compare the 11 Actinolite measurements and their three specimen groups
#5. Update the dataset with specimen groups
actinolite_all <- actinolite_all %>%
  mutate(
    specimen_group = str_extract(sample, "HS[0-9]+"),
    
    measurement_id = str_extract(
      sample,
      "HS[0-9]+\\.[0-9]+[A-Z]"
    )
  )

#Check the results
actinolite_all %>%
  distinct(sample, specimen_group, measurement_id) %>%
  arrange(specimen_group, measurement_id)

#Count the measurements in each group
actinolite_all %>%
  distinct(sample, specimen_group) %>%
  count(specimen_group)

#6. Compare spectral signatures by specimen group
ggplot(
  actinolite_all,
  aes(
    x = wavelength,
    y = reflectance,
    group = sample
  )
) +
  geom_line(alpha = 0.7, linewidth = 0.5) +
  facet_wrap(~ specimen_group) +
  labs(
    title = "Actinolite Spectral Signatures by Specimen Group",
    subtitle = "Comparison of ASD measurements",
    x = "Wavelength (µm)",
    y = "Absolute Reflectance"
  ) +
  theme_minimal()

#7. Calculate mean reflectance within each specimen group
#calculate a separate mean and standard deviation for each group
actinolite_group_summary <- actinolite_all %>%
  group_by(specimen_group, wavelength) %>%
  summarise(
    mean_reflectance = mean(reflectance, na.rm = TRUE),
    sd_reflectance = sd(reflectance, na.rm = TRUE),
    n = sum(!is.na(reflectance)),
    .groups = "drop"
  )

#Visualize
ggplot(
  actinolite_group_summary,
  aes(
    x = wavelength,
    y = mean_reflectance
  )
) +
  geom_ribbon(
    aes(
      ymin = mean_reflectance - sd_reflectance,
      ymax = mean_reflectance + sd_reflectance
    ),
    alpha = 0.2
  ) +
  geom_line(linewidth = 0.7) +
  facet_wrap(~ specimen_group) +
  labs(
    title = "Mean Actinolite Spectral Signatures by Group",
    subtitle = "Mean reflectance ± 1 standard deviation",
    x = "Wavelength (µm)",
    y = "Absolute Reflectance"
  ) +
  theme_minimal()
# ===============================
# 05 - Quantify within-group and between-group variability
# ===============================
#Calculate the group statistics
group_stats <- actinolite_all %>%
  filter(!is.na(reflectance)) %>%
  group_by(wavelength, specimen_group) %>%
  summarise(
    n = n(),
    group_mean = mean(reflectance),
    ss_within = sum((reflectance - group_mean)^2),
    .groups = "drop"
  )

#Decompose the variability
variance_decomposition <- group_stats %>%
  group_by(wavelength) %>%
  summarise(
    grand_mean = weighted.mean(group_mean, n),
    
    ss_within = sum(ss_within),
    
    ss_between = sum(
      n * (group_mean - grand_mean)^2
    ),
    
    .groups = "drop"
  ) %>%
  mutate(
    ss_total = ss_within + ss_between,
    prop_within = ss_within / ss_total,
    prop_between = ss_between / ss_total
  )

#Visualize the proportion of variability
variance_decomposition %>%
  select(wavelength, prop_within, prop_between) %>%
  pivot_longer(
    cols = c(prop_within, prop_between),
    names_to = "source",
    values_to = "proportion"
  ) %>%
  ggplot(
    aes(
      x = wavelength,
      y = proportion,
      fill = source
    )
  ) +
  geom_area() +
  scale_fill_manual(
    values = c(
      prop_within = "steelblue",
      prop_between = "orange"
    ),
    labels = c(
      prop_within = "Within groups",
      prop_between = "Between groups"
    )
  ) +
  scale_y_continuous(labels = scales::label_percent()) +
  labs(
    title = "Decomposition of Actinolite Spectral Variability",
    x = "Wavelength (µm)",
    y = "Proportion of total variability",
    fill = "Source of variability"
  ) +
  theme_minimal()

# ===============================
# 06 - Investigate spectral normalization
# ===============================
#Implement Standard Normal Variate (SNV) - Reduces additive and multiplicative differences
actinolite_all <- actinolite_all %>%
  group_by(sample) %>%
  mutate(
    reflectance_snv = 
      (reflectance - mean(reflectance, na.rm = TRUE)) /
      sd(reflectance, na.rm = TRUE)
  ) %>%
  ungroup()
#!we normalize each spectrum independently, not each wavelength
#Plot the normalized spectra
ggplot(
  actinolite_all,
  aes(
    x = wavelength,
    y = reflectance_snv,
    group = sample,
    color = specimen_group
  )
) +
  geom_line(alpha = 0.7, linewidth = 0.5) +
  labs(
    title = "Normalized Actinolite Spectral Signatures",
    subtitle = "Standard Normal Variate (SNV)",
    x = "Wavelength (µm)",
    y = "Standardized reflectance",
    color = "Specimen group"
  ) +
  theme_minimal()

#Compare raw and normalized spectra
actinolite_all %>%
  select(
    sample,
    specimen_group,
    wavelength,
    reflectance,
    reflectance_snv
  ) %>%
  pivot_longer(
    cols = c(reflectance, reflectance_snv),
    names_to = "method",
    values_to = "value"
  ) %>%
  ggplot(
    aes(
      x = wavelength,
      y = value,
      group = sample,
      color = specimen_group
    )
  ) +
  geom_line(alpha = 0.7, linewidth = 0.5) +
  facet_wrap(
    ~ method,
    scales = "free_y",
    labeller = as_labeller(
      c(
        reflectance = "Raw reflectance",
        reflectance_snv = "SNV normalization"
      )
    )
  ) +
  labs(
    title = "Effect of Spectral Normalization",
    x = "Wavelength (µm)",
    y = "Spectral response",
    color = "Specimen group"
  ) +
  theme_minimal()
# ===============================
# 07 - Compare average pairwise Euclidean distance
# ===============================
#1. Construct spectral matrices
#Each row represents one spectrum, and each column represents one wavelength
raw_matrix <- actinolite_all %>%
  select(sample, channel, reflectance) %>%
  pivot_wider(
    names_from = channel,
    values_from = reflectance,
    names_prefix = "wl_"
  ) %>%
  column_to_rownames("sample") %>%
  as.matrix()

snv_matrix <- actinolite_all %>%
  select(sample, channel, reflectance_snv) %>%
  pivot_wider(
    names_from = channel,
    values_from = reflectance_snv,
    names_prefix = "wl_"
  ) %>%
  column_to_rownames("sample") %>%
  as.matrix()

dim(raw_matrix)
dim(snv_matrix)

#2. Calculate spectral similarity
cor_matrix <- cor(
  t(raw_matrix),
  use = "pairwise.complete.obs"
)

round(cor_matrix, 3)

#3. Visualize the correlation heatmap
library(pheatmap)

sample_metadata <- actinolite_all %>%
  distinct(sample, specimen_group) %>%
  column_to_rownames("sample")

pheatmap(
  cor_matrix,
  annotation_row = sample_metadata,
  annotation_col = sample_metadata,
  display_numbers = TRUE,
  number_format = "%.2f",
  fontsize_number = 8,
  show_rownames = FALSE,
  show_colnames = FALSE,
  main = "Actinolite Spectral Correlation"
)

#4. Calculate scale-adjusted distances
relative_distance <- function(x) {
  
  # Use channels observed in every spectrum
  x <- x[, colSums(!is.finite(x)) == 0, drop = FALSE]
  
  d <- as.numeric(dist(x)) / sqrt(ncol(x))
  
  mean(d) / sd(as.vector(x))
}

tibble(
  method = c("Raw", "SNV"),
  relative_distance = c(
    relative_distance(raw_matrix),
    relative_distance(snv_matrix)
  )
)

# ===============================
# 08 - Import Albite
# ===============================
#1. Identify Albite files
albite_files <- asd_spectra$file[
  grepl(
    "_Albite_",
    basename(asd_spectra$file),
    ignore.case = TRUE
  )
]

length(albite_files)
basename(albite_files)

#2. Import Albite spectra
albite_all <- lapply(
  albite_files,
  import_spectrum,
  wavelength = wavelength,
  bandpass = bandpass
) %>%
  bind_rows()

#3. Extract metadata
albite_all <- albite_all %>%
  mutate(
    mineral = "Albite",
    
    specimen = str_match(
      sample, "_Albite_(.+?)_ASDFR"
    )[, 2],
    
    specimen_group = str_extract(
      specimen, "HS[0-9]+"
    ),
    
    instrument_quality = str_match(
      sample, "_(ASDFR[^_]+)_AREF"
    )[, 2],
    
    measurement_id = specimen
  )

#Inspect the results
albite_all %>%
  distinct(
    sample,
    mineral,
    specimen,
    specimen_group,
    instrument_quality
  )

#4. Validate the imported spectra
albite_quality <- albite_all %>%
  group_by(sample) %>%
  summarise(
    total_channels = n(),
    missing_reflectance = sum(is.na(reflectance)),
    min_reflectance = min(reflectance, na.rm = TRUE),
    max_reflectance = max(reflectance, na.rm = TRUE),
    outside_range = sum(
      reflectance < 0 | reflectance > 1,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

albite_quality

#5. Normalize Albite spectra
albite_all <- albite_all %>%
  group_by(sample) %>%
  mutate(
    reflectance_snv =
      (reflectance - mean(reflectance, na.rm = TRUE)) /
      sd(reflectance, na.rm = TRUE)
  ) %>%
  ungroup()

#6. Combine both minerals
mineral_data <- bind_rows(
  actinolite_all,
  albite_all
)

mineral_data %>%
  distinct(mineral, sample) %>%
  count(mineral, name = "number_of_spectra")

#7. Compare Actinolite and Albite
#First compare the raw spectra
ggplot(
  mineral_data,
  aes(
    x = wavelength,
    y = reflectance,
    group = sample,
    color = mineral
  )
) +
  geom_line(alpha = 0.6, linewidth = 0.5) +
  facet_wrap(~ mineral) +
  labs(
    title = "Comparison of Mineral Spectral Signatures",
    subtitle = "Actinolite and Albite",
    x = "Wavelength (µm)",
    y = "Absolute Reflectance",
    color = "Mineral"
  ) +
  theme_minimal()

#compare their normalized spectral signatures
ggplot(
  mineral_data,
  aes(
    x = wavelength,
    y = reflectance_snv,
    group = sample,
    color = mineral
  )
) +
  geom_line(alpha = 0.6, linewidth = 0.5) +
  facet_wrap(~ mineral) +
  labs(
    title = "Normalized Mineral Spectral Signatures",
    subtitle = "Actinolite and Albite — SNV normalization",
    x = "Wavelength (µm)",
    y = "Standardized reflectance",
    color = "Mineral"
  ) +
  theme_minimal()
