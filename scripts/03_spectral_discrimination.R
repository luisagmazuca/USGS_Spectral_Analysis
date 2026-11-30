#Wavelength-specific statistical discrimination
# ===============================
# 01 - Compare mean spectral signatures
# ===============================
#1. Calculate specimen-group means
library(tidyverse)

specimen_spectra <- mineral_data %>%
  group_by(mineral, specimen_group, channel, wavelength) %>%
  summarise(
    mean_raw = mean(reflectance, na.rm = TRUE),
    mean_snv = mean(reflectance_snv, na.rm = TRUE),
    n_measurements = sum(!is.na(reflectance)),
    .groups = "drop"
  )

glimpse(specimen_spectra)

#2. Calculate mineral-level statistics
mineral_summary <- specimen_spectra %>%
  group_by(mineral, channel, wavelength) %>%
  summarise(
    mineral_mean_raw = mean(mean_raw, na.rm = TRUE),
    sd_raw = sd(mean_raw, na.rm = TRUE),
    
    mineral_mean_snv = mean(mean_snv, na.rm = TRUE),
    sd_snv = sd(mean_snv, na.rm = TRUE),
    
    n_specimens = n(),
    .groups = "drop"
  ) %>%
  rename(
    mean_raw = mineral_mean_raw,
    mean_snv = mineral_mean_snv
  )

#3. Plot the mean raw spectra
ggplot(
  mineral_summary,
  aes(
    x = wavelength,
    y = mean_raw,
    color = mineral,
    fill = mineral
  )
) +
  geom_ribbon(
    aes(
      ymin = mean_raw - sd_raw,
      ymax = mean_raw + sd_raw
    ),
    alpha = 0.15,
    color = NA
  ) +
  geom_line(linewidth = 0.8) +
  labs(
    title = "Mean Mineral Spectral Signatures",
    subtitle = "Specimen-group means ± 1 standard deviation",
    x = "Wavelength (µm)",
    y = "Absolute Reflectance",
    color = "Mineral",
    fill = "Mineral"
  ) +
  theme_minimal()

#4. Plot the mean normalized spectra
ggplot(
  mineral_summary,
  aes(
    x = wavelength,
    y = mean_snv,
    color = mineral,
    fill = mineral
  )
) +
  geom_ribbon(
    aes(
      ymin = mean_snv - sd_snv,
      ymax = mean_snv + sd_snv
    ),
    alpha = 0.15,
    color = NA
  ) +
  geom_line(linewidth = 0.8) +
  labs(
    title = "Mean Normalized Mineral Spectral Signatures",
    subtitle = "SNV normalization",
    x = "Wavelength (µm)",
    y = "Standardized Reflectance",
    color = "Mineral",
    fill = "Mineral"
  ) +
  theme_minimal()
# ===============================
# 02 - Calculate the Fisher discrimination score
# ===============================
#1. Restructure the mineral summary
discrimination_data <- mineral_summary %>%
  select(
    mineral,
    channel,
    wavelength,
    mean_raw,
    sd_raw,
    mean_snv,
    sd_snv
  ) %>%
  pivot_wider(
    names_from = mineral,
    values_from = c(
      mean_raw,
      sd_raw,
      mean_snv,
      sd_snv
    )
  )

#2. Calculate the Fisher scores
discrimination_data <- discrimination_data %>%
  mutate(
    fisher_raw =
      (mean_raw_Actinolite - mean_raw_Albite)^2 /
      (sd_raw_Actinolite^2 + sd_raw_Albite^2),
    
    fisher_snv =
      (mean_snv_Actinolite - mean_snv_Albite)^2 /
      (sd_snv_Actinolite^2 + sd_snv_Albite^2)
  )

#Check for undefined or infinite scores caused by zero within-mineral variance
discrimination_data %>%
  summarise(
    invalid_raw = sum(!is.finite(fisher_raw)),
    invalid_snv = sum(!is.finite(fisher_snv))
  )

#3. Plot the Fisher discrimination scores
discrimination_data %>%
  select(wavelength, fisher_raw, fisher_snv) %>%
  pivot_longer(
    cols = c(fisher_raw, fisher_snv),
    names_to = "method",
    values_to = "fisher_score"
  ) %>%
  filter(is.finite(fisher_score)) %>%
  ggplot(aes(x = wavelength, y = fisher_score)) +
  geom_line(color = "steelblue", linewidth = 0.6) +
  facet_wrap(
    ~ method,
    ncol = 1,
    scales = "free_y",
    labeller = as_labeller(
      c(
        fisher_raw = "Raw reflectance",
        fisher_snv = "SNV normalization"
      )
    )
  ) +
  labs(
    title = "Wavelength-Specific Fisher Discrimination Score",
    subtitle = "Actinolite versus Albite",
    x = "Wavelength (µm)",
    y = "Fisher score"
  ) +
  theme_minimal()

# ===============================
# 03 - Identify the most discriminative wavelengths
# ===============================
top_wavelengths_raw <- discrimination_data %>%
  filter(is.finite(fisher_raw)) %>%
  arrange(desc(fisher_raw)) %>%
  select(wavelength, fisher_raw) %>%
  slice_head(n = 10)

top_wavelengths_snv <- discrimination_data %>%
  filter(is.finite(fisher_snv)) %>%
  arrange(desc(fisher_snv)) %>%
  select(wavelength, fisher_snv) %>%
  slice_head(n = 10)

top_wavelengths_raw
top_wavelengths_snv

#identify informative wavelength intervals by grouping wavelengths into 0.05 µm bins
discriminative_regions <- discrimination_data %>%
  mutate(
    region = floor(wavelength * 20 + 1e-4) / 20
  ) %>%
  group_by(region) %>%
  summarise(
    mean_fisher_raw = mean(
      fisher_raw[is.finite(fisher_raw)]
    ),
    mean_fisher_snv = mean(
      fisher_snv[is.finite(fisher_snv)]
    ),
    n_channels = n(),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_fisher_snv))

head(discriminative_regions, 10)

#Further inspect the optimal wavelength
best_wavelength <- discrimination_data %>%
  filter(is.finite(fisher_snv)) %>%
  slice_max(fisher_snv, n = 1, with_ties = FALSE) %>%
  mutate(
    mean_difference =
      mean_snv_Actinolite - mean_snv_Albite,
    
    numerator = mean_difference^2,
    
    denominator =
      sd_snv_Actinolite^2 + sd_snv_Albite^2
  )

best_wavelength %>%
  select(
    wavelength,
    mean_snv_Actinolite,
    mean_snv_Albite,
    sd_snv_Actinolite,
    sd_snv_Albite,
    numerator,
    denominator,
    fisher_snv
  )

#Visualize individual measurements at the optimal wavelength
best_channel <- best_wavelength$channel[1]

mineral_data %>%
  filter(channel == best_channel) %>%
  ggplot(
    aes(
      x = mineral,
      y = reflectance_snv,
      color = specimen_group
    )
  ) +
  geom_boxplot(
    aes(group = mineral),
    color = "gray40",
    outlier.shape = NA
  ) +
  geom_jitter(width = 0.1, size = 3) +
  labs(
    title = "Mineral Separation at the Optimal Wavelength",
    subtitle = "SNV reflectance at approximately 0.962 µm",
    x = "Mineral",
    y = "Standardized reflectance",
    color = "Specimen group"
  ) +
  theme_minimal()
# ===============================
# 04 - Evaluate the robustness of wavelength selection
# ===============================
#1. reusable Fisher score function
calculate_fisher <- function(data) {
  
  data %>%
    group_by(mineral, channel, wavelength) %>%
    summarise(
      mu = mean(mean_snv, na.rm = TRUE),
      variance = var(mean_snv, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    pivot_wider(
      names_from = mineral,
      values_from = c(mu, variance)
    ) %>%
    mutate(
      denominator =
        variance_Actinolite + variance_Albite,
      
      fisher_score = if_else(
        denominator > 0,
        (mu_Actinolite - mu_Albite)^2 / denominator,
        NA_real_
      )
    )
}

#2. Remove one specimen group at a time
specimen_spectra <- specimen_spectra %>%
  mutate(
    group_id = paste(mineral, specimen_group, sep = "_")
  )

groups <- unique(specimen_spectra$group_id)

fisher_sensitivity <- map_dfr(
  groups,
  function(g) {
    
    reduced_data <- specimen_spectra %>%
      filter(group_id != g)
    
    calculate_fisher(reduced_data) %>%
      mutate(excluded_group = g)
  }
)

#3. Plot the sensitivity analysis
ggplot(
  fisher_sensitivity %>%
    filter(is.finite(fisher_score)),
  aes(
    x = wavelength,
    y = fisher_score,
    color = excluded_group
  )
) +
  geom_line(alpha = 0.8, linewidth = 0.6) +
  scale_y_continuous(
    trans = scales::pseudo_log_trans(sigma = 1)
  ) +
  labs(
    title = "Sensitivity of Fisher Discrimination Scores",
    subtitle = "Leave-one-specimen-group-out analysis",
    x = "Wavelength (µm)",
    y = "Fisher score (pseudo-log scale)",
    color = "Excluded group"
  ) +
  theme_minimal()

#4. Identify the optimal wavelength in each iteration
sensitivity_results <- fisher_sensitivity %>%
  filter(is.finite(fisher_score)) %>%
  group_by(excluded_group) %>%
  slice_max(
    fisher_score,
    n = 1,
    with_ties = FALSE
  ) %>%
  select(
    excluded_group,
    wavelength,
    fisher_score
  ) %>%
  ungroup()

sensitivity_results
# ===============================
# 05 - Prepare to expand the mineral dataset
# ===============================
#1. Check mineral availability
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

mineral_inventory <- map_dfr(
  selected_minerals,
  function(m) {
    
    matched_files <- asd_spectra$file[
      str_detect(
        basename(asd_spectra$file),
        fixed(paste0("_", m, "_"), ignore_case = TRUE)
      )
    ]
    
    tibble(
      mineral = m,
      n_spectra = length(matched_files)
    )
  }
)

mineral_inventory %>%
  arrange(desc(n_spectra))

#2. Visualize the availability
ggplot(
  mineral_inventory,
  aes(
    x = reorder(mineral, n_spectra),
    y = n_spectra
  )
) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(
    title = "Availability of ASD Mineral Spectra",
    x = "Mineral",
    y = "Number of spectral measurements"
  ) +
  theme_minimal()
