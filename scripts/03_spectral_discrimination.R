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

# ===============================

# ===============================