#===========================================
# 01 - Prepare the functional dataset
#===========================================
library(fda)
library(tidyverse)
library(here)

fpca_data <- clean_mineral_data %>%
  filter(instrument == "ASDFR") %>%
  group_by(sample) %>%
  mutate(
    snv = (reflectance - mean(reflectance)) /
      sd(reflectance)
  ) %>%
  ungroup()

#Check the available minerals
fpca_data %>%
  distinct(mineral, sample, group_id) %>%
  group_by(mineral) %>%
  summarise(
    n_spectra = n(),
    n_groups = n_distinct(group_id),
    .groups = "drop"
  )
#===========================================
# 02 - Construct the spectral matrix
#===========================================
spectral_wide <- fpca_data %>%
  select(wavelength, sample, snv) %>%
  pivot_wider(
    names_from = sample,
    values_from = snv
  ) %>%
  arrange(wavelength)

lambda <- spectral_wide$wavelength

Y <- spectral_wide %>%
  select(-wavelength) %>%
  as.matrix()

dim(Y)

#Create the corresponding metadata in the same order as the matrix
fpca_metadata <- fpca_data %>%
  distinct(sample, mineral, group_id) %>%
  slice(match(colnames(Y), sample))

stopifnot(
  identical(colnames(Y), fpca_metadata$sample),
  all(is.finite(Y))
)

#===========================================
# 03 - Create the B-spline basis
#===========================================
K <- 75

bspline_basis <- create.bspline.basis(
  rangeval = range(lambda),
  nbasis = K,
  norder = 4
)

plot(
  bspline_basis,
  main = "Cubic B-Spline Basis Functions"
)

#===========================================
# 04 - Construct the functional data object
#===========================================
spectral_fd <- smooth.basis(
  argvals = lambda,
  y = Y,
  fdParobj = bspline_basis
)$fd

dim(spectral_fd$coefs)

#Plot
plot(
  spectral_fd,
  xlab = "Wavelength (µm)",
  ylab = "Standardized reflectance",
  main = "Functional Mineral Spectral Signatures"
)

#===========================================
# 05 - Calculate specimen-group mean functions
#===========================================
group_indices <- split(
  seq_len(ncol(Y)),
  fpca_metadata$group_id
)

group_coefs <- vapply(
  group_indices,
  function(idx) {
    rowMeans(
      spectral_fd$coefs[, idx, drop = FALSE]
    )
  },
  numeric(K)
)

group_fd <- fd(
  coef = group_coefs,
  basisobj = bspline_basis
)

group_metadata <- fpca_metadata %>%
  distinct(group_id, mineral) %>%
  slice(match(colnames(group_coefs), group_id))

dim(group_coefs)

#===========================================
# 06 - Perform functional PCA
#===========================================
fpca_result <- pca.fd(
  fdobj = group_fd,
  nharm = 5,
  centerfns = TRUE
)

#Calculate the explained variance
fpca_variance <- tibble(
  PC = seq_along(fpca_result$varprop),
  variance = fpca_result$varprop,
  cumulative = cumsum(fpca_result$varprop)
)

fpca_variance

#===========================================
# 07 - Create the scree plot
#===========================================
ggplot(fpca_variance, aes(PC, variance)) +
  geom_col(fill = "steelblue", width = 0.6) +
  geom_line(aes(y = cumulative), color = "red") +
  geom_point(aes(y = cumulative), color = "red") +
  scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  scale_x_continuous(breaks = 1:5) +
  labs(
    title = "Functional PCA Scree Plot",
    subtitle = "Individual and cumulative explained variance",
    x = "Functional principal component",
    y = "Proportion of explained variance"
  ) +
  theme_minimal()

#===========================================
# 08 - Plot the functional principal components
#===========================================
harmonics <- eval.fd(
  lambda,
  fpca_result$harmonics
)

harmonic_data <- as_tibble(harmonics)
names(harmonic_data) <- paste0("PC", 1:5)

harmonic_data <- harmonic_data %>%
  mutate(wavelength = lambda) %>%
  pivot_longer(
    cols = -wavelength,
    names_to = "PC",
    values_to = "value"
  )

ggplot(harmonic_data, aes(wavelength, value)) +
  geom_line(color = "steelblue") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  facet_wrap(~ PC, scales = "free_y") +
  labs(
    title = "Functional Principal Component Eigenfunctions",
    x = "Wavelength (µm)",
    y = "Eigenfunction value"
  ) +
  theme_minimal()

#===========================================
# 09 - Visualize mineral separation
#===========================================
fpca_scores <- as_tibble(fpca_result$scores)

names(fpca_scores) <- paste0("PC", 1:5)

fpca_scores <- bind_cols(
  group_metadata,
  fpca_scores
)

ggplot(
  fpca_scores,
  aes(PC1, PC2, color = mineral)
) +
  geom_point(size = 3.5) +
  labs(
    title = "Functional PCA of Mineral Spectra",
    subtitle = "Each point represents a specimen group",
    x = sprintf(
      "FPC1 (%.1f%%)",
      100 * fpca_result$varprop[1]
    ),
    y = sprintf(
      "FPC2 (%.1f%%)",
      100 * fpca_result$varprop[2]
    ),
    color = "Mineral"
  ) +
  theme_minimal()


