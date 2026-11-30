#===========================================
# 01 - Construct the spectral matrix in R
#===========================================
#1. Load the data
library(tidyverse)
library(here)
library(splines)

asdfr_data <- readRDS(
  here("data/processed/mineral_spectra_asdfr.rds")
)

dim(asdfr_data)

#2. Construct the wavelength vector
lambda <- asdfr_data %>%
  distinct(channel, wavelength) %>%
  arrange(channel) %>%
  pull(wavelength)

length(lambda)
range(lambda)

stopifnot(
  length(lambda) == 2151,
  all(diff(lambda) > 0)
)


#3. Construct the spectral matrix
spectral_wide <- asdfr_data %>%
  select(
    source_file,
    channel,
    reflectance
  ) %>%
  arrange(channel) %>%
  pivot_wider(
    names_from = channel,
    values_from = reflectance,
    names_sort = TRUE
  )

sample_ids <- spectral_wide$source_file

R <- spectral_wide %>%
  select(-source_file) %>%
  as.matrix()

rownames(R) <- sample_ids

dim(R)

stopifnot(
  ncol(R) == length(lambda),
  identical(
    as.integer(colnames(R)),
    seq_along(lambda)
  ),
  all(is.finite(R))
)

#===========================================
# 02 - Approximate a single spectrum using B-splines
#===========================================
#1. Select a spectrum
example_spectrum <- asdfr_data %>%
  filter(mineral == "Actinolite") %>%
  slice_head(n = 1) %>%
  pull(source_file)

y <- R[example_spectrum, ]

length(y)

#2. Construct the basis matrix
K <- 30

B <- bs(
  lambda,
  df = K,
  degree = 3,
  intercept = TRUE,
  Boundary.knots = range(lambda)
)

dim(B)

#3. Visualize the basis functions
basis_data <- as_tibble(
  B,
  .name_repair = "unique"
) %>%
  set_names(paste0("B", seq_len(K))) %>%
  mutate(wavelength = lambda) %>%
  pivot_longer(
    cols = -wavelength,
    names_to = "basis",
    values_to = "value"
  )

ggplot(
  basis_data,
  aes(
    x = wavelength,
    y = value,
    color = basis
  )
) +
  geom_line(linewidth = 0.6) +
  labs(
    title = "Cubic B-Spline Basis Functions",
    subtitle = paste(K, "basis functions"),
    x = "Wavelength (µm)",
    y = "Basis function value"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

#===========================================
# 03 - Estimate the basis coefficients using least squares
#===========================================
#QR decomposition
coefficients <- qr.solve(B, y)

length(coefficients)

head(coefficients)

#Reconstruct the spectrum
y_hat <- as.vector(B %*% coefficients)

length(y_hat)

#===========================================
# 04 - Evaluate the functional approximation
#===========================================
#1. Plot the original and reconstructed spectra
approximation_data <- tibble(
  wavelength = lambda,
  original = as.numeric(y),
  approximation = y_hat
)

ggplot(approximation_data, aes(x = wavelength)) +
  geom_line(
    aes(y = original, color = "Original"),
    linewidth = 0.8
  ) +
  geom_line(
    aes(y = approximation, color = "B-spline"),
    linewidth = 0.8,
    linetype = "dashed"
  ) +
  scale_color_manual(
    values = c(
      "Original" = "black",
      "B-spline" = "red"
    )
  ) +
  labs(
    title = "B-Spline Approximation of Actinolite",
    subtitle = paste(K, "cubic B-spline basis functions"),
    x = "Wavelength (µm)",
    y = "Absolute reflectance",
    color = "Spectrum"
  ) +
  theme_minimal()

#2. Calculate the reconstruction RMSE
rmse <- sqrt(mean((y - y_hat)^2))

rmse

#calculate the mean absolute error, maximum absolute error, and coefficient of determination
approximation_metrics <- tibble(
  n_basis = K,
  
  RMSE = sqrt(mean((y - y_hat)^2)),
  
  MAE = mean(abs(y - y_hat)),
  
  max_error = max(abs(y - y_hat)),
  
  R_squared = 1 -
    sum((y - y_hat)^2) /
    sum((y - mean(y))^2),
  
  compression_percentage =
    100 * (1 - K / length(y))
)

approximation_metrics

#3. Plot the residuals
approximation_data %>%
  mutate(residual = original - approximation) %>%
  ggplot(aes(wavelength, residual)) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  geom_line(color = "steelblue") +
  labs(
    title = "B-Spline Reconstruction Residuals",
    x = "Wavelength (µm)",
    y = "Reconstruction error"
  ) +
  theme_minimal()

#===========================================
# 05 - Investigate different numbers of basis functions
#===========================================
K_values <- c(5, 10, 20, 30, 50, 75, 100, 150, 200)

#1. reusable approximation function
fit_bspline <- function(lambda, y, K) {
  
  B <- bs(
    lambda,
    df = K,
    degree = 3,
    intercept = TRUE,
    Boundary.knots = range(lambda)
  )
  
  coefficients <- qr.solve(B, y)
  
  fitted <- as.vector(B %*% coefficients)
  
  list(
    coefficients = coefficients,
    fitted = fitted,
    rmse = sqrt(mean((y - fitted)^2)),
    mae = mean(abs(y - fitted)),
    max_error = max(abs(y - fitted))
  )
}

#2. Evaluate all basis dimensions
basis_results <- map_dfr(
  K_values,
  function(k) {
    
    fit <- fit_bspline(lambda, y, k)
    
    tibble(
      K = k,
      RMSE = fit$rmse,
      MAE = fit$mae,
      max_error = fit$max_error,
      compression = 100 * (1 - k / length(y))
    )
  }
)

basis_results

#3. Plot RMSE against basis dimension
ggplot(basis_results, aes(K, RMSE)) +
  geom_line(color = "steelblue") +
  geom_point(size = 2.5) +
  scale_x_continuous(breaks = K_values) +
  labs(
    title = "Effect of Basis Dimension on Reconstruction Error",
    subtitle = "Cubic B-spline approximation",
    x = "Number of basis functions",
    y = "Reconstruction RMSE"
  ) +
  theme_minimal()

#===========================================
# 06 - Compare the reconstructed curves
#===========================================
comparison_K <- c(10, 30, 50, 100, 200)

basis_comparison <- map_dfr(
  comparison_K,
  function(k) {
    
    fit <- fit_bspline(lambda, y, k)
    
    tibble(
      wavelength = lambda,
      original = as.numeric(y),
      fitted = fit$fitted,
      K = k
    )
  }
)

ggplot(basis_comparison, aes(wavelength)) +
  geom_line(
    aes(y = original),
    color = "black",
    linewidth = 0.7
  ) +
  geom_line(
    aes(y = fitted),
    color = "red",
    linewidth = 0.7,
    linetype = "dashed"
  ) +
  facet_wrap(
    ~ K,
    ncol = 2,
    labeller = label_both
  ) +
  labs(
    title = "Comparison of B-Spline Approximations",
    subtitle = "Black: original; red: reconstructed spectrum",
    x = "Wavelength (µm)",
    y = "Absolute reflectance"
  ) +
  theme_minimal()

#===========================================
# 06 - Preserve the discriminative spectral region
#===========================================
regional_results <- map_dfr(
  K_values,
  function(k) {
    
    fit <- fit_bspline(lambda, y, k)
    
    residual <- y - fit$fitted
    
    region1 <- lambda >= 0.90 & lambda <= 1.05
    region2 <- lambda >= 1.65 & lambda <= 1.90
    region3 <- lambda >= 2.30 & lambda <= 2.45
    
    tibble(
      K = k,
      
      RMSE_global = sqrt(mean(residual^2)),
      
      RMSE_region1 = sqrt(mean(
        residual[region1]^2
      )),
      
      RMSE_region2 = sqrt(mean(
        residual[region2]^2
      )),
      
      RMSE_region3 = sqrt(mean(
        residual[region3]^2
      ))
    )
  }
)

regional_results

#Plot the results
regional_results %>%
  pivot_longer(
    cols = -K,
    names_to = "region",
    values_to = "RMSE"
  ) %>%
  ggplot(aes(K, RMSE, color = region)) +
  geom_line() +
  geom_point() +
  labs(
    title = "Global and Regional Reconstruction Error",
    x = "Number of basis functions",
    y = "RMSE",
    color = "Spectral region"
  ) +
  theme_minimal()

#===========================================
# Correct the ASDNG bandpass
#===========================================
asdng_bandpass_file <- list.files(
  here("data/raw"),
  pattern = "Bandpass.*ASDNG",
  recursive = TRUE,
  full.names = TRUE
)

stopifnot(length(asdng_bandpass_file) == 1)

bandpass_asdng <- scan(
  asdng_bandpass_file,
  what = numeric(),
  skip = 1,
  quiet = TRUE
)

stopifnot(
  length(bandpass_asdng) == length(lambda),
  all(is.finite(bandpass_asdng)),
  all(bandpass_asdng > 0)
)

#Compare the instrument resolutions
bandpass_comparison <- tibble(
  wavelength = lambda,
  ASDFR = bandpass,
  ASDNG = bandpass_asdng
)

bandpass_comparison %>%
  pivot_longer(
    cols = -wavelength,
    names_to = "instrument",
    values_to = "bandpass"
  ) %>%
  ggplot(aes(wavelength, bandpass, color = instrument)) +
  geom_line() +
  labs(
    title = "ASD Instrument Spectral Resolution",
    x = "Wavelength (µm)",
    y = "Bandpass (FWHM, µm)",
    color = "Instrument"
  ) +
  theme_minimal()

#Confirm the bandpass units from the reference metadata before interpreting this plot & Update the dataset:
clean_mineral_data <- clean_mineral_data %>%
  mutate(
    bandpass = case_when(
      instrument == "ASDFR" ~ bandpass_comparison$ASDFR[channel],
      instrument == "ASDNG" ~ bandpass_comparison$ASDNG[channel],
      TRUE ~ NA_real_
    )
  )
