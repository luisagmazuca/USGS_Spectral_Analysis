#===========================================
# 01 - Construct the Fourier basis
#===========================================
#1. Create a Fourier basis function
fourier_basis <- function(lambda, K) {
  
  stopifnot(K >= 1, K %% 2 == 1)
  
  a <- min(lambda)
  b <- max(lambda)
  
  t <- (lambda - a) / (b - a)
  
  M <- (K - 1) / 2
  
  F <- matrix(
    1,
    nrow = length(lambda),
    ncol = K
  )
  
  if (M > 0) {
    for (k in seq_len(M)) {
      
      F[, 2 * k] <- cos(2 * pi * k * t)
      
      F[, 2 * k + 1] <- sin(2 * pi * k * t)
    }
  }
  
  colnames(F) <- paste0("F", seq_len(K))
  
  F
}

#2. Construct the basis matrix
K <- 31

F <- fourier_basis(lambda, K)

dim(F)

#3. Visualize the Fourier basis
F_plot <- fourier_basis(lambda, K = 7)

as_tibble(F_plot) %>%
  mutate(wavelength = lambda) %>%
  pivot_longer(
    cols = -wavelength,
    names_to = "basis",
    values_to = "value"
  ) %>%
  ggplot(aes(wavelength, value, color = basis)) +
  geom_line(linewidth = 0.7) +
  labs(
    title = "Fourier Basis Functions",
    subtitle = "Three harmonics and a constant",
    x = "Wavelength (µm)",
    y = "Basis function value",
    color = "Basis"
  ) +
  theme_minimal()
#===========================================
# 02 - Estimate the Fourier coefficients
#===========================================
fourier_coefficients <- qr.solve(F, y)

y_fourier <- as.vector(
  F %*% fourier_coefficients
)

length(fourier_coefficients)

#Calculate the reconstruction metrics
fourier_metrics <- tibble(
  K = K,
  
  RMSE = sqrt(mean((y - y_fourier)^2)),
  
  MAE = mean(abs(y - y_fourier)),
  
  max_error = max(abs(y - y_fourier)),
  
  R_squared = 1 -
    sum((y - y_fourier)^2) /
    sum((y - mean(y))^2),
  
  compression = 100 * (1 - K / length(y))
)

fourier_metrics

#===========================================
# 03 - Plot the Fourier approximation
#===========================================
tibble(
  wavelength = lambda,
  original = as.numeric(y),
  Fourier = y_fourier
) %>%
  ggplot(aes(wavelength)) +
  geom_line(
    aes(y = original, color = "Original"),
    linewidth = 0.8
  ) +
  geom_line(
    aes(y = Fourier, color = "Fourier"),
    linewidth = 0.8,
    linetype = "dashed"
  ) +
  scale_color_manual(
    values = c(
      "Original" = "black",
      "Fourier" = "steelblue"
    )
  ) +
  labs(
    title = "Fourier Approximation of Actinolite",
    subtitle = "31 Fourier basis functions",
    x = "Wavelength (µm)",
    y = "Absolute reflectance",
    color = "Spectrum"
  ) +
  theme_minimal()

#===========================================
# 04 - Create a reusable Fourier approximation function
#===========================================
fit_fourier <- function(lambda, y, K) {
  
  F <- fourier_basis(lambda, K)
  
  coefficients <- qr.solve(F, y)
  
  fitted <- as.vector(F %*% coefficients)
  
  residual <- y - fitted
  
  list(
    coefficients = coefficients,
    fitted = fitted,
    rmse = sqrt(mean(residual^2)),
    mae = mean(abs(residual)),
    max_error = max(abs(residual))
  )
}

#===========================================
# 05 - Compare B-splines and Fourier approximation
#===========================================
K_comparison <- c(
  5, 11, 21, 31, 51,
  75, 101, 151, 201
)

#1. Calculate reconstruction metrics
method_comparison <- map_dfr(
  K_comparison,
  function(k) {
    
    spline_fit <- fit_bspline(lambda, y, k)
    
    fourier_fit <- fit_fourier(lambda, y, k)
    
    tibble(
      K = k,
      
      method = c("B-spline", "Fourier"),
      
      RMSE = c(
        spline_fit$rmse,
        fourier_fit$rmse
      ),
      
      MAE = c(
        spline_fit$mae,
        fourier_fit$mae
      ),
      
      max_error = c(
        spline_fit$max_error,
        fourier_fit$max_error
      ),
      
      compression = 100 * (1 - k / length(y))
    )
  }
)

print(method_comparison, n = Inf)

#2. Compare RMSE
ggplot(
  method_comparison,
  aes(K, RMSE, color = method)
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  scale_y_log10() +
  labs(
    title = "Comparison of Functional Approximation Methods",
    subtitle = "Actinolite spectral reconstruction",
    x = "Number of basis functions",
    y = "Reconstruction RMSE (log scale)",
    color = "Method"
  ) +
  theme_minimal()

#3. Compare the reconstructed curves
comparison_curves <- map_dfr(
  c(11, 31, 75, 151),
  function(k) {
    
    tibble(
      wavelength = lambda,
      original = as.numeric(y),
      B_spline = fit_bspline(lambda, y, k)$fitted,
      Fourier = fit_fourier(lambda, y, k)$fitted,
      K = k
    )
  }
)

comparison_curves %>%
  pivot_longer(
    cols = c(original, B_spline, Fourier),
    names_to = "method",
    values_to = "reflectance"
  ) %>%
  ggplot(aes(wavelength, reflectance, color = method)) +
  geom_line(linewidth = 0.6) +
  facet_wrap(~ K, labeller = label_both) +
  scale_color_manual(
    values = c(
      "original" = "black",
      "B_spline" = "red",
      "Fourier" = "steelblue"
    )
  ) +
  labs(
    title = "B-Spline and Fourier Reconstruction",
    x = "Wavelength (µm)",
    y = "Absolute reflectance",
    color = "Method"
  ) +
  theme_minimal()
#===========================================
# 05 - Compare regional reconstruction errors
#===========================================
calculate_regional_rmse <- function(lambda, y, fitted) {
  
  residual <- y - fitted
  
  tibble(
    Global = sqrt(mean(residual^2)),
    
    Region1 = sqrt(mean(
      residual[lambda >= 0.90 & lambda <= 1.05]^2
    )),
    
    Region2 = sqrt(mean(
      residual[lambda >= 1.65 & lambda <= 1.90]^2
    )),
    
    Region3 = sqrt(mean(
      residual[lambda >= 2.30 & lambda <= 2.45]^2
    ))
  )
}

#Apply this function to both approximation methods
regional_comparison <- map_dfr(
  K_comparison,
  function(k) {
    
    spline_fit <- fit_bspline(lambda, y, k)
    
    fourier_fit <- fit_fourier(lambda, y, k)
    
    bind_rows(
      
      calculate_regional_rmse(
        lambda, y, spline_fit$fitted
      ) %>%
        mutate(method = "B-spline", K = k),
      
      calculate_regional_rmse(
        lambda, y, fourier_fit$fitted
      ) %>%
        mutate(method = "Fourier", K = k)
      
    )
  }
)

regional_comparison

#Visualize the results
regional_comparison %>%
  pivot_longer(
    cols = c(Global, Region1, Region2, Region3),
    names_to = "region",
    values_to = "RMSE"
  ) %>%
  ggplot(aes(K, RMSE, color = method)) +
  geom_line() +
  geom_point() +
  facet_wrap(~ region, scales = "free_y") +
  scale_y_log10() +
  labs(
    title = "Regional Functional Reconstruction Errors",
    x = "Number of basis functions",
    y = "RMSE (log scale)",
    color = "Method"
  ) +
  theme_minimal()
#===========================================
# Phase V — Extend the analysis to all ASDFR spectra
# 07 - Simultaneous functional approximation
#===========================================
#1. Create a general matrix approximation function
fit_spectral_matrix <- function(R, lambda, K, method) {
  
  basis <- switch(
    method,
    
    "B-spline" = bs(
      lambda,
      df = K,
      degree = 3,
      intercept = TRUE,
      Boundary.knots = range(lambda)
    ),
    
    "Fourier" = fourier_basis(lambda, K),
    
    stop("Unknown approximation method")
  )
  
  coefficients <- t(
    qr.solve(basis, t(R))
  )
  
  fitted <- coefficients %*% t(basis)
  
  residuals <- R - fitted
  
  rownames(coefficients) <- rownames(R)
  
  list(
    basis = basis,
    coefficients = coefficients,
    fitted = fitted,
    residuals = residuals,
    RMSE = sqrt(rowMeans(residuals^2)),
    MAE = rowMeans(abs(residuals)),
    max_error = apply(abs(residuals), 1, max)
  )
}

#2. Test with 75 basis functions
spline_all <- fit_spectral_matrix(
  R,
  lambda,
  K = 75,
  method = "B-spline"
)

fourier_all <- fit_spectral_matrix(
  R,
  lambda,
  K = 75,
  method = "Fourier"
)

dim(spline_all$coefficients)

dim(fourier_all$coefficients)

#===========================================
# 08 - Evaluate both methods across all minerals
#===========================================
#construct metadata in the same order as the spectral matrix.
matrix_metadata <- tibble(
  source_file = rownames(R)
) %>%
  left_join(
    asdfr_data %>%
      distinct(
        source_file,
        mineral,
        specimen_group,
        group_id
      ),
    by = "source_file"
  )

stopifnot(
  nrow(matrix_metadata) == nrow(R),
  identical(matrix_metadata$source_file, rownames(R)),
  !anyNA(matrix_metadata$mineral),
  !anyNA(matrix_metadata$group_id)
)

#Calculate reconstruction errors across all candidate basis dimensions
all_method_results <- map_dfr(
  K_comparison,
  function(k) {
    
    map_dfr(
      c("B-spline", "Fourier"),
      function(m) {
        
        fit <- fit_spectral_matrix(
          R, lambda, k, m
        )
        
        matrix_metadata %>%
          mutate(
            K = k,
            method = m,
            RMSE = fit$RMSE,
            MAE = fit$MAE,
            max_error = fit$max_error
          )
      }
    )
  }
)

#1. Summarize errors by specimen group
group_reconstruction_results <- all_method_results %>%
  group_by(mineral, group_id, K, method) %>%
  summarise(
    mean_RMSE = mean(RMSE),
    mean_MAE = mean(MAE),
    max_error = max(max_error),
    .groups = "drop"
  )

#2. Summarize errors by mineral
mineral_reconstruction_results <-
  group_reconstruction_results %>%
  group_by(mineral, K, method) %>%
  summarise(
    mean_RMSE = mean(mean_RMSE),
    
    sd_RMSE = sd(mean_RMSE),
    
    n_groups = n(),
    
    .groups = "drop"
  )

mineral_reconstruction_results

#3. Plot reconstruction error by mineral
ggplot(
  mineral_reconstruction_results,
  aes(K, mean_RMSE, color = method)
) +
  geom_line() +
  geom_point(size = 1.5) +
  facet_wrap(~ mineral, scales = "free_y") +
  scale_y_log10() +
  labs(
    title = "Functional Approximation Across Minerals",
    subtitle = "Specimen-group-weighted reconstruction RMSE",
    x = "Number of basis functions",
    y = "Mean RMSE (log scale)",
    color = "Method"
  ) +
  theme_minimal()
#===========================================
# 09 - Select a candidate basis dimension
#===========================================
#Calculate an overall mineral-weighted summary
overall_reconstruction <- mineral_reconstruction_results %>%
  group_by(K, method) %>%
  summarise(
    overall_mean_RMSE = mean(mean_RMSE),
    worst_mineral_RMSE = max(mean_RMSE),
    best_mineral_RMSE = min(mean_RMSE),
    sd_mineral_RMSE = sd(mean_RMSE),
    .groups = "drop"
  ) %>%
  mutate(
    compression = 100 * (1 - K / length(lambda))
  ) %>%
  arrange(K, method)

print(overall_reconstruction, n = Inf)

#Validate the corrected results
stopifnot(
  all(
    overall_reconstruction$worst_mineral_RMSE >=
      overall_reconstruction$overall_mean_RMSE
  ),
  all(
    overall_reconstruction$best_mineral_RMSE <=
      overall_reconstruction$overall_mean_RMSE
  )
)
#===========================================
# 10 - Save the functional approximation results
#===========================================
write_csv(
  method_comparison,
  here("results/tables/single_spectrum_comparison.csv")
)

write_csv(
  regional_comparison,
  here("results/tables/regional_method_comparison.csv")
)

write_csv(
  mineral_reconstruction_results,
  here("results/tables/mineral_reconstruction_results.csv")
)

write_csv(
  overall_reconstruction,
  here("results/tables/overall_reconstruction.csv")
)


#===========================================
# 
#===========================================