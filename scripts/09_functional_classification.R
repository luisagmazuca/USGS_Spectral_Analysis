#===========================================
# 01 - Select minerals for classification
#===========================================
library(fda)
library(tidyverse)
library(here)

#Identify the eligible minerals automatically
eligible_minerals <- group_metadata %>%
  count(mineral, name = "n_groups") %>%
  filter(n_groups >= 2) %>%
  pull(mineral)

eligible_minerals

#Create the classification dataset
class_metadata <- group_metadata %>%
  filter(mineral %in% eligible_minerals)

class_coefs <- group_coefs[
  , match(
    class_metadata$group_id,
    colnames(group_coefs)
  ),
  drop = FALSE
]

class_metadata <- class_metadata %>%
  mutate(mineral = factor(mineral))

dim(class_coefs)

class_metadata

#===========================================
# 02 - Create the functional classification function
#===========================================
#This function performs FPCA and LDA separately within every cross-validation fold
functional_cv <- function(q = 2) {
  
  n <- nrow(class_metadata)
  
  results <- vector("list", n)
  
  for (i in seq_len(n)) {
    
    # Training and testing indices
    train_idx <- setdiff(seq_len(n), i)
    test_idx <- i
    
    # Training functional object
    train_fd <- fd(
      coef = class_coefs[, train_idx, drop = FALSE],
      basisobj = bspline_basis
    )
    
    # Testing functional object
    test_fd <- fd(
      coef = class_coefs[, test_idx, drop = FALSE],
      basisobj = bspline_basis
    )
    
    # FPCA using training data only
    train_fpca <- pca.fd(
      fdobj = train_fd,
      nharm = q,
      centerfns = TRUE
    )
    
    # Training scores
    train_scores <- as.data.frame(
      train_fpca$scores
    )
    
    names(train_scores) <- paste0("PC", seq_len(q))
    
    # Center testing function using training mean
    test_centered <- test_fd - train_fpca$meanfd
    
    # Project testing function onto training eigenfunctions
    test_scores <- inprod(
      test_centered,
      train_fpca$harmonics
    )
    
    test_scores <- as.data.frame(
      matrix(test_scores, nrow = 1)
    )
    
    names(test_scores) <- paste0("PC", seq_len(q))
    
    # Add training labels
    train_scores$mineral <- droplevels(
      class_metadata$mineral[train_idx]
    )
    
    # Fit LDA
    lda_model <- MASS::lda(
      mineral ~ .,
      data = train_scores,
      prior = rep(
        1 / nlevels(train_scores$mineral),
        nlevels(train_scores$mineral)
      )
    )
    
    # Predict held-out specimen group
    prediction <- predict(
      lda_model,
      newdata = test_scores
    )
    
    # Store results
    results[[i]] <- tibble(
      group_id = class_metadata$group_id[i],
      actual = as.character(
        class_metadata$mineral[i]
      ),
      predicted = as.character(
        prediction$class
      ),
      probability = max(prediction$posterior),
      n_components = q
    )
  }
  
  bind_rows(results)
}

#===========================================
# 03 - Perform functional classification
#===========================================
#Start with two functional principal components
classification_results <- functional_cv(q = 2)

classification_results

#Calculate whether each specimen was correctly classified
classification_results <- classification_results %>%
  mutate(correct = actual == predicted)

classification_results

#===========================================
# 04 - Calculate the confusion matrix
#===========================================
mineral_levels <- levels(class_metadata$mineral)

confusion_matrix <- table(
  Actual = factor(
    classification_results$actual,
    levels = mineral_levels
  ),
  Predicted = factor(
    classification_results$predicted,
    levels = mineral_levels
  )
)

confusion_matrix

#Visualize the confusion matrix
confusion_data <- as.data.frame(confusion_matrix)

ggplot(
  confusion_data,
  aes(x = Predicted, y = Actual, fill = Freq)
) +
  geom_tile(color = "white") +
  geom_text(aes(label = Freq), size = 5) +
  scale_fill_gradient(
    low = "white",
    high = "steelblue"
  ) +
  coord_equal() +
  labs(
    title = "Functional Mineral Classification",
    subtitle = "Leave-one-specimen-group-out validation",
    x = "Predicted mineral",
    y = "Actual mineral",
    fill = "Specimens"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

#===========================================
# 05 - Calculate classification performance
#===========================================
accuracy <- mean(classification_results$correct)

accuracy

#Calculate mineral-specific precision, recall and F1-score
performance_metrics <- tibble(
  mineral = rownames(confusion_matrix),
  TP = diag(confusion_matrix),
  actual_total = rowSums(confusion_matrix),
  predicted_total = colSums(confusion_matrix)
) %>%
  mutate(
    precision = if_else(
      predicted_total > 0,
      TP / predicted_total,
      NA_real_
    ),
    recall = TP / actual_total,
    F1 = 2 * TP / (actual_total + predicted_total)
  )

performance_metrics

#Calculate balanced accuracy and macro F1-score
overall_performance <- tibble(
  accuracy = accuracy,
  balanced_accuracy = mean(
    performance_metrics$recall
  ),
  macro_F1 = mean(
    performance_metrics$F1
  )
)

overall_performance

#===========================================
# 06 - Compare different numbers of functional principal components
#===========================================
#Given the small sample size, we will restrict the comparison to one through four components
component_results <- map_dfr(
  1:4,
  functional_cv
)

component_performance <- component_results %>%
  group_by(n_components) %>%
  summarise(
    accuracy = mean(actual == predicted),
    n_correct = sum(actual == predicted),
    n_specimens = n(),
    .groups = "drop"
  )

component_performance

#Plot classification accuracy against the number of functional principal components
ggplot(
  component_performance,
  aes(n_components, accuracy)
) +
  geom_line(color = "steelblue") +
  geom_point(size = 3) +
  geom_hline(
    yintercept = 0.25,
    linetype = "dashed",
    color = "red"
  ) +
  scale_x_continuous(breaks = 1:4) +
  scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  labs(
    title = "Effect of Functional PCA Dimension",
    subtitle = "Specimen-group cross-validation",
    x = "Number of functional principal components",
    y = "Classification accuracy"
  ) +
  theme_minimal()
#===========================================
# 07 - Visualize correctly and incorrectly classified specimens
#===========================================
class_fd <- fd(
  coef = class_coefs,
  basisobj = bspline_basis
)

class_fpca <- pca.fd(
  fdobj = class_fd,
  nharm = 2,
  centerfns = TRUE
)

classification_plot_data <- bind_cols(
  class_metadata,
  as_tibble(
    class_fpca$scores,
    .name_repair = "minimal"
  ) %>%
    setNames(c("PC1", "PC2"))
) %>%
  left_join(
    classification_results %>%
      select(group_id, predicted, correct),
    by = "group_id"
  )

#Plot
ggplot(
  classification_plot_data,
  aes(
    PC1,
    PC2,
    color = mineral,
    shape = correct
  )
) +
  geom_point(size = 4) +
  geom_text(
    aes(label = group_id),
    vjust = -1,
    size = 3,
    show.legend = FALSE
  ) +
  scale_shape_manual(
    values = c("TRUE" = 16, "FALSE" = 4),
    labels = c(
      "TRUE" = "Correct",
      "FALSE" = "Incorrect"
    )
  ) +
  labs(
    title = "Functional Mineral Identification",
    subtitle = "Cross-validated classification outcomes",
    x = "Functional PC1",
    y = "Functional PC2",
    color = "Actual mineral",
    shape = "Classification"
  ) +
  theme_minimal()