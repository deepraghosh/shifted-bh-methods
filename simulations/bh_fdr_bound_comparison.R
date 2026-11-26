#### Independence Matrix #### ----------
## Independence
independence_cor <- function(d) {
  diag(d)
}

## Equicorrelated matrix #### ----------
equicorrelated_cor <- function(d, rho) {
  
  if (rho <= -1 / (d - 1) || rho >= 1) {
    stop("rho must satisfy -1/(d-1) < rho < 1.")
  }
  
  (1 - rho) * diag(d) + rho * matrix(1, d, d)
}

### Autoregressive 1 matrix #### -------------
ar1_cor <- function(m, rho) {
  index <- seq_len(m)
  rho^abs(outer(index, index, "-"))
}

### Suggested Settings ####--------------------------
Sigma_ar_weak     <- ar1_cor(m = 500, rho = 0.10)
Sigma_ar_moderate <- ar1_cor(m = 500, rho = 0.35)
Sigma_ar_stronger <- ar1_cor(m = 500, rho = 0.50)

#### Block Equicorrelated matrix #### -------------------
block_cor <- function(m, block_size, rho) {
  group <- ceiling(seq_len(m) / block_size)
  
  Sigma <- ifelse(
    outer(group, group, "=="),
    rho,
    0
  )
  
  diag(Sigma) <- 1
  Sigma
}

#### Suggested Settings #### ------------
Sigma_block_weak <- block_cor(
  m = 500,
  block_size = 5,
  rho = 0.20
)

Sigma_block_moderate <- block_cor(
  m = 500,
  block_size = 10,
  rho = 0.40
)

#### Sparsely Dependent Matrix #### --------------------
sparse_cor <- function(m, expected_degree = 5,
                       strength = 0.4, seed = 123) {
  set.seed(seed)
  
  edge_probability <- expected_degree / (m - 1)
  
  A <- matrix(0, m, m)
  A[upper.tri(A)] <- rbinom(
    sum(upper.tri(A)),
    size = 1,
    prob = edge_probability
  )
  
  A <- A + t(A)
  
  lambda_max <- max(abs(
    eigen(A, symmetric = TRUE, only.values = TRUE)$values
  ))
  
  if (lambda_max == 0) {
    return(diag(m))
  }
  
  # Positive definite when strength is below 1
  Sigma <- diag(m) + strength * A / lambda_max
  Sigma
}

#### Suggested Settings #### ------------------
Sigma_sparse_weak <- sparse_cor(
  m = 500,
  expected_degree = 3,
  strength = 0.25
)

Sigma_sparse_moderate <- sparse_cor(
  m = 500,
  expected_degree = 10,
  strength = 0.50
)

m <- 500

Sigma_grid <- list(
  independence = diag(m),
  
  AR1_010 = ar1_cor(m, 0.10),
  AR1_025 = ar1_cor(m, 0.25),
  AR1_040 = ar1_cor(m, 0.40),
  
  block5_020  = block_cor(m, 5, 0.20),
  block10_020 = block_cor(m, 10, 0.20),
  block10_040 = block_cor(m, 10, 0.40),
  block20_040 = block_cor(m, 20, 0.40),
  
  sparse3_025 = sparse_cor(m, 3, 0.25),
  sparse5_040 = sparse_cor(m, 5, 0.40),
  sparse10_050 = sparse_cor(m, 10, 0.50),
  sparse10_050 = sparse_cor(m, 10, 0.90)
)

#### Bound functions #### -------------
## ------------------------------------------------------------
## G_tau and its inverse
## ------------------------------------------------------------

G_tau <- function(u, tau) {
  stopifnot(all(tau > 0), all(tau <= 1))
  stopifnot(all(u >= 0), all(u <= 1))
  
  q <- qchisq(u, df = 1, lower.tail = FALSE)
  
  pchisq(tau * q, df = 1, lower.tail = FALSE)
}


G_tau_inverse <- function(v, tau) {
  stopifnot(all(tau > 0), all(tau <= 1))
  stopifnot(all(v >= 0), all(v <= 1))
  
  q <- qchisq(v, df = 1, lower.tail = FALSE)
  
  pchisq(q / tau, df = 1, lower.tail = FALSE)
}

## ------------------------------------------------------------
## New bound, given tau directly
## ------------------------------------------------------------

proposed_bound_tau <- function(tau, alpha = 0.05,
                               return_terms = FALSE) {
  d <- length(tau)
  
  if (any(!is.finite(tau)) ||
      any(tau <= 0) ||
      any(tau > 1 + 1e-8)) {
    stop("All tau values must belong to (0,1].")
  }
  
  # Correct minor floating-point errors
  tau <- pmin(tau, 1)
  
  # Upper-tail alpha quantile
  q_alpha <- qchisq(alpha, df = 1, lower.tail = FALSE)
  
  # log{G_tau^{-1}(alpha)}
  log_inverse <- pchisq(q_alpha / tau, df = 1, lower.tail = FALSE, log.p = TRUE)
  
  # log{G_tau^{-1}(alpha) / d}
  log_scaled_probability <- log_inverse - log(d)
  
  # Upper-tail quantile corresponding to the scaled probability
  q_scaled <- qchisq(log_scaled_probability, df = 1, lower.tail = FALSE, log.p = TRUE)
  
  # G_tau{G_tau^{-1}(alpha) / d}
  terms <- pchisq(tau * q_scaled, df = 1, lower.tail = FALSE)
  
  if (return_terms) {
    return(data.frame(
      index = seq_len(d),
      tau = tau,
      R_squared = 1 - tau,
      bound_term = terms
    ))
  }
  
  sum(terms)
}

#### Computing tau_i from correlation matrix #### -----------
## ------------------------------------------------------------
## Extract tau_i = 1 - R_i^2 from a correlation matrix
## ------------------------------------------------------------

tau_from_correlation <- function(Sigma, tolerance = 1e-8) {
  Sigma <- as.matrix(Sigma)
  d <- nrow(Sigma)
  
  if (ncol(Sigma) != d) {
    stop("Sigma must be square.")
  }
  
  if (max(abs(Sigma - t(Sigma))) > tolerance) {
    stop("Sigma must be symmetric.")
  }
  
  if (max(abs(diag(Sigma) - 1)) > tolerance) {
    stop("Sigma must have a unit diagonal.")
  }
  
  eigenvalues <- eigen(
    Sigma,
    symmetric = TRUE,
    only.values = TRUE
  )$values
  
  if (min(eigenvalues) <= tolerance) {
    stop("Sigma must be positive definite.")
  }
  
  # Precision matrix
  Omega <- chol2inv(chol(Sigma))
  
  # Conditional variance of variable i given all other variables
  tau <- 1 / diag(Omega)
  
  # Correct small numerical deviations
  pmin(pmax(tau, .Machine$double.eps), 1)
}

#### Full proposed bound #### -----------
proposed_bound <- function(Sigma, alpha = 0.05,
                           return_terms = FALSE) {
  tau <- tau_from_correlation(Sigma)
  
  proposed_bound_tau(
    tau = tau,
    alpha = alpha,
    return_terms = return_terms
  )
}

#### BY bound #### ---------
by_bound <- function(d, alpha = 0.05, cap_at_one = FALSE) {
  value <- alpha * sum(1 / seq_len(d))
  
  if (cap_at_one) {
    value <- min(1, value)
  }
  
  value
}

alpha <- 0.05
dimension_grid <- c(50, 100, 250, 500)

results <- do.call(
  rbind,
  lapply(dimension_grid, function(d) {
    
    matrices <- list(
      Independence = independence_cor(d),
      
      Equi_rho_001 = equicorrelated_cor(d, rho = 0.01),
      Equi_rho_005 = equicorrelated_cor(d, rho = 0.05),
      Equi_rho_010 = equicorrelated_cor(d, rho = 0.10),
      Equi_rho_020 = equicorrelated_cor(d, rho = 0.20),
      
      AR1_rho_010 = ar1_cor(d, 0.10),
      AR1_rho_025 = ar1_cor(d, 0.25),
      AR1_rho_040 = ar1_cor(d, 0.40),
      AR1_rho_050 = ar1_cor(d, 0.50),
      
      Block5_rho_020  = block_cor(d, 5, 0.20),
      Block10_rho_020 = block_cor(d, 10, 0.20),
      Block10_rho_040 = block_cor(d, 10, 0.40),
      Block20_rho_040 = block_cor(d, 20, 0.40)
      
    #   Sparse3_strength_025 = sparse_cor(
    #     d,
    #     expected_degree = 3,
    #     strength = 0.25,
    #     seed = 123
    #   ),
    #   
    #   Sparse5_strength_040 = sparse_cor(
    #     d,
    #     expected_degree = 5,
    #     strength = 0.40,
    #     seed = 123
    #   ),
    #   
    #   Sparse10_strength_050 = sparse_cor(
    #     d,
    #     expected_degree = 10,
    #     strength = 0.50,
    #     seed = 123
    #   ),
    #   
    #   Sparse20_strength_090 = sparse_cor(
    #     d,
    #     expected_degree = 20,
    #     strength = 0.90,
    #     seed = 123
    #   )
    )

    do.call(
      rbind,
      lapply(names(matrices), function(matrix_name) {
        Sigma <- matrices[[matrix_name]]
        tau <- tau_from_correlation(Sigma)
        
        new_bound <- proposed_bound_tau(tau, alpha)
        BY_bound <- by_bound(d, alpha)
        
        off_diagonal <- Sigma[row(Sigma) != col(Sigma)]
        
        data.frame(
          dimension = d,
          structure = matrix_name,
          
          proposed_bound = new_bound,
          BY_bound = BY_bound,
          
          difference = BY_bound - new_bound,
          ratio_BY_to_proposed = BY_bound / new_bound,
          
          percent_reduction =
            100 * (BY_bound - new_bound) / BY_bound,
          
          minimum_tau = min(tau),
          mean_tau = mean(tau),
          maximum_R_squared = max(1 - tau),
          
          maximum_absolute_correlation =
            max(abs(off_diagonal)),
          
          mean_absolute_correlation =
            mean(abs(off_diagonal))
        )
      })
    )
  })
)

rownames(results) <- NULL

print(
  results,
  digits = 4
)

results$proposed_is_sharper <-
  results$proposed_bound < results$BY_bound

subset(
  results,
  proposed_is_sharper,
  select = c(
    dimension,
    structure,
    proposed_bound,
    BY_bound,
    ratio_BY_to_proposed,
    percent_reduction
  )
)

#### Visualizing the comparison #### -----------------
library(ggplot2)

# plot_results <- rbind(
#   data.frame(
#     dimension = results$dimension,
#     structure = results$structure,
#     bound = "Proposed",
#     value = results$proposed_bound
#   ),
#   data.frame(
#     dimension = results$dimension,
#     structure = results$structure,
#     bound = "Benjamini-Yekutieli",
#     value = results$BY_bound
#   )
# )
# 
# ggplot(
#   plot_results,
#   aes(
#     x = factor(dimension),
#     y = value,
#     color = bound,
#     group = bound
#   )
# ) +
#   geom_point(size = 2) +
#   geom_line(linewidth = 0.7) +
#   facet_wrap(
#     ~ structure,
#     scales = "free_y",
#     ncol = 3
#   ) +
#   scale_color_manual(
#     values = c(
#       "Proposed" = "#0072B2",
#       "Benjamini-Yekutieli" = "#D55E00"
#     )
#   ) +
#   labs(
#     x = "Number of tests",
#     y = "Upper bound",
#     color = NULL
#   ) +
#   theme_bw() +
#   theme(
#     legend.position = "top",
#     strip.text = element_text(size = 8),
#     axis.text.x = element_text(angle = 45, hjust = 1)
#   )

## Convert results to long format
plot_results <- rbind(
  data.frame(
    dimension = results$dimension,
    structure = results$structure,
    bound = "Correlation-dependent",
    value = results$proposed_bound
  ),
  data.frame(
    dimension = results$dimension,
    structure = results$structure,
    bound = "Benjamini-Yekutieli",
    value = results$BY_bound
  )
)

## Consistent plotting function
make_bound_plot <- function(data, pattern, title,
                            number_columns = 2) {
  
  family_data <- data[
    grepl(pattern, data$structure),
  ]
  
  dimension_levels <- sort(unique(family_data$dimension))
  
  ggplot(
    family_data,
    aes(
      x = factor(
        dimension,
        levels = dimension_levels
      ),
      y = value,
      color = bound,
      shape = bound,
      linetype = bound,
      group = bound
    )
  ) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2.5) +
    facet_wrap(
      ~ structure,
      ncol = number_columns
    ) +
    scale_color_manual(
      values = c(
        "Correlation-dependent" = "#0072B2",
        "Benjamini-Yekutieli" = "#D55E00"
      )
    ) +
    scale_shape_manual(
      values = c(
        "Correlation-dependent" = 16,
        "Benjamini-Yekutieli" = 17
      )
    ) +
    scale_linetype_manual(
      values = c(
        "Correlation-dependent" = "solid",
        "Benjamini-Yekutieli" = "dashed"
      )
    ) +
    labs(
      title = title,
      x = "Number of tests",
      y = "Upper bound",
      color = NULL,
      shape = NULL,
      linetype = NULL
    ) +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "top",
      plot.title = element_text(
        face = "bold",
        hjust = 0.5
      ),
      plot.subtitle = element_text(hjust = 0.5),
      strip.text = element_text(face = "bold"),
      panel.grid.minor = element_blank()
    )
}

#### plot for AR1 #### ------
plot_AR <- make_bound_plot(
  data = plot_results,
  pattern = "^AR1_",
  title = "Comparison under AR(1) dependence",
  number_columns = 2
)

print(plot_AR)

#### plot for Block dependence #### ------
plot_block <- make_bound_plot(
  data = plot_results,
  pattern = "^Block",
  title = "Comparison under block dependence",
  number_columns = 2
)

print(plot_block)
# 
# plot_sparse <- make_bound_plot(
#   data = plot_results,
#   pattern = "^Sparse",
#   title = "Comparison under sparse dependence",
#   number_columns = 2
# )
# print(plot_sparse)
#### plot for Equi #### ------
plot_Equi <- make_bound_plot(
  data = plot_results,
  pattern = "^Equi_",
  title = "Comparison under Equicorrelated dependence",
  number_columns = 2
)

print(plot_Equi)
