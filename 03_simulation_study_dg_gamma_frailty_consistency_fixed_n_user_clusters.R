############################################################
## Monte Carlo simulation study
## Flexible Gompertz shared Gamma frailty model
## J=17 clusters - unbalanced clusters
## Outcomes:
## - Parameter estimates
## - Derived alpha by group: alpha(z = 0), alpha(z = 1)
## - Marginal cure fractions by group
## - Bias, relative bias, RMSE, coverage probability,
##   mean SE, empirical SD, and mean 95% CI width
##
## Parallel processing with 20 cores
############################################################

rm(list = ls())

############################################################
## 1. Packages, functions, and settings
############################################################

required_packages <- c(
  "parallel",
  "dplyr",
  "tidyr",
  "tibble",
  "ggplot2"
)

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(paste0("Package '", pkg, "' is required but is not installed."))
  }
}

Sys.setenv(
  OMP_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1"
)

## Locate functions file
candidate_function_files <- c(
  "01_dg_gamma_frailty_functions.R"
)

functions_file <- candidate_function_files[file.exists(candidate_function_files)][1]

if (is.na(functions_file)) {
  stop("Could not find 01_dg_gamma_frailty_functions.R in the working directory.")
}

functions_file <- normalizePath(functions_file)

source(functions_file)

############################################################
## 2. Output folder
############################################################

out_dir <- "outputs_mc_dg_gamma_frailty"

if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

############################################################
## 3. Monte Carlo design
############################################################

R_mc <- 1000
n_cores <- 30
base_seed <- 20260516

## Fixed total sample size and user-specified cluster proportions
## ------------------------------------------------------------------
## Set the total sample size here. For the colorectal cancer application,
## the full sample size is approximately 26,000 patients.
n_total_values <- c(2000,4000,6000)


## Set the cluster proportions here. The number of clusters is determined
## by the length of this vector. For example, the vector below corresponds
## to 17 diagnosis regions and approximates the observed cluster-size
## distribution in the colorectal cancer application.
cluster_proportions_user <- c(
  4.78, 3.11, 0.59, 1.41, 2.38, 28.86, 3.46, 3.95, 5.09,
  3.69, 1.71, 9.25, 10.10, 5.93, 7.01, 3.65, 5.02
) / 100

cluster_proportions_user <- cluster_proportions_user / sum(cluster_proportions_user)
n_cluster_user <- length(cluster_proportions_user)

## Frailty variance values considered in the simulation
theta_values <- c(0.02,0.25, 0.5,0.75,1)


## Treatment-group allocation probability
## group1_prob = P(z = 1). For the colorectal cancer application,
## z = 1 corresponds to chemotherapy or radiotherapy, but not both.
group1_prob <- 0.744

## These options are kept for compatibility with the simulator.
## With user-specified cluster_proportions_user, cluster sizes are fixed
## by the specified proportions and are not randomly generated.
use_unbalanced_clusters <- TRUE
min_cluster_size <- 1
cluster_size_imbalance_shape <- 1

## Data-generating parameters
## The third coefficient is set to 0 so that age_c is generated
## but does not affect the data-generating model.
## The fitted model below uses only z.
dgp_alpha_par <- c(-0.171, -0.153, 0.000)
dgp_beta_par  <- c(-1.72,  0.335, 0.000)

censoring_max <- 22
conf_level <- 0.95
zcrit <- stats::qnorm(1 - (1 - conf_level) / 2)

alpha_formula_fit <- ~ z
beta_formula_fit  <- ~ z

scenario_grid <- expand.grid(
  n_total = n_total_values,
  theta_true = theta_values,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
) |>
  dplyr::arrange(theta_true, n_total) |>
  dplyr::mutate(
    scenario_id = sprintf("S%03d", dplyr::row_number()),
    n_cluster = n_cluster_user,
    cluster_size = n_total / n_cluster
  ) |>
  dplyr::select(
    scenario_id,
    n_cluster,
    cluster_size,
    n_total,
    theta_true
  )

write.csv(
  scenario_grid,
  file = file.path(out_dir, "simulation_scenarios.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    cluster = seq_len(n_cluster_user),
    cluster_proportion = cluster_proportions_user
  ),
  file = file.path(out_dir, "user_cluster_proportions.csv"),
  row.names = FALSE
)

############################################################
## 4. Local simulator
##    This is compatible with the model functions used above.
############################################################

generate_cluster_sizes_mc <- function(n_cluster,
                                      mean_cluster_size = NULL,
                                      n_total = NULL,
                                      unbalanced_clusters = FALSE,
                                      min_cluster_size = 5,
                                      imbalance_shape = 1,
                                      cluster_proportions = NULL) {

  if (is.null(n_total)) {
    if (is.null(mean_cluster_size)) {
      stop("Either n_total or mean_cluster_size must be provided.")
    }
    n_total <- as.integer(round(n_cluster * mean_cluster_size))
  } else {
    n_total <- as.integer(round(n_total))
  }

  if (!is.finite(n_total) || n_total <= 0) {
    stop("n_total must be a positive finite integer.")
  }

  ## Fixed user-specified cluster proportions.
  ## The largest-remainder rule is used so that integer cluster sizes
  ## preserve the total sample size exactly.
  if (!is.null(cluster_proportions)) {

    if (length(cluster_proportions) != n_cluster) {
      stop("Length of cluster_proportions must be equal to n_cluster.")
    }

    if (any(!is.finite(cluster_proportions)) || any(cluster_proportions < 0)) {
      stop("cluster_proportions must contain non-negative finite values.")
    }

    if (sum(cluster_proportions) <= 0) {
      stop("cluster_proportions must have positive sum.")
    }

    if (n_total < n_cluster) {
      stop("n_total must be at least as large as n_cluster to allocate at least one individual per cluster.")
    }

    prop <- cluster_proportions / sum(cluster_proportions)
    expected_size <- n_total * prop

    cluster_sizes <- floor(expected_size)
    remainder <- n_total - sum(cluster_sizes)

    if (remainder > 0) {
      add_idx <- order(expected_size - cluster_sizes, decreasing = TRUE)[seq_len(remainder)]
      cluster_sizes[add_idx] <- cluster_sizes[add_idx] + 1L
    }

    ## Guarantee at least one individual per cluster when n_total >= n_cluster.
    ## This step is mostly protective for very small sample-size scenarios.
    if (any(cluster_sizes == 0)) {
      zero_idx <- which(cluster_sizes == 0)
      for (idx in zero_idx) {
        donor_idx <- which.max(cluster_sizes)
        if (cluster_sizes[donor_idx] <= 1) {
          stop("Total sample size is too small to allocate at least one individual to each cluster.")
        }
        cluster_sizes[idx] <- 1L
        cluster_sizes[donor_idx] <- cluster_sizes[donor_idx] - 1L
      }
    }

    if (sum(cluster_sizes) != n_total) {
      stop("Internal error: generated cluster sizes do not sum to n_total.")
    }

    return(as.integer(cluster_sizes))
  }

  ## Balanced clusters. If n_total is not divisible by n_cluster, the remainder
  ## is allocated using the largest-remainder rule with equal proportions.
  if (!isTRUE(unbalanced_clusters)) {
    prop <- rep(1 / n_cluster, n_cluster)
    expected_size <- n_total * prop
    cluster_sizes <- floor(expected_size)
    remainder <- n_total - sum(cluster_sizes)
    if (remainder > 0) {
      cluster_sizes[seq_len(remainder)] <- cluster_sizes[seq_len(remainder)] + 1L
    }
    return(as.integer(cluster_sizes))
  }

  ## Randomly unbalanced clusters, used only when cluster_proportions is NULL.
  if (n_total < n_cluster * min_cluster_size) {
    stop("n_total must be at least n_cluster * min_cluster_size.")
  }

  base_size <- rep(as.integer(min_cluster_size), n_cluster)
  remaining <- n_total - sum(base_size)

  if (remaining == 0) {
    return(base_size)
  }

  weights <- stats::rgamma(n_cluster, shape = imbalance_shape, rate = 1)
  extra_size <- as.vector(stats::rmultinom(1, size = remaining, prob = weights / sum(weights)))

  base_size + extra_size
}

simulate_dg_frailty_data_mc <- function(n_cluster,
                                        cluster_size = NULL,
                                        n_total = NULL,
                                        theta,
                                        alpha_par,
                                        beta_par,
                                        censoring_max = 20,
                                        seed = 123,
                                        unbalanced_clusters = FALSE,
                                        min_cluster_size = 5,
                                        cluster_size_imbalance_shape = 1,
                                        group1_prob = 0.50,
                                        cluster_proportions = NULL) {
  
  set.seed(seed)
  
  cluster_sizes <- generate_cluster_sizes_mc(
    n_cluster = n_cluster,
    mean_cluster_size = cluster_size,
    n_total = n_total,
    unbalanced_clusters = unbalanced_clusters,
    min_cluster_size = min_cluster_size,
    imbalance_shape = cluster_size_imbalance_shape,
    cluster_proportions = cluster_proportions
  )
  
  cluster <- rep(seq_len(n_cluster), times = cluster_sizes)
  n <- length(cluster)
  
  z <- stats::rbinom(n, size = 1, prob = group1_prob)
  age_c <- stats::rnorm(n, mean = 0, sd = 1)
  
  if (length(alpha_par) == 2) {
    X_alpha <- stats::model.matrix(~ z)
  } else if (length(alpha_par) == 3) {
    X_alpha <- stats::model.matrix(~ z + age_c)
  } else {
    stop("alpha_par must have length 2 or 3.")
  }
  
  if (length(beta_par) == 2) {
    X_beta <- stats::model.matrix(~ z)
  } else if (length(beta_par) == 3) {
    X_beta <- stats::model.matrix(~ z + age_c)
  } else {
    stop("beta_par must have length 2 or 3.")
  }
  
  alpha <- as.numeric(X_alpha %*% alpha_par)
  lambda <- exp(as.numeric(X_beta %*% beta_par))
  
  u_cluster <- stats::rgamma(
    n_cluster,
    shape = 1 / theta,
    rate = 1 / theta
  )
  
  u <- u_cluster[cluster]
  
  H_inf <- gompertz_Hinf(
    alpha = alpha,
    lambda = lambda
  )
  
  e <- stats::rexp(n)
  
  event_possible <- e < u * H_inf
  
  T_event <- rep(Inf, n)
  idx_event <- which(event_possible)
  
  idx_zero <- idx_event[abs(alpha[idx_event]) < 1e-8]
  idx_nonzero <- setdiff(idx_event, idx_zero)
  
  T_event[idx_zero] <- e[idx_zero] / (u[idx_zero] * lambda[idx_zero])
  
  T_event[idx_nonzero] <-
    log1p(
      alpha[idx_nonzero] *
        e[idx_nonzero] /
        (u[idx_nonzero] * lambda[idx_nonzero])
    ) / alpha[idx_nonzero]
  
  C <- stats::runif(n, min = 1, max = censoring_max)
  
  time <- pmin(T_event, C)
  status <- as.integer(T_event <= C)
  
  data.frame(
    id = seq_len(n),
    cluster = cluster,
    z = z,
    age_c = age_c,
    time = time,
    status = status,
    true_alpha = alpha,
    true_lambda = lambda,
    true_u = u,
    cluster_size_true = cluster_sizes[cluster]
  )
}

############################################################
## 5. True values for each scenario
############################################################

true_cure_fraction <- function(alpha, beta_eta, theta) {
  
  lambda <- exp(beta_eta)
  
  if (alpha < 0) {
    H_inf <- -lambda / alpha
    cure <- (1 + theta * H_inf)^(-1 / theta)
  } else {
    cure <- 0
  }
  
  cure
}

true_values_for_scenario <- function(theta,
                                     alpha_par,
                                     beta_par) {
  
  alpha_0 <- alpha_par[1]
  alpha_z <- alpha_par[2]
  beta_0 <- beta_par[1]
  beta_z <- beta_par[2]
  
  alpha_z0 <- alpha_0
  alpha_z1 <- alpha_0 + alpha_z
  
  beta_eta_z0 <- beta_0
  beta_eta_z1 <- beta_0 + beta_z
  
  cure_z0 <- true_cure_fraction(
    alpha = alpha_z0,
    beta_eta = beta_eta_z0,
    theta = theta
  )
  
  cure_z1 <- true_cure_fraction(
    alpha = alpha_z1,
    beta_eta = beta_eta_z1,
    theta = theta
  )
  
  data.frame(
    estimand = c(
      "alpha_0",
      "alpha_z",
      "beta_0",
      "beta_z",
      "log_theta",
      "theta",
      "alpha_level_z0",
      "alpha_level_z1",
      "cure_z0",
      "cure_z1"
    ),
    true_value = c(
      alpha_0,
      alpha_z,
      beta_0,
      beta_z,
      log(theta),
      theta,
      alpha_z0,
      alpha_z1,
      cure_z0,
      cure_z1
    ),
    stringsAsFactors = FALSE
  )
}

############################################################
## 6. Delta method helpers for derived quantities
############################################################

numeric_gradient_mc <- function(fun, par, rel_step = 1e-5) {
  
  grad <- rep(NA_real_, length(par))
  names(grad) <- names(par)
  
  for (k in seq_along(par)) {
    
    h <- rel_step * (abs(par[k]) + 1)
    
    par_plus <- par
    par_minus <- par
    
    par_plus[k] <- par_plus[k] + h
    par_minus[k] <- par_minus[k] - h
    
    f_plus <- tryCatch(fun(par_plus), error = function(e) NA_real_)
    f_minus <- tryCatch(fun(par_minus), error = function(e) NA_real_)
    
    if (is.finite(f_plus) && is.finite(f_minus)) {
      grad[k] <- (f_plus - f_minus) / (2 * h)
    }
  }
  
  grad
}

cure_from_par_for_z <- function(par, z, eps = 1e-8) {
  
  alpha <- par["alpha:(Intercept)"] + par["alpha:z"] * z
  beta_eta <- par["beta:(Intercept)"] + par["beta:z"] * z
  lambda <- exp(beta_eta)
  theta <- exp(par["log_theta"])
  
  H_inf <- ifelse(
    alpha < -eps,
    -lambda / alpha,
    Inf
  )
  
  cure <- ifelse(
    is.finite(H_inf),
    (1 + theta * H_inf)^(-1 / theta),
    0
  )
  
  as.numeric(cure)
}

delta_cure_for_z <- function(fit, z, conf_level = 0.95) {
  
  par <- fit$par
  vcov_mat <- fit$vcov
  estimate <- cure_from_par_for_z(par, z = z, eps = fit$eps)
  
  if (is.null(vcov_mat) || any(!is.finite(vcov_mat))) {
    return(data.frame(
      estimate = estimate,
      SE = NA_real_,
      CI_lower = NA_real_,
      CI_upper = NA_real_
    ))
  }
  
  fun <- function(p) {
    cure_from_par_for_z(p, z = z, eps = fit$eps)
  }
  
  grad <- numeric_gradient_mc(fun, par)
  
  if (any(!is.finite(grad))) {
    return(data.frame(
      estimate = estimate,
      SE = NA_real_,
      CI_lower = NA_real_,
      CI_upper = NA_real_
    ))
  }
  
  var_est <- as.numeric(t(grad) %*% vcov_mat %*% grad)
  
  if (!is.finite(var_est) || var_est < 0) {
    return(data.frame(
      estimate = estimate,
      SE = NA_real_,
      CI_lower = NA_real_,
      CI_upper = NA_real_
    ))
  }
  
  SE <- sqrt(var_est)
  zcrit <- stats::qnorm(1 - (1 - conf_level) / 2)
  
  CI_lower <- max(0, estimate - zcrit * SE)
  CI_upper <- min(1, estimate + zcrit * SE)
  
  data.frame(
    estimate = estimate,
    SE = SE,
    CI_lower = CI_lower,
    CI_upper = CI_upper
  )
}

delta_alpha_level <- function(fit, z, conf_level = 0.95) {
  
  par <- fit$par
  vcov_mat <- fit$vcov
  
  estimate <- as.numeric(par["alpha:(Intercept)"] + par["alpha:z"] * z)
  
  if (is.null(vcov_mat) || any(!is.finite(vcov_mat))) {
    return(data.frame(
      estimate = estimate,
      SE = NA_real_,
      CI_lower = NA_real_,
      CI_upper = NA_real_
    ))
  }
  
  grad <- rep(0, length(par))
  names(grad) <- names(par)
  grad["alpha:(Intercept)"] <- 1
  grad["alpha:z"] <- z
  
  var_est <- as.numeric(t(grad) %*% vcov_mat %*% grad)
  
  if (!is.finite(var_est) || var_est < 0) {
    return(data.frame(
      estimate = estimate,
      SE = NA_real_,
      CI_lower = NA_real_,
      CI_upper = NA_real_
    ))
  }
  
  SE <- sqrt(var_est)
  zcrit <- stats::qnorm(1 - (1 - conf_level) / 2)
  
  data.frame(
    estimate = estimate,
    SE = SE,
    CI_lower = estimate - zcrit * SE,
    CI_upper = estimate + zcrit * SE
  )
}

############################################################
## 7. Extract estimates from one fitted model
############################################################

extract_fit_estimates <- function(fit,
                                  true_tbl,
                                  conf_level = 0.95) {
  
  zcrit <- stats::qnorm(1 - (1 - conf_level) / 2)
  
  out_list <- list()
  
  add_row <- function(estimand,
                      estimand_type,
                      estimate,
                      SE,
                      CI_lower,
                      CI_upper) {
    
    data.frame(
      estimand = estimand,
      estimand_type = estimand_type,
      estimate = as.numeric(estimate),
      SE = as.numeric(SE),
      CI_lower = as.numeric(CI_lower),
      CI_upper = as.numeric(CI_upper),
      stringsAsFactors = FALSE
    )
  }
  
  par <- fit$par
  se <- fit$se
  
  direct_map <- data.frame(
    term = c(
      "alpha:(Intercept)",
      "alpha:z",
      "beta:(Intercept)",
      "beta:z",
      "log_theta"
    ),
    estimand = c(
      "alpha_0",
      "alpha_z",
      "beta_0",
      "beta_z",
      "log_theta"
    ),
    stringsAsFactors = FALSE
  )
  
  for (i in seq_len(nrow(direct_map))) {
    
    term_i <- direct_map$term[i]
    estimand_i <- direct_map$estimand[i]
    
    if (term_i %in% names(par)) {
      
      est_i <- par[term_i]
      se_i <- se[term_i]
      
      out_list[[length(out_list) + 1]] <- add_row(
        estimand = estimand_i,
        estimand_type = "model_parameter",
        estimate = est_i,
        SE = se_i,
        CI_lower = est_i - zcrit * se_i,
        CI_upper = est_i + zcrit * se_i
      )
    }
  }
  
  ## Theta on natural scale
  if ("log_theta" %in% names(par)) {
    
    logtheta_hat <- par["log_theta"]
    se_logtheta <- se["log_theta"]
    
    out_list[[length(out_list) + 1]] <- add_row(
      estimand = "theta",
      estimand_type = "derived_parameter",
      estimate = exp(logtheta_hat),
      SE = exp(logtheta_hat) * se_logtheta,
      CI_lower = exp(logtheta_hat - zcrit * se_logtheta),
      CI_upper = exp(logtheta_hat + zcrit * se_logtheta)
    )
  }
  
  ## Derived alpha by group
  alpha_z0 <- delta_alpha_level(
    fit = fit,
    z = 0,
    conf_level = conf_level
  )
  
  out_list[[length(out_list) + 1]] <- add_row(
    estimand = "alpha_level_z0",
    estimand_type = "derived_alpha",
    estimate = alpha_z0$estimate,
    SE = alpha_z0$SE,
    CI_lower = alpha_z0$CI_lower,
    CI_upper = alpha_z0$CI_upper
  )
  
  alpha_z1 <- delta_alpha_level(
    fit = fit,
    z = 1,
    conf_level = conf_level
  )
  
  out_list[[length(out_list) + 1]] <- add_row(
    estimand = "alpha_level_z1",
    estimand_type = "derived_alpha",
    estimate = alpha_z1$estimate,
    SE = alpha_z1$SE,
    CI_lower = alpha_z1$CI_lower,
    CI_upper = alpha_z1$CI_upper
  )
  
  ## Marginal cure fractions by group
  cure_z0 <- delta_cure_for_z(
    fit = fit,
    z = 0,
    conf_level = conf_level
  )
  
  out_list[[length(out_list) + 1]] <- add_row(
    estimand = "cure_z0",
    estimand_type = "marginal_cure_fraction",
    estimate = cure_z0$estimate,
    SE = cure_z0$SE,
    CI_lower = cure_z0$CI_lower,
    CI_upper = cure_z0$CI_upper
  )
  
  cure_z1 <- delta_cure_for_z(
    fit = fit,
    z = 1,
    conf_level = conf_level
  )
  
  out_list[[length(out_list) + 1]] <- add_row(
    estimand = "cure_z1",
    estimand_type = "marginal_cure_fraction",
    estimate = cure_z1$estimate,
    SE = cure_z1$SE,
    CI_lower = cure_z1$CI_lower,
    CI_upper = cure_z1$CI_upper
  )
  
  out <- dplyr::bind_rows(out_list) |>
    dplyr::left_join(true_tbl, by = "estimand") |>
    dplyr::mutate(
      error = estimate - true_value,
      squared_error = error^2,
      CI_width = CI_upper - CI_lower,
      covered = dplyr::if_else(
        is.finite(CI_lower) & is.finite(CI_upper) & is.finite(true_value),
        CI_lower <= true_value & true_value <= CI_upper,
        NA
      )
    )
  
  out
}

############################################################
## 8. One Monte Carlo replication
############################################################

run_one_mc_replication <- function(task_row) {
  
  task_row <- as.data.frame(task_row)
  
  scenario_id <- as.character(task_row$scenario_id)
  mc_id <- as.integer(task_row$mc_id)
  n_cluster <- as.integer(task_row$n_cluster)
  cluster_size <- as.numeric(task_row$cluster_size)
  n_total <- as.integer(task_row$n_total)
  theta_true <- as.numeric(task_row$theta_true)
  seed <- as.integer(task_row$seed)
  
  diagnostic_base <- data.frame(
    scenario_id = scenario_id,
    mc_id = mc_id,
    n_cluster = n_cluster,
    cluster_size = cluster_size,
    n_total = n_total,
    theta_true = theta_true,
    seed = seed,
    convergence = NA_integer_,
    converged = FALSE,
    logLik = NA_real_,
    AIC = NA_real_,
    BIC = NA_real_,
    BIC_cluster = NA_real_,
    event_rate = NA_real_,
    censoring_rate = NA_real_,
    observed_group1_prob = NA_real_,
    observed_min_cluster_size = NA_integer_,
    observed_max_cluster_size = NA_integer_,
    observed_sd_cluster_size = NA_real_,
    error_message = NA_character_,
    stringsAsFactors = FALSE
  )
  
  true_tbl <- true_values_for_scenario(
    theta = theta_true,
    alpha_par = dgp_alpha_par,
    beta_par = dgp_beta_par
  )
  
  dat <- tryCatch(
    simulate_dg_frailty_data_mc(
      n_cluster = n_cluster,
      cluster_size = cluster_size,
      n_total = n_total,
      theta = theta_true,
      alpha_par = dgp_alpha_par,
      beta_par = dgp_beta_par,
      censoring_max = censoring_max,
      seed = seed,
      unbalanced_clusters = use_unbalanced_clusters,
      min_cluster_size = min_cluster_size,
      cluster_size_imbalance_shape = cluster_size_imbalance_shape,
      group1_prob = group1_prob,
      cluster_proportions = cluster_proportions_user
    ),
    error = function(e) e
  )
  
  if (inherits(dat, "error")) {
    
    diagnostic_base$error_message <- paste0("Simulation error: ", dat$message)
    
    return(list(
      estimates = data.frame(),
      diagnostics = diagnostic_base
    ))
  }
  
  diagnostic_base$event_rate <- mean(dat$status == 1)
  diagnostic_base$censoring_rate <- mean(dat$status == 0)
  diagnostic_base$observed_group1_prob <- mean(dat$z == 1)
  cluster_size_observed <- as.integer(table(dat$cluster))
  diagnostic_base$observed_min_cluster_size <- min(cluster_size_observed)
  diagnostic_base$observed_max_cluster_size <- max(cluster_size_observed)
  diagnostic_base$observed_sd_cluster_size <- stats::sd(cluster_size_observed)
  
  fit <- tryCatch(
    fit_dg_gamma_frailty(
      data = dat,
      time = "time",
      status = "status",
      cluster = "cluster",
      alpha_formula = alpha_formula_fit,
      beta_formula = beta_formula_fit,
      control = list(maxit = 3000),
      conf_level = conf_level,
      compute_cure_if_one_factor = FALSE
    ),
    error = function(e) e
  )
  
  if (inherits(fit, "error")) {
    
    diagnostic_base$error_message <- paste0("Fitting error: ", fit$message)
    
    return(list(
      estimates = data.frame(),
      diagnostics = diagnostic_base
    ))
  }
  
  diagnostic_base$convergence <- fit$convergence
  diagnostic_base$converged <- isTRUE(fit$convergence == 0)
  diagnostic_base$logLik <- fit$logLik
  diagnostic_base$AIC <- fit$AIC
  diagnostic_base$BIC <- fit$BIC
  diagnostic_base$BIC_cluster <- fit$BIC_cluster
  
  est <- tryCatch(
    extract_fit_estimates(
      fit = fit,
      true_tbl = true_tbl,
      conf_level = conf_level
    ),
    error = function(e) e
  )
  
  if (inherits(est, "error")) {
    
    diagnostic_base$error_message <- paste0("Extraction error: ", est$message)
    
    return(list(
      estimates = data.frame(),
      diagnostics = diagnostic_base
    ))
  }
  
  est <- est |>
    dplyr::mutate(
      scenario_id = scenario_id,
      mc_id = mc_id,
      n_cluster = n_cluster,
      cluster_size = cluster_size,
      n_total = n_total,
      theta_true = theta_true,
      seed = seed,
      convergence = fit$convergence,
      converged = isTRUE(fit$convergence == 0),
      logLik = fit$logLik,
      AIC = fit$AIC,
      BIC = fit$BIC,
      BIC_cluster = fit$BIC_cluster,
      event_rate = mean(dat$status == 1),
      censoring_rate = mean(dat$status == 0),
      observed_group1_prob = mean(dat$z == 1),
      observed_min_cluster_size = min(cluster_size_observed),
      observed_max_cluster_size = max(cluster_size_observed),
      observed_sd_cluster_size = stats::sd(cluster_size_observed)
    ) |>
    dplyr::select(
      scenario_id,
      mc_id,
      n_cluster,
      cluster_size,
      n_total,
      theta_true,
      seed,
      estimand_type,
      estimand,
      true_value,
      estimate,
      SE,
      CI_lower,
      CI_upper,
      CI_width,
      covered,
      error,
      squared_error,
      convergence,
      converged,
      logLik,
      AIC,
      BIC,
      BIC_cluster,
      event_rate,
      censoring_rate,
      observed_group1_prob,
      observed_min_cluster_size,
      observed_max_cluster_size,
      observed_sd_cluster_size
    )
  
  list(
    estimates = est,
    diagnostics = diagnostic_base
  )
}

############################################################
## 9. Parallel setup
############################################################

n_available <- parallel::detectCores(logical = TRUE)

if (!is.na(n_available)) {
  n_cores <- min(n_cores, n_available)
}

cl <- parallel::makeCluster(n_cores, type = "PSOCK")

on.exit({
  try(parallel::stopCluster(cl), silent = TRUE)
}, add = TRUE)

parallel::clusterExport(
  cl,
  varlist = c("functions_file"),
  envir = environment()
)

parallel::clusterEvalQ(
  cl,
  {
    suppressPackageStartupMessages({
      library(dplyr)
      library(tidyr)
      library(tibble)
    })
    
    source(functions_file)
    NULL
  }
)

parallel::clusterExport(
  cl,
  varlist = c(
    "generate_cluster_sizes_mc",
    "simulate_dg_frailty_data_mc",
    "true_cure_fraction",
    "true_values_for_scenario",
    "numeric_gradient_mc",
    "cure_from_par_for_z",
    "delta_cure_for_z",
    "delta_alpha_level",
    "extract_fit_estimates",
    "run_one_mc_replication",
    "dgp_alpha_par",
    "dgp_beta_par",
    "censoring_max",
    "conf_level",
    "alpha_formula_fit",
    "beta_formula_fit",
    "cluster_proportions_user",
    "use_unbalanced_clusters",
    "min_cluster_size",
    "cluster_size_imbalance_shape",
    "group1_prob"
  ),
  envir = environment()
)

parallel::clusterSetRNGStream(cl, iseed = base_seed)

############################################################
## 10. Run simulation scenario by scenario
############################################################

all_estimates_list <- vector("list", nrow(scenario_grid))
all_diagnostics_list <- vector("list", nrow(scenario_grid))

for (s in seq_len(nrow(scenario_grid))) {
  
  scenario_s <- scenario_grid[s, , drop = FALSE]
  
  message(
    "Running scenario ",
    scenario_s$scenario_id,
    ": n_cluster = ", scenario_s$n_cluster,
    ", cluster_size = ", scenario_s$cluster_size,
    ", n_total = ", scenario_s$n_total,
    ", theta = ", scenario_s$theta_true
  )
  
  tasks_s <- scenario_s[rep(1, R_mc), , drop = FALSE]
  tasks_s$mc_id <- seq_len(R_mc)
  tasks_s$seed <- base_seed +
    as.integer(gsub("S", "", tasks_s$scenario_id)) * 100000 +
    tasks_s$mc_id
  
  task_list_s <- split(tasks_s, seq_len(nrow(tasks_s)))
  
  result_s <- parallel::parLapplyLB(
    cl,
    task_list_s,
    run_one_mc_replication
  )
  
  estimates_s <- dplyr::bind_rows(
    lapply(result_s, `[[`, "estimates")
  )
  
  diagnostics_s <- dplyr::bind_rows(
    lapply(result_s, `[[`, "diagnostics")
  )
  
  all_estimates_list[[s]] <- estimates_s
  all_diagnostics_list[[s]] <- diagnostics_s
  
  write.csv(
    estimates_s,
    file = file.path(
      out_dir,
      paste0("mc_estimates_", scenario_s$scenario_id, ".csv")
    ),
    row.names = FALSE
  )
  
  write.csv(
    diagnostics_s,
    file = file.path(
      out_dir,
      paste0("mc_diagnostics_", scenario_s$scenario_id, ".csv")
    ),
    row.names = FALSE
  )
}

parallel::stopCluster(cl)

############################################################
## 11. Combine all scenario-level outputs
############################################################

mc_estimates_all <- dplyr::bind_rows(all_estimates_list)
mc_diagnostics_all <- dplyr::bind_rows(all_diagnostics_list)

write.csv(
  mc_estimates_all,
  file = file.path(out_dir, "mc_estimates_all_scenarios.csv"),
  row.names = FALSE
)

write.csv(
  mc_diagnostics_all,
  file = file.path(out_dir, "mc_diagnostics_all_scenarios.csv"),
  row.names = FALSE
)

saveRDS(
  list(
    scenario_grid = scenario_grid,
    estimates = mc_estimates_all,
    diagnostics = mc_diagnostics_all
  ),
  file = file.path(out_dir, "mc_raw_results_all_scenarios.rds")
)

############################################################
## 12. Convergence summary
############################################################

convergence_summary <- mc_diagnostics_all |>
  dplyr::group_by(
    scenario_id,
    n_cluster,
    cluster_size,
    n_total,
    theta_true
  ) |>
  dplyr::summarise(
    R_mc = dplyr::n(),
    n_converged = sum(converged, na.rm = TRUE),
    convergence_rate = mean(converged, na.rm = TRUE),
    mean_event_rate = mean(event_rate, na.rm = TRUE),
    mean_censoring_rate = mean(censoring_rate, na.rm = TRUE),
    mean_observed_group1_prob = mean(observed_group1_prob, na.rm = TRUE),
    mean_observed_min_cluster_size = mean(observed_min_cluster_size, na.rm = TRUE),
    mean_observed_max_cluster_size = mean(observed_max_cluster_size, na.rm = TRUE),
    mean_observed_sd_cluster_size = mean(observed_sd_cluster_size, na.rm = TRUE),
    mean_AIC = mean(AIC, na.rm = TRUE),
    mean_BIC = mean(BIC, na.rm = TRUE),
    mean_BIC_cluster = mean(BIC_cluster, na.rm = TRUE),
    n_errors = sum(!is.na(error_message)),
    .groups = "drop"
  )

write.csv(
  convergence_summary,
  file = file.path(out_dir, "mc_convergence_summary.csv"),
  row.names = FALSE
)

############################################################
## 13. Simulation performance summaries
############################################################

mc_performance_summary <- mc_estimates_all |>
  dplyr::filter(
    converged,
    is.finite(estimate),
    is.finite(true_value)
  ) |>
  dplyr::group_by(
    scenario_id,
    n_cluster,
    cluster_size,
    n_total,
    theta_true,
    estimand_type,
    estimand
  ) |>
  dplyr::summarise(
    true_value = dplyr::first(true_value),
    R_requested = R_mc,
    n_success = dplyr::n(),
    mean_estimate = mean(estimate, na.rm = TRUE),
    median_estimate = stats::median(estimate, na.rm = TRUE),
    empirical_SD = stats::sd(estimate, na.rm = TRUE),
    mean_SE = mean(SE, na.rm = TRUE),
    bias = mean(estimate - true_value, na.rm = TRUE),
    relative_bias_percent = dplyr::if_else(
      abs(dplyr::first(true_value)) > 1e-12,
      100 * bias / dplyr::first(true_value),
      NA_real_
    ),
    relative_bias_abs_percent = dplyr::if_else(
      abs(dplyr::first(true_value)) > 1e-12,
      100 * bias / abs(dplyr::first(true_value)),
      NA_real_
    ),
    RMSE = sqrt(mean((estimate - true_value)^2, na.rm = TRUE)),
    n_CI_available = sum(is.finite(CI_lower) & is.finite(CI_upper)),
    coverage_probability = mean(covered, na.rm = TRUE),
    mean_CI_width = mean(CI_width, na.rm = TRUE),
    median_CI_width = stats::median(CI_width, na.rm = TRUE),
    mean_AIC = mean(AIC, na.rm = TRUE),
    mean_BIC = mean(BIC, na.rm = TRUE),
    mean_event_rate = mean(event_rate, na.rm = TRUE),
    mean_censoring_rate = mean(censoring_rate, na.rm = TRUE),
    .groups = "drop"
  ) |>
  dplyr::arrange(
    estimand_type,
    estimand,
    theta_true,
    n_cluster,
    cluster_size
  )

write.csv(
  mc_performance_summary,
  file = file.path(out_dir, "mc_performance_summary.csv"),
  row.names = FALSE
)

saveRDS(
  mc_performance_summary,
  file = file.path(out_dir, "mc_performance_summary.rds")
)

############################################################
## 14. Figures for selected estimands only
## alpha_0, alpha_z, beta_0, beta_z, theta, p_0, p_1
############################################################
############################################################
## Figures for selected estimands only
## alpha_0, alpha_z, beta_0, beta_z, theta, p_0, p_1
## No automatic saving
############################################################

make_figures <- TRUE

if (make_figures) {
  
  plot_estimands <- c(
    "alpha_0",
    "alpha_z",
    "beta_0",
    "beta_z",
    "theta",
    "cure_z0",
    "cure_z1"
  )
  
  estimand_math_labels <- c(
    alpha_0 = "alpha[0]",
    alpha_z = "alpha[z]",
    beta_0 = "beta[0]",
    beta_z = "beta[z]",
    theta = "theta",
    cure_z0 = "p[0]",
    cure_z1 = "p[1]"
  )
  
  ##########################################################
  ## Main plotting dataset
  ##########################################################
  
  mc_plot_summary <- mc_performance_summary |>
    dplyr::filter(
      estimand %in% plot_estimands
    ) |>
    dplyr::mutate(
      estimand = factor(
        estimand,
        levels = plot_estimands
      ),
      estimand_label = factor(
        estimand_math_labels[as.character(estimand)],
        levels = estimand_math_labels[plot_estimands]
      ),
      n_cluster = as.integer(n_cluster),
      cluster_size = as.integer(cluster_size),
      theta_true = as.numeric(theta_true),
      cluster_size_factor = factor(
        cluster_size,
        levels = sort(unique(cluster_size))
      ),
      theta_factor = factor(
        theta_true,
        levels = sort(unique(theta_true))
      )
    ) |>
    dplyr::arrange(
      n_cluster,
      cluster_size,
      theta_true,
      estimand
    )
  
  
  ##########################################################
  ## Helper function for plots
  ##########################################################
  
  plot_mc_metric <- function(data,
                             y_var,
                             y_lab,
                             hline = NULL,
                             hline_linetype = "dashed",
                             y_limits = NULL,
                             free_y = TRUE,
                             exclude_n_cluster = NULL) {
    
    data <- data |>
      dplyr::mutate(
        n_cluster = as.integer(n_cluster),
        cluster_size = as.integer(cluster_size),
        theta_true = as.numeric(theta_true)
      )
    
    ## Optional exclusion, e.g., exclude_n_cluster = 5
    if (!is.null(exclude_n_cluster)) {
      data <- data |>
        dplyr::filter(!(n_cluster %in% exclude_n_cluster))
    }
    
    ## Explicit order for J
    J_levels <- sort(unique(data$n_cluster))
    
    ## Explicit order for the estimands, with p0 and p1 last
    data <- data |>
      dplyr::filter(
        is.finite(.data[[y_var]])
      ) |>
      dplyr::mutate(
        estimand = factor(
          estimand,
          levels = plot_estimands
        ),
        estimand_label = factor(
          estimand_math_labels[as.character(estimand)],
          levels = estimand_math_labels[plot_estimands]
        ),
        n_cluster_label = factor(
          paste0("J == ", n_cluster),
          levels = paste0("J == ", J_levels)
        ),
        cluster_size_factor = factor(
          cluster_size,
          levels = sort(unique(cluster_size))
        ),
        theta_factor = factor(
          theta_true,
          levels = sort(unique(theta_true))
        )
      ) |>
      dplyr::arrange(
        n_cluster,
        cluster_size,
        theta_true,
        estimand
      )
    
    if (nrow(data) == 0) {
      stop(paste0("No finite values available for y_var = ", y_var, "."))
    }
    
    p <- ggplot2::ggplot(
      data,
      ggplot2::aes(
        x = cluster_size_factor,
        y = .data[[y_var]],
        color = theta_factor,
        group = theta_factor
      )
    ) +
      ggplot2::geom_point(size = 2.8) +
      ggplot2::geom_line(linewidth = 0.9) +
      ggplot2::facet_grid(
        rows = ggplot2::vars(estimand_label),
        cols = ggplot2::vars(n_cluster_label),
        scales = ifelse(free_y, "free_y", "fixed"),
        labeller = ggplot2::labeller(
          estimand_label = ggplot2::label_parsed,
          n_cluster_label = ggplot2::label_parsed
        )
      ) +
      ggplot2::labs(
        x = "Cluster size",
        y = y_lab,
        color = expression(theta),
        title = NULL
      ) +
      ggplot2::theme_bw(base_size = 20) +
      ggplot2::theme(
        legend.position = "bottom",
        strip.text = ggplot2::element_text(face = "bold")
      )
    
    if (!is.null(hline)) {
      
      if (length(hline_linetype) == 1) {
        hline_linetype <- rep(hline_linetype, length(hline))
      }
      
      for (i in seq_along(hline)) {
        p <- p +
          ggplot2::geom_hline(
            yintercept = hline[i],
            linetype = hline_linetype[i],
            color = "gray30"
          )
      }
    }
    
    if (!is.null(y_limits)) {
      p <- p +
        ggplot2::coord_cartesian(ylim = y_limits)
    }
    
    p
  }
  
  
  ##########################################################
  ## Mean estimates
  ##########################################################
  
  p_mean_estimate <- plot_mc_metric(
    data = mc_plot_summary,
    y_var = "mean_estimate",
    y_lab = "Mean estimate",
    hline = NULL,
    y_limits = NULL,
    free_y = TRUE,
    exclude_n_cluster=5
  )
  
  
  ##########################################################
  ## Bias
  ##########################################################
  
  p_bias <- plot_mc_metric(
    data = mc_plot_summary,
    y_var = "bias",
    y_lab = "Bias",
    hline = 0,
    y_limits = NULL,
    free_y = TRUE,
    exclude_n_cluster=5
  )
  
  
  ##########################################################
  ## Relative bias
  ##########################################################
  
  p_relative_bias <- plot_mc_metric(
    data = mc_plot_summary,
    y_var = "relative_bias_percent",
    y_lab = "Relative bias (%)",
    hline = 0,
    y_limits = NULL,
    free_y = TRUE,
    exclude_n_cluster=5
  )
  
  
  ##########################################################
  ## RMSE
  ##########################################################
  
  p_rmse <- plot_mc_metric(
    data = mc_plot_summary,
    y_var = "RMSE",
    y_lab = "RMSE",
    hline = NULL,
    y_limits = NULL,
    free_y = TRUE,
    exclude_n_cluster=5
  )
  
  
  ##########################################################
  ## Coverage probability
  ## CP95% with y-axis from 0.9 to 1
  ##########################################################
  
  p_coverage <- plot_mc_metric(
    data = mc_plot_summary,
    y_var = "coverage_probability",
    y_lab = "Coverage probability",
    hline = c(0.9364919, 0.95, 0.9635081),
    hline_linetype = c("dotted", "dashed", "dotted"),
    y_limits = c(0.9, 1),
    free_y = FALSE
  )
  
  
  ##########################################################
  ## Coverage probability excluding J = 5
  ##########################################################
  
  p_coverage_no_J5 <- plot_mc_metric(
    data = mc_plot_summary,
    y_var = "coverage_probability",
    y_lab = "Coverage probability",
    hline = c(0.9364919, 0.95, 0.9635081),
    hline_linetype = c("dotted", "dashed", "dotted"),
    y_limits = c(0.89, 0.99),
    free_y = FALSE,
    exclude_n_cluster = 5
  )
  
  
  ##########################################################
  ## Mean 95% CI width
  ##########################################################
  
  p_ci_width <- plot_mc_metric(
    data = mc_plot_summary,
    y_var = "mean_CI_width",
    y_lab = "Mean 95% CI width",
    hline = NULL,
    y_limits = NULL,
    free_y = TRUE,
    exclude_n_cluster=5
  )
  
  
  ##########################################################
  ## Print plots
  ##########################################################
  
  print(p_mean_estimate)
  print(p_bias)
  print(p_relative_bias)
  print(p_rmse)
  print(p_coverage)
  print(p_coverage_no_J5)
  print(p_ci_width)
}





ggplot2::ggsave(
  filename = file.path( "mc_coverage_selected_estimands_without_J5.pdf"),
  plot = p_coverage_no_J5,
  width = 16,
  height = 18,
  device = grDevices::pdf,
  limitsize = FALSE
)






plot_list <- list(
  mc_mean_estimate_selected_estimands = p_mean_estimate,
  mc_bias_selected_estimands = p_bias,
  mc_relative_bias_selected_estimands = p_relative_bias,
  mc_rmse_selected_estimands = p_rmse,
  #mc_coverage_selected_estimands = p_coverage,
  mc_coverage_selected_estimands_without_J5 = p_coverage_no_J5,
  mc_ci_width_selected_estimands = p_ci_width
)

for (plot_name in names(plot_list)) {
  
  ggplot2::ggsave(
    filename = file.path(paste0(plot_name, ".pdf")),
    plot = plot_list[[plot_name]],
    width = 16,
    height = 18,
    device = grDevices::pdf,
    limitsize = FALSE
  )
}



############################################################
## 15. Final objects in memory
############################################################

mc_estimates_all
mc_diagnostics_all
convergence_summary
mc_performance_summary