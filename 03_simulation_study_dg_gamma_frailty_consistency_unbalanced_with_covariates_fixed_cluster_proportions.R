############################################################
## Monte Carlo simulation study
## Defective Gompertz shared Gamma frailty model
## Multivariable simulation with fixed total sample size and
## 17 unbalanced clusters following the colorectal application
## cluster-size proportions.
##
## Covariates:
## - treatment group z
## - one continuous covariate x_cont ~ Normal(0, 1)
## - three binary covariates x_bin1, x_bin2, x_bin3 with
##   user-defined probabilities
##
## Outcomes:
## - Model-parameter estimates only:
##   alpha coefficients, beta coefficients, log(theta), theta
## - Bias, relative bias, RMSE, empirical coverage probability,
##   mean SE, empirical SD, and mean 95% CI width
##
## This version does not compute cure fractions p0 and p1.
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

## Avoid BLAS oversubscription when using parallel workers
Sys.setenv(
  OMP_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1"
)

## Locate functions file
candidate_function_files <- c(
  "01_dg_gamma_frailty_functions.R",
  file.path(getwd(), "01_dg_gamma_frailty_functions.R"),
  "/mnt/data/01_dg_gamma_frailty_functions.R"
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

out_dir <- "outputs_mc_dg_gamma_frailty_multivariable_fixed_cluster_proportions"

if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

############################################################
## 3. Monte Carlo design
############################################################

R_mc <- 1000
n_cores <- 20
base_seed <- 20260516

## Fixed number of clusters and fixed total sample sizes
n_cluster <- 17
n_total_values <- c(2000, 4000, 6000)
theta_values <- c(0.02, 0.25, 0.50, 0.75, 1.00)

## Observed cluster sizes from the colorectal cancer application
## These values are used only to define the cluster-size proportions.

cluster_proportions  <- c(
  4.78, 3.11, 0.59, 1.41, 2.38, 28.86, 3.46, 3.95, 5.09,
  3.69, 1.71, 9.25, 10.10, 5.93, 7.01, 3.65, 5.02
) / 100

if (length(cluster_proportions) != n_cluster) {
  stop("The number of cluster proportions must be equal to n_cluster.")
}

## Treatment-group allocation probability
## group1_prob = P(z = 1). For the colorectal cancer application,
## z = 1 corresponds to chemotherapy or radiotherapy, but not both.
group1_prob <- 0.744

## Additional covariates for the multivariable simulation
## x_cont is generated as Normal(0, 1).
## x_bin1, x_bin2, and x_bin3 are generated as Bernoulli variables
## with user-defined probabilities below.
binary_covariate_probs <- c(
  x_bin1 = 0.514,
  x_bin2 = 0.592
#  x_bin3 = 0.70
)

## Regression formulas used for data generation and model fitting.
## The same covariates are included in both the Gompertz shape and
## log-scale components. Users can change these formulas if needed.
alpha_formula_dgp <- ~ z + x_cont + x_bin1 + x_bin2 
beta_formula_dgp  <- ~ z + x_cont + x_bin1 + x_bin2 

alpha_formula_fit <- ~ z + x_cont + x_bin1 + x_bin2 
beta_formula_fit  <- ~ z + x_cont + x_bin1 + x_bin2 

## Data-generating parameters.
## The order must match model.matrix(alpha_formula_dgp) and
## model.matrix(beta_formula_dgp), respectively:
## (Intercept), z, x_cont, x_bin1, x_bin2, x_bin3.
## The additional covariate effects are set to zero by default.
## Change these values to assess nonzero covariate effects.
dgp_alpha_par <- c(
  "(Intercept)" =  -0.095,
  "z"           = -0.141,
  "x_cont"      =  -0.01,
  "x_bin1"      =  0.019, #sex
  "x_bin2"      =  -0.092 #clinical stage
)

dgp_beta_par <- c(
  "(Intercept)" = -2.708,
  "z"           =  0.312,
  "x_cont"      =  0.155,
  "x_bin1"      =  0.071,  #sex
  "x_bin2"      =  1.383  #clinical stage
)

censoring_max <- 22
conf_level <- 0.95
zcrit <- stats::qnorm(1 - (1 - conf_level) / 2)

scenario_grid <- expand.grid(
  n_total = n_total_values,
  theta_true = theta_values,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
) |>
  dplyr::arrange(theta_true, n_total) |>
  dplyr::mutate(
    scenario_id = sprintf("S%03d", dplyr::row_number()),
    n_cluster = n_cluster,
    mean_cluster_size = n_total / n_cluster
  ) |>
  dplyr::select(
    scenario_id,
    n_cluster,
    mean_cluster_size,
    n_total,
    theta_true
  )

write.csv(
  scenario_grid,
  file = file.path(out_dir, "simulation_scenarios.csv"),
  row.names = FALSE
)

############################################################
## 4. Local simulator
############################################################

generate_cluster_sizes_from_proportions <- function(n_total,
                                                    cluster_proportions) {
  
  if (any(cluster_proportions < 0)) {
    stop("cluster_proportions must be nonnegative.")
  }
  
  props <- cluster_proportions / sum(cluster_proportions)
  raw_sizes <- n_total * props
  sizes <- floor(raw_sizes)
  remainder <- n_total - sum(sizes)
  
  if (remainder > 0) {
    fractional_part <- raw_sizes - sizes
    add_to <- order(fractional_part, decreasing = TRUE)[seq_len(remainder)]
    sizes[add_to] <- sizes[add_to] + 1L
  }
  
  if (any(sizes < 1)) {
    stop("At least one cluster has size zero. Increase n_total or adjust cluster proportions.")
  }
  
  as.integer(sizes)
}

clean_term_name <- function(x) {
  x <- gsub("\\(Intercept\\)", "0", x)
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  x
}

term_to_estimand <- function(component, term) {
  paste0(component, "_", clean_term_name(term))
}

align_coefficients_to_design <- function(par, X, component_name = "component") {
  
  if (is.null(names(par))) {
    if (length(par) != ncol(X)) {
      stop(
        component_name,
        " parameter vector has length ", length(par),
        ", but the design matrix has ", ncol(X), " columns."
      )
    }
    names(par) <- colnames(X)
  }
  
  missing_terms <- setdiff(colnames(X), names(par))
  extra_terms <- setdiff(names(par), colnames(X))
  
  if (length(missing_terms) > 0 || length(extra_terms) > 0) {
    stop(
      "Coefficient names for ", component_name,
      " do not match the design matrix. Missing: ",
      paste(missing_terms, collapse = ", "),
      "; extra: ", paste(extra_terms, collapse = ", "), "."
    )
  }
  
  as.numeric(par[colnames(X)])
}

simulate_dg_frailty_data_mc <- function(n_total,
                                        cluster_proportions,
                                        theta,
                                        alpha_par,
                                        beta_par,
                                        alpha_formula_dgp,
                                        beta_formula_dgp,
                                        binary_covariate_probs,
                                        censoring_max = 22,
                                        seed = 123,
                                        group1_prob = 0.50) {
  
  set.seed(seed)
  
  cluster_sizes <- generate_cluster_sizes_from_proportions(
    n_total = n_total,
    cluster_proportions = cluster_proportions
  )
  
  n_cluster <- length(cluster_sizes)
  cluster <- rep(seq_len(n_cluster), times = cluster_sizes)
  n <- length(cluster)
  
  z <- stats::rbinom(n, size = 1, prob = group1_prob)
  x_cont <- stats::rnorm(n, mean = 0, sd = 1)
  
  if (is.null(names(binary_covariate_probs))) {
    names(binary_covariate_probs) <- paste0("x_bin", seq_along(binary_covariate_probs))
  }
  
  binary_covariates <- as.data.frame(
    lapply(binary_covariate_probs, function(p) {
      stats::rbinom(n, size = 1, prob = p)
    })
  )
  
  dat_cov <- data.frame(
    z = z,
    x_cont = x_cont,
    binary_covariates,
    check.names = FALSE
  )
  
  X_alpha <- stats::model.matrix(alpha_formula_dgp, data = dat_cov)
  X_beta  <- stats::model.matrix(beta_formula_dgp,  data = dat_cov)
  
  alpha_coef <- align_coefficients_to_design(
    par = alpha_par,
    X = X_alpha,
    component_name = "alpha"
  )
  
  beta_coef <- align_coefficients_to_design(
    par = beta_par,
    X = X_beta,
    component_name = "beta"
  )
  
  alpha <- as.numeric(X_alpha %*% alpha_coef)
  lambda <- exp(as.numeric(X_beta %*% beta_coef))
  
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
    dat_cov,
    time = time,
    status = status,
    true_alpha = alpha,
    true_lambda = lambda,
    true_u = u,
    cluster_size_true = cluster_sizes[cluster],
    check.names = FALSE
  )
}

############################################################
## 5. True values for each scenario
############################################################

true_values_for_scenario <- function(theta,
                                     alpha_par,
                                     beta_par,
                                     alpha_formula,
                                     beta_formula,
                                     binary_covariate_probs) {
  
  profile_data <- data.frame(
    z = 0,
    x_cont = 0,
    x_bin1 = 0,
    x_bin2 = 0,
    x_bin3 = 0,
    check.names = FALSE
  )
  
  for (nm in names(binary_covariate_probs)) {
    if (!nm %in% names(profile_data)) {
      profile_data[[nm]] <- 0
    }
  }
  
  X_alpha_ref <- stats::model.matrix(alpha_formula, data = profile_data)
  X_beta_ref  <- stats::model.matrix(beta_formula,  data = profile_data)
  
  alpha_coef <- align_coefficients_to_design(alpha_par, X_alpha_ref, "alpha")
  beta_coef  <- align_coefficients_to_design(beta_par,  X_beta_ref,  "beta")
  
  names(alpha_coef) <- colnames(X_alpha_ref)
  names(beta_coef) <- colnames(X_beta_ref)
  
  alpha_terms <- data.frame(
    estimand_type = "model_parameter",
    estimand = vapply(
      names(alpha_coef),
      function(term) term_to_estimand("alpha", term),
      character(1)
    ),
    true_value = as.numeric(alpha_coef),
    stringsAsFactors = FALSE
  )
  
  beta_terms <- data.frame(
    estimand_type = "model_parameter",
    estimand = vapply(
      names(beta_coef),
      function(term) term_to_estimand("beta", term),
      character(1)
    ),
    true_value = as.numeric(beta_coef),
    stringsAsFactors = FALSE
  )
  
  derived_terms <- data.frame(
    estimand_type = c("model_parameter", "derived_parameter"),
    estimand = c("log_theta", "theta"),
    true_value = c(log(theta), theta),
    stringsAsFactors = FALSE
  )
  
  dplyr::bind_rows(
    alpha_terms,
    beta_terms,
    derived_terms
  )
}

############################################################
## 6. Extract estimates from one fitted model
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
  
  ## Direct model parameters for alpha and beta components
  for (term_i in names(par)) {
    
    if (term_i == "log_theta") next
    
    if (grepl("^alpha:", term_i)) {
      raw_term <- sub("^alpha:", "", term_i)
      estimand_i <- term_to_estimand("alpha", raw_term)
    } else if (grepl("^beta:", term_i)) {
      raw_term <- sub("^beta:", "", term_i)
      estimand_i <- term_to_estimand("beta", raw_term)
    } else {
      next
    }
    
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
  
  ## log(theta) and theta
  if ("log_theta" %in% names(par)) {
    
    logtheta_hat <- par["log_theta"]
    se_logtheta <- se["log_theta"]
    
    out_list[[length(out_list) + 1]] <- add_row(
      estimand = "log_theta",
      estimand_type = "model_parameter",
      estimate = logtheta_hat,
      SE = se_logtheta,
      CI_lower = logtheta_hat - zcrit * se_logtheta,
      CI_upper = logtheta_hat + zcrit * se_logtheta
    )
    
    out_list[[length(out_list) + 1]] <- add_row(
      estimand = "theta",
      estimand_type = "derived_parameter",
      estimate = exp(logtheta_hat),
      SE = exp(logtheta_hat) * se_logtheta,
      CI_lower = exp(logtheta_hat - zcrit * se_logtheta),
      CI_upper = exp(logtheta_hat + zcrit * se_logtheta)
    )
  }
  
  out <- dplyr::bind_rows(out_list) |>
    dplyr::left_join(true_tbl, by = c("estimand", "estimand_type")) |>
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
## 7. One Monte Carlo replication
############################################################

run_one_mc_replication <- function(task_row) {
  
  task_row <- as.data.frame(task_row)
  
  scenario_id <- as.character(task_row$scenario_id)
  mc_id <- as.integer(task_row$mc_id)
  n_cluster <- as.integer(task_row$n_cluster)
  mean_cluster_size <- as.numeric(task_row$mean_cluster_size)
  n_total <- as.integer(task_row$n_total)
  theta_true <- as.numeric(task_row$theta_true)
  seed <- as.integer(task_row$seed)
  
  diagnostic_base <- data.frame(
    scenario_id = scenario_id,
    mc_id = mc_id,
    n_cluster = n_cluster,
    mean_cluster_size = mean_cluster_size,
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
    beta_par = dgp_beta_par,
    alpha_formula = alpha_formula_dgp,
    beta_formula = beta_formula_dgp,
    binary_covariate_probs = binary_covariate_probs
  )
  
  dat <- tryCatch(
    simulate_dg_frailty_data_mc(
      n_total = n_total,
      cluster_proportions = cluster_proportions,
      theta = theta_true,
      alpha_par = dgp_alpha_par,
      beta_par = dgp_beta_par,
      alpha_formula_dgp = alpha_formula_dgp,
      beta_formula_dgp = beta_formula_dgp,
      binary_covariate_probs = binary_covariate_probs,
      censoring_max = censoring_max,
      seed = seed,
      group1_prob = group1_prob
    ),
    error = function(e) e
  )
  
  if (inherits(dat, "error")) {
    diagnostic_base$error_message <- paste0("Simulation error: ", dat$message)
    return(list(estimates = data.frame(), diagnostics = diagnostic_base))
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
    return(list(estimates = data.frame(), diagnostics = diagnostic_base))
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
    return(list(estimates = data.frame(), diagnostics = diagnostic_base))
  }
  
  est <- est |>
    dplyr::mutate(
      scenario_id = scenario_id,
      mc_id = mc_id,
      n_cluster = n_cluster,
      mean_cluster_size = mean_cluster_size,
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
      mean_cluster_size,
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
  
  list(estimates = est, diagnostics = diagnostic_base)
}

############################################################
## 8. Parallel setup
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
    "generate_cluster_sizes_from_proportions",
    "simulate_dg_frailty_data_mc",
    "clean_term_name",
    "term_to_estimand",
    "align_coefficients_to_design",
    "true_values_for_scenario",
    "extract_fit_estimates",
    "run_one_mc_replication",
    "dgp_alpha_par",
    "dgp_beta_par",
    "alpha_formula_dgp",
    "beta_formula_dgp",
    "binary_covariate_probs",
    "cluster_proportions",
    "censoring_max",
    "conf_level",
    "alpha_formula_fit",
    "beta_formula_fit",
    "group1_prob"
  ),
  envir = environment()
)

parallel::clusterSetRNGStream(cl, iseed = base_seed)

############################################################
## 9. Run simulation scenario by scenario
############################################################

all_estimates_list <- vector("list", nrow(scenario_grid))
all_diagnostics_list <- vector("list", nrow(scenario_grid))

for (s in seq_len(nrow(scenario_grid))) {
  
  scenario_s <- scenario_grid[s, , drop = FALSE]
  
  message(
    "Running scenario ", scenario_s$scenario_id,
    ": n_cluster = ", scenario_s$n_cluster,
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
  
  estimates_s <- dplyr::bind_rows(lapply(result_s, `[[`, "estimates"))
  diagnostics_s <- dplyr::bind_rows(lapply(result_s, `[[`, "diagnostics"))
  
  all_estimates_list[[s]] <- estimates_s
  all_diagnostics_list[[s]] <- diagnostics_s
  
  write.csv(
    estimates_s,
    file = file.path(out_dir, paste0("mc_estimates_", scenario_s$scenario_id, ".csv")),
    row.names = FALSE
  )
  
  write.csv(
    diagnostics_s,
    file = file.path(out_dir, paste0("mc_diagnostics_", scenario_s$scenario_id, ".csv")),
    row.names = FALSE
  )
}

parallel::stopCluster(cl)

############################################################
## 10. Combine all scenario-level outputs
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
    diagnostics = mc_diagnostics_all,
    cluster_proportions = cluster_proportions,
    application_cluster_counts = application_cluster_counts
  ),
  file = file.path(out_dir, "mc_raw_results_all_scenarios.rds")
)

############################################################
## 11. Convergence summary
############################################################

convergence_summary <- mc_diagnostics_all |>
  dplyr::group_by(
    scenario_id,
    n_cluster,
    mean_cluster_size,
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
## 12. Simulation performance summaries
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
    mean_cluster_size,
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
    n_total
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
## 13. Figures for model parameters only
############################################################

make_figures <- TRUE

if (make_figures) {
  
  plot_estimands <- c(
    "alpha_0",
    "alpha_z",
    "alpha_x_cont",
    "alpha_x_bin1",
    "alpha_x_bin2",
    "alpha_x_bin3",
    "beta_0",
    "beta_z",
    "beta_x_cont",
    "beta_x_bin1",
    "beta_x_bin2",
    #"beta_x_bin3",
    "theta"
  )
  
  estimand_math_labels <- c(
    alpha_0 = "alpha[0]",
    alpha_z = "alpha[1]",
    alpha_x_cont = "alpha[2]",
    alpha_x_bin1 = "alpha[3]",
    alpha_x_bin2 = "alpha[4]",
  #  alpha_x_bin3 = "alpha[5]",
    beta_0 = "beta[0]",
    beta_z = "beta[1]",
    beta_x_cont = "beta[2]",
    beta_x_bin1 = "beta[3]",
    beta_x_bin2 = "beta[4]",
 #   beta_x_bin3 = "beta[b3]",
    theta = "theta"
  )
  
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
      n_total = as.integer(n_total),
      n_total_factor = factor(
        n_total,
        levels = sort(unique(n_total))
      ),
      theta_true = as.numeric(theta_true),
      theta_factor = factor(
        theta_true,
        levels = sort(unique(theta_true))
      )
    ) |>
    dplyr::arrange(
      n_total,
      theta_true,
      estimand
    )
  
  plot_mc_metric <- function(data,
                             y_var,
                             y_lab,
                             hline = NULL,
                             hline_linetype = "dashed",
                             y_limits = NULL,
                             free_y = TRUE) {
    
    data <- data |>
      dplyr::filter(
        is.finite(.data[[y_var]])
      ) |>
      dplyr::mutate(
        estimand = factor(estimand, levels = plot_estimands),
        estimand_label = factor(
          estimand_math_labels[as.character(estimand)],
          levels = estimand_math_labels[plot_estimands]
        ),
        n_total_factor = factor(
          n_total,
          levels = sort(unique(n_total))
        ),
        theta_factor = factor(
          theta_true,
          levels = sort(unique(theta_true))
        )
      )
    
    if (nrow(data) == 0) {
      stop(paste0("No finite values available for y_var = ", y_var, "."))
    }
    
    p <- ggplot2::ggplot(
      data,
      ggplot2::aes(
        x = n_total_factor,
        y = .data[[y_var]],
        color = theta_factor,
        group = theta_factor
      )
    ) +
      ggplot2::geom_point(size = 2.8) +
      ggplot2::geom_line(linewidth = 0.9) +
      ggplot2::facet_wrap(
        ~ estimand_label,
        scales = ifelse(free_y, "free_y", "fixed"),
        labeller = ggplot2::labeller(
          estimand_label = ggplot2::label_parsed
        )
      ) +
      ggplot2::labs(
        x = "Total sample size",
        y = y_lab,
        color = expression(theta),
        title = NULL
      ) +
      ggplot2::theme_bw(base_size = 18) +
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
      p <- p + ggplot2::coord_cartesian(ylim = y_limits)
    }
    
    p
  }
  
  p_mean_estimate <- plot_mc_metric(
    data = mc_plot_summary,
    y_var = "mean_estimate",
    y_lab = "Mean estimate",
    hline = NULL,
    y_limits = NULL,
    free_y = TRUE
  )
  
  p_bias <- plot_mc_metric(
    data = mc_plot_summary,
    y_var = "bias",
    y_lab = "Bias",
    hline = 0,
    y_limits = NULL,
    free_y = TRUE
  )
  
  p_rmse <- plot_mc_metric(
    data = mc_plot_summary,
    y_var = "RMSE",
    y_lab = "RMSE",
    hline = NULL,
    y_limits = NULL,
    free_y = TRUE
  )
  
  p_coverage <- plot_mc_metric(
    data = mc_plot_summary,
    y_var = "coverage_probability",
    y_lab = "Coverage probability",
    hline = c(0.9364919, 0.95, 0.9635081),
    hline_linetype = c("dotted", "dashed", "dotted"),
    y_limits = c(0.9, 1),
    free_y = FALSE
  )
  
  p_ci_width <- plot_mc_metric(
    data = mc_plot_summary,
    y_var = "mean_CI_width",
    y_lab = "Mean 95% CI width",
    hline = NULL,
    y_limits = NULL,
    free_y = TRUE
  )
  
  print(p_mean_estimate)
  print(p_bias)
  print(p_rmse)
  print(p_coverage)
  print(p_ci_width)
  
  ggplot2::ggsave(
    filename = file.path(out_dir, "mc_mean_estimate_model_parameters.pdf"),
    plot = p_mean_estimate,
    width = 14,
    height = 10,
    units = "in"
  )
  
  ggplot2::ggsave(
    filename = file.path(out_dir, "mc_bias_model_parameters.pdf"),
    plot = p_bias,
    width = 14,
    height = 10,
    units = "in"
  )
  
  ggplot2::ggsave(
    filename = file.path(out_dir, "mc_rmse_model_parameters.pdf"),
    plot = p_rmse,
    width = 14,
    height = 10,
    units = "in"
  )
  
  ggplot2::ggsave(
    filename = file.path(out_dir, "mc_coverage_model_parameters.pdf"),
    plot = p_coverage,
    width = 14,
    height = 10,
    units = "in"
  )
  
  ggplot2::ggsave(
    filename = file.path(out_dir, "mc_ci_width_model_parameters.pdf"),
    plot = p_ci_width,
    width = 14,
    height = 10,
    units = "in"
  )
}

############################################################
## End of script
############################################################
