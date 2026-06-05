############################################################
## Misspecification simulation study
## Defective Gompertz shared Gamma frailty model
##
## DGP: defective Gompertz shared frailty model with
##      alternative frailty distributions:
##      - log-normal frailty with E(U)=1 and Var(U)=theta
##      - inverse Gaussian frailty with E(U)=1 and Var(U)=theta
##
## Fitted model: defective Gompertz shared Gamma frailty model
##
## Regime scenarios:
##   1. proper/proper:     p0 = 0, p1 = 0
##   2. defective/defective: p0 > 0, p1 > 0
##   3. defective/proper: p0 > 0, p1 = 0
##
## Main estimands:
##   theta, p0, p1
##
## Design:
##   fixed total sample size, 17 unbalanced clusters with
##   user-specified cluster proportions based on the application.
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

## Locate functions file used to fit the proposed model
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

out_dir <- "outputs_misspecification_frailty_distribution"

if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

############################################################
## 3. Monte Carlo design
############################################################

## For a full simulation, use R_mc = 1000.
## For testing the script, set R_mc to a small value, such as 5 or 10.
R_mc <- 1000
n_cores <- 30
base_seed <- 20260528

## Fixed total sample size.
## Change this vector if you want to evaluate additional total sample sizes.
n_total_values <- c(2000,4000,6000)

## User-specified cluster proportions.
## The number of clusters is determined by the length of this vector.
cluster_proportions_user <- c(
  4.78, 3.11, 0.59, 1.41, 2.38, 28.86, 3.46, 3.95, 5.09,
  3.69, 1.71, 9.25, 10.10, 5.93, 7.01, 3.65, 5.02
) / 100

cluster_proportions_user <- cluster_proportions_user / sum(cluster_proportions_user)
n_cluster_user <- length(cluster_proportions_user)

## Frailty variance values considered in the DGP.
theta_values <- c(0.02, 0.25, 0.50, 0.75, 1.00)

## Alternative frailty distributions in the DGP.
## The fitted model always assumes Gamma frailty.
dgp_frailty_dist_values <- c("lognormal", "inverse_gaussian")

## Treatment-group allocation probability.
## z = 1 corresponds to chemotherapy or radiotherapy, but not both.
group1_prob <- 0.744

## Independent administrative right-censoring.
censoring_min <- 0
censoring_max <- 22

conf_level <- 0.95
zcrit <- stats::qnorm(1 - (1 - conf_level) / 2)

## Fitted model includes only z in both components.
alpha_formula_fit <- ~ z
beta_formula_fit  <- ~ z

## Regime scenarios.
## The third coefficient is set to 0 so that age_c can be generated but does
## not affect the DGP. The fitted model uses only z.
regime_scenarios <- dplyr::tibble(
  regime_id = c("PP", "DD", "DP"),
  regime_label = c(
    "Proper/proper",
    "Defective/defective",
    "Defective/proper"
  ),
  alpha_0 = c( 0.15, -0.171,  0.15),
  alpha_z = c( 0.10, -0.153, -0.45),
  alpha_w = c( 0.000,  0.000,  0.000),
  beta_0  = c(-1.720, -1.720, -1.720),
  beta_z  = c( -0.335,  0.335,  0.500),
  beta_w  = c( 0.000,  0.000,  0.000)
)

scenario_grid <- expand.grid(
  n_total = n_total_values,
  theta_true = theta_values,
  dgp_frailty_dist = dgp_frailty_dist_values,
  regime_id = regime_scenarios$regime_id,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
) |>
  dplyr::left_join(regime_scenarios, by = "regime_id") |>
  dplyr::arrange(regime_id, dgp_frailty_dist, theta_true, n_total) |>
  dplyr::mutate(
    scenario_id = sprintf("M%03d", dplyr::row_number()),
    n_cluster = n_cluster_user,
    cluster_size = n_total / n_cluster
  ) |>
  dplyr::select(
    scenario_id,
    regime_id,
    regime_label,
    dgp_frailty_dist,
    n_cluster,
    cluster_size,
    n_total,
    theta_true,
    alpha_0,
    alpha_z,
    alpha_w,
    beta_0,
    beta_z,
    beta_w
  )

write.csv(
  scenario_grid,
  file = file.path(out_dir, "misspecification_scenarios.csv"),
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
## 4. Helper functions for DGP
############################################################

generate_cluster_sizes_fixed_proportions <- function(n_total,
                                                     cluster_proportions) {

  n_total <- as.integer(round(n_total))
  n_cluster <- length(cluster_proportions)

  if (n_total < n_cluster) {
    stop("n_total must be at least as large as the number of clusters.")
  }

  prop <- cluster_proportions / sum(cluster_proportions)
  expected_size <- n_total * prop
  cluster_sizes <- floor(expected_size)
  remainder <- n_total - sum(cluster_sizes)

  if (remainder > 0) {
    add_idx <- order(expected_size - cluster_sizes, decreasing = TRUE)[seq_len(remainder)]
    cluster_sizes[add_idx] <- cluster_sizes[add_idx] + 1L
  }

  if (any(cluster_sizes == 0)) {
    zero_idx <- which(cluster_sizes == 0)
    for (idx in zero_idx) {
      donor_idx <- which.max(cluster_sizes)
      if (cluster_sizes[donor_idx] <= 1) {
        stop("Total sample size is too small to allocate at least one individual per cluster.")
      }
      cluster_sizes[idx] <- 1L
      cluster_sizes[donor_idx] <- cluster_sizes[donor_idx] - 1L
    }
  }

  if (sum(cluster_sizes) != n_total) {
    stop("Internal error: cluster sizes do not sum to n_total.")
  }

  as.integer(cluster_sizes)
}

r_invgauss_mean_var <- function(n,
                                mean = 1,
                                var = 1) {

  if (!is.finite(mean) || mean <= 0) {
    stop("mean must be positive.")
  }
  if (!is.finite(var) || var <= 0) {
    stop("var must be positive.")
  }

  ## Inverse Gaussian parameterization:
  ## E(U)=mu, Var(U)=mu^3/lambda.
  ## Therefore lambda = mu^3 / var.
  mu <- mean
  lambda <- mu^3 / var

  y <- stats::rnorm(n)^2
  x <- mu + (mu^2 * y) / (2 * lambda) -
    (mu / (2 * lambda)) * sqrt(4 * mu * lambda * y + mu^2 * y^2)

  u <- stats::runif(n)
  out <- ifelse(u <= mu / (mu + x), x, mu^2 / x)

  out
}

r_frailty_mean1_var_theta <- function(n,
                                      theta,
                                      dist = c("gamma", "lognormal", "inverse_gaussian")) {

  dist <- match.arg(dist)

  if (!is.finite(theta) || theta <= 0) {
    stop("theta must be positive.")
  }

  if (dist == "gamma") {
    return(stats::rgamma(n, shape = 1 / theta, rate = 1 / theta))
  }

  if (dist == "lognormal") {
    sigma2 <- log(1 + theta)
    mu <- -0.5 * sigma2
    return(stats::rlnorm(n, meanlog = mu, sdlog = sqrt(sigma2)))
  }

  if (dist == "inverse_gaussian") {
    return(r_invgauss_mean_var(n = n, mean = 1, var = theta))
  }
}

laplace_lognormal_mean1_var_theta <- function(s,
                                              theta) {

  if (!is.finite(s)) {
    return(0)
  }

  if (s < 0) {
    stop("s must be non-negative.")
  }

  if (s == 0) {
    return(1)
  }

  sigma2 <- log(1 + theta)
  mu <- -0.5 * sigma2
  sigma <- sqrt(sigma2)

  integrand <- function(x) {
    exp(-s * exp(mu + sigma * x)) * stats::dnorm(x)
  }

  val <- stats::integrate(
    f = integrand,
    lower = -Inf,
    upper = Inf,
    rel.tol = 1e-10,
    subdivisions = 500L,
    stop.on.error = FALSE
  )$value

  as.numeric(val)
}

frailty_laplace_mean1_var_theta <- function(s,
                                            theta,
                                            dist = c("gamma", "lognormal", "inverse_gaussian")) {

  dist <- match.arg(dist)

  if (!is.finite(s)) {
    return(0)
  }

  if (s < 0) {
    stop("s must be non-negative.")
  }

  if (dist == "gamma") {
    return((1 + theta * s)^(-1 / theta))
  }

  if (dist == "inverse_gaussian") {
    ## IG with mean 1 and variance theta has lambda = 1/theta.
    return(exp((1 / theta) * (1 - sqrt(1 + 2 * theta * s))))
  }

  if (dist == "lognormal") {
    return(laplace_lognormal_mean1_var_theta(s = s, theta = theta))
  }
}

true_cure_fraction_misspec <- function(alpha,
                                       beta_eta,
                                       theta,
                                       dgp_frailty_dist) {

  lambda <- exp(beta_eta)

  if (alpha < 0) {
    H_inf <- -lambda / alpha
    cure <- frailty_laplace_mean1_var_theta(
      s = H_inf,
      theta = theta,
      dist = dgp_frailty_dist
    )
  } else {
    cure <- 0
  }

  as.numeric(cure)
}

true_values_for_scenario <- function(theta,
                                     dgp_frailty_dist,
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

  cure_z0 <- true_cure_fraction_misspec(
    alpha = alpha_z0,
    beta_eta = beta_eta_z0,
    theta = theta,
    dgp_frailty_dist = dgp_frailty_dist
  )

  cure_z1 <- true_cure_fraction_misspec(
    alpha = alpha_z1,
    beta_eta = beta_eta_z1,
    theta = theta,
    dgp_frailty_dist = dgp_frailty_dist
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

simulate_dg_alt_frailty_data <- function(n_total,
                                         cluster_proportions,
                                         theta,
                                         dgp_frailty_dist,
                                         alpha_par,
                                         beta_par,
                                         group1_prob = 0.50,
                                         censoring_min = 0,
                                         censoring_max = 22,
                                         seed = 123,
                                         eps = 1e-8) {

  set.seed(seed)

  n_cluster <- length(cluster_proportions)
  cluster_sizes <- generate_cluster_sizes_fixed_proportions(
    n_total = n_total,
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

  u_cluster <- r_frailty_mean1_var_theta(
    n = n_cluster,
    theta = theta,
    dist = dgp_frailty_dist
  )

  u <- u_cluster[cluster]

  H_inf <- gompertz_Hinf(
    alpha = alpha,
    lambda = lambda
  )

  e <- stats::rexp(n, rate = 1)
  event_possible <- e < u * H_inf

  T_event <- rep(Inf, n)
  idx_event <- which(event_possible)

  idx_zero <- idx_event[abs(alpha[idx_event]) < eps]
  idx_nonzero <- setdiff(idx_event, idx_zero)

  T_event[idx_zero] <- e[idx_zero] / (u[idx_zero] * lambda[idx_zero])

  T_event[idx_nonzero] <-
    log1p(
      alpha[idx_nonzero] *
        e[idx_nonzero] /
        (u[idx_nonzero] * lambda[idx_nonzero])
    ) / alpha[idx_nonzero]

  C <- stats::runif(n, min = censoring_min, max = censoring_max)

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
    true_T = T_event,
    censoring_time = C,
    cluster_size_true = cluster_sizes[cluster]
  )
}

############################################################
## 5. Delta method helpers for fitted Gamma frailty model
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

  ## theta on the natural scale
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

  ## derived alpha by group
  alpha_z0 <- delta_alpha_level(fit = fit, z = 0, conf_level = conf_level)
  alpha_z1 <- delta_alpha_level(fit = fit, z = 1, conf_level = conf_level)

  out_list[[length(out_list) + 1]] <- add_row(
    estimand = "alpha_level_z0",
    estimand_type = "derived_alpha",
    estimate = alpha_z0$estimate,
    SE = alpha_z0$SE,
    CI_lower = alpha_z0$CI_lower,
    CI_upper = alpha_z0$CI_upper
  )

  out_list[[length(out_list) + 1]] <- add_row(
    estimand = "alpha_level_z1",
    estimand_type = "derived_alpha",
    estimate = alpha_z1$estimate,
    SE = alpha_z1$SE,
    CI_lower = alpha_z1$CI_lower,
    CI_upper = alpha_z1$CI_upper
  )

  ## marginal cure fractions by group under the fitted Gamma frailty model
  cure_z0 <- delta_cure_for_z(fit = fit, z = 0, conf_level = conf_level)
  cure_z1 <- delta_cure_for_z(fit = fit, z = 1, conf_level = conf_level)

  out_list[[length(out_list) + 1]] <- add_row(
    estimand = "cure_z0",
    estimand_type = "marginal_cure_fraction",
    estimate = cure_z0$estimate,
    SE = cure_z0$SE,
    CI_lower = cure_z0$CI_lower,
    CI_upper = cure_z0$CI_upper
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
## 6. One Monte Carlo replication
############################################################

run_one_mc_replication <- function(task_row) {

  task_row <- as.data.frame(task_row)

  scenario_id <- as.character(task_row$scenario_id)
  regime_id <- as.character(task_row$regime_id)
  regime_label <- as.character(task_row$regime_label)
  dgp_frailty_dist <- as.character(task_row$dgp_frailty_dist)
  mc_id <- as.integer(task_row$mc_id)
  n_cluster <- as.integer(task_row$n_cluster)
  cluster_size <- as.numeric(task_row$cluster_size)
  n_total <- as.integer(task_row$n_total)
  theta_true <- as.numeric(task_row$theta_true)
  seed <- as.integer(task_row$seed)

  alpha_par <- c(
    as.numeric(task_row$alpha_0),
    as.numeric(task_row$alpha_z),
    as.numeric(task_row$alpha_w)
  )

  beta_par <- c(
    as.numeric(task_row$beta_0),
    as.numeric(task_row$beta_z),
    as.numeric(task_row$beta_w)
  )

  diagnostic_base <- data.frame(
    scenario_id = scenario_id,
    regime_id = regime_id,
    regime_label = regime_label,
    dgp_frailty_dist = dgp_frailty_dist,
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
    dgp_frailty_dist = dgp_frailty_dist,
    alpha_par = alpha_par,
    beta_par = beta_par
  )

  dat <- tryCatch(
    simulate_dg_alt_frailty_data(
      n_total = n_total,
      cluster_proportions = cluster_proportions_user,
      theta = theta_true,
      dgp_frailty_dist = dgp_frailty_dist,
      alpha_par = alpha_par,
      beta_par = beta_par,
      group1_prob = group1_prob,
      censoring_min = censoring_min,
      censoring_max = censoring_max,
      seed = seed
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
      regime_id = regime_id,
      regime_label = regime_label,
      dgp_frailty_dist = dgp_frailty_dist,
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
      regime_id,
      regime_label,
      dgp_frailty_dist,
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

  list(estimates = est, diagnostics = diagnostic_base)
}

############################################################
## 7. Parallel setup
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
    "generate_cluster_sizes_fixed_proportions",
    "r_invgauss_mean_var",
    "r_frailty_mean1_var_theta",
    "laplace_lognormal_mean1_var_theta",
    "frailty_laplace_mean1_var_theta",
    "true_cure_fraction_misspec",
    "true_values_for_scenario",
    "simulate_dg_alt_frailty_data",
    "numeric_gradient_mc",
    "cure_from_par_for_z",
    "delta_cure_for_z",
    "delta_alpha_level",
    "extract_fit_estimates",
    "run_one_mc_replication",
    "cluster_proportions_user",
    "group1_prob",
    "censoring_min",
    "censoring_max",
    "conf_level",
    "alpha_formula_fit",
    "beta_formula_fit"
  ),
  envir = environment()
)

parallel::clusterSetRNGStream(cl, iseed = base_seed)

############################################################
## 8. Run simulation scenario by scenario
############################################################

all_estimates_list <- vector("list", nrow(scenario_grid))
all_diagnostics_list <- vector("list", nrow(scenario_grid))

for (s in seq_len(nrow(scenario_grid))) {

  scenario_s <- scenario_grid[s, , drop = FALSE]

  message(
    "Running scenario ", scenario_s$scenario_id,
    ": regime = ", scenario_s$regime_label,
    ", DGP frailty = ", scenario_s$dgp_frailty_dist,
    ", n_total = ", scenario_s$n_total,
    ", theta = ", scenario_s$theta_true
  )

  tasks_s <- scenario_s[rep(1, R_mc), , drop = FALSE]
  tasks_s$mc_id <- seq_len(R_mc)
  tasks_s$seed <- base_seed +
    as.integer(gsub("M", "", tasks_s$scenario_id)) * 100000 +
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
## 9. Combine outputs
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
## 10. Summaries
############################################################

convergence_summary <- mc_diagnostics_all |>
  dplyr::group_by(
    scenario_id,
    regime_id,
    regime_label,
    dgp_frailty_dist,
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

mc_performance_summary <- mc_estimates_all |>
  dplyr::filter(
    converged,
    is.finite(estimate),
    is.finite(true_value)
  ) |>
  dplyr::group_by(
    scenario_id,
    regime_id,
    regime_label,
    dgp_frailty_dist,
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
    regime_id,
    dgp_frailty_dist,
    theta_true,
    estimand_type,
    estimand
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

## False-defective classification summaries based on fitted alpha levels.
## Useful in proper/proper and mixed proper/defective scenarios.
false_defective_summary <- mc_estimates_all |>
  dplyr::filter(
    converged,
    estimand %in% c("alpha_level_z0", "alpha_level_z1"),
    is.finite(estimate)
  ) |>
  dplyr::group_by(
    scenario_id,
    regime_id,
    regime_label,
    dgp_frailty_dist,
    n_total,
    theta_true,
    estimand
  ) |>
  dplyr::summarise(
    true_alpha = dplyr::first(true_value),
    true_defective = dplyr::first(true_value) < 0,
    estimated_defective_rate = mean(estimate < 0, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  false_defective_summary,
  file = file.path(out_dir, "mc_false_defective_summary.csv"),
  row.names = FALSE
)

############################################################
## 11. Figures: bias with mean SE bars
############################################################

plot_estimands <- c("theta", "cure_z0", "cure_z1")

estimand_labels <- c(
  theta = expression(theta),
  cure_z0 = expression(p(x=0)),
  cure_z1 = expression(p(x=1))
)


## Choose one available total sample size
n_total_plot <- 6000
## Available: 2000, 4000, 6000



plot_data <- mc_performance_summary |>
  dplyr::filter(
    estimand %in% plot_estimands,
    n_total == n_total_plot,
    is.finite(bias)
  ) |>
  dplyr::mutate(
    estimand = factor(estimand, levels = plot_estimands),
    estimand_label = factor(
      as.character(estimand),
      levels = plot_estimands,
      labels = c("theta", "p(x==0)", "p(x==1)")
    ),
    theta_factor = factor(theta_true, levels = sort(unique(theta_true))),
    dgp_frailty_label = dplyr::recode(
      dgp_frailty_dist,
      lognormal = "Log-normal",
      inverse_gaussian = "Inverse Gaussian"
    ),
    
    regime_label = dplyr::recode(
      regime_label,
      "Defective/proper" = "Proper/defective"
    ),
    regime_label = factor(
      regime_label,
      levels = c("Proper/proper", "Defective/defective", "Proper/defective")
    ),
    ymin = bias - mean_SE,
    ymax = bias + mean_SE
  )

pd <- ggplot2::position_dodge(width = 0.55)

p_bias_mean_se <- ggplot2::ggplot(
  plot_data,
  ggplot2::aes(
    x = theta_factor,
    y = bias,
    color = dgp_frailty_label,
    shape = dgp_frailty_label,
    group = dgp_frailty_label
  )
) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "gray55") +
  ggplot2::geom_errorbar(
    ggplot2::aes(ymin = ymin, ymax = ymax),
    position = pd,
    width = 0.12,
    linewidth = 0.7
  ) +
  ggplot2::geom_point(position = pd, size = 2.8) +
  ggplot2::facet_grid(
    rows = ggplot2::vars(estimand_label),
    cols = ggplot2::vars(regime_label),
    scales = "free_y",
    labeller = ggplot2::labeller(
      estimand_label = ggplot2::label_parsed
    )
  ) +
  ggplot2::labs(
    x = expression("True frailty variance " * theta),
    y = "Bias",
    color = "Frailty distribution",
    shape = "Frailty distribution"
  #  title = "Misspecification of the frailty distribution",
  #  subtitle = "Points show empirical bias; vertical bars represent bias ± mean model-based SE"
  ) +
  ggplot2::theme_bw(base_size = 22) +
  ggplot2::theme(
    legend.position = "bottom",
    strip.text = ggplot2::element_text(face = "bold"),
    plot.title = ggplot2::element_text(face = "bold")
  )

print(p_bias_mean_se)



ggplot2::ggsave(
  filename = file.path(paste0("misspec_bias_mean_se_theta_p0_p1_n_",n_total_plot,".pdf")),
  plot = p_bias_mean_se,
  width = 12,
  height = 10,
  device = grDevices::pdf,
  limitsize = FALSE
)

# ggplot2::ggsave(
#   filename = file.path(out_dir, paste0("misspec_bias_mean_se_theta_p0_p1_n_",n_total_plot,".pdf")),
#   plot = p_bias_mean_se,
#   width = 10,
#   height = 10,
#   device = grDevices::pdf,
#   limitsize = FALSE
# )

# ggplot2::ggsave(
#   filename = file.path(out_dir, "misspec_bias_mean_se_theta_p0_p1.png"),
#   plot = p_bias_mean_se,
#   width = 15,
#   height = 9,
#   dpi = 300,
#   limitsize = FALSE
# )

## Optional theta-only figure, closer to common frailty misspecification plots.
p_theta_bias_mean_se <- plot_data |>
  dplyr::filter(estimand == "theta") |>
  ggplot2::ggplot(
    ggplot2::aes(
      x = theta_factor,
      y = bias,
      color = dgp_frailty_label,
      shape = dgp_frailty_label,
      group = dgp_frailty_label
    )
  ) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "gray55") +
  ggplot2::geom_errorbar(
    ggplot2::aes(ymin = ymin, ymax = ymax),
    position = pd,
    width = 0.12,
    linewidth = 0.7
  ) +
  ggplot2::geom_point(position = pd, size = 3.0) +
  ggplot2::facet_wrap(~ regime_label, nrow = 1, scales = "free_y") +
  ggplot2::facet_grid(
    rows = ggplot2::vars(estimand_label),
    cols = ggplot2::vars(regime_label),
    scales = "free_y",
    labeller = ggplot2::labeller(
      estimand_label = ggplot2::label_parsed
    )
  )+
  ggplot2::labs(
    x = expression("True frailty variance " * theta),
    y = expression("Bias"),
    color = "Frailty distribution",
    shape = "Frailty distribution",
    title = "Misspecification of the frailty distribution",
    subtitle = "Points show empirical bias; vertical bars represent bias ± mean model-based SE"
  ) +
  ggplot2::theme_bw(base_size = 20) +
  ggplot2::theme(
    legend.position = "bottom",
    strip.text = ggplot2::element_text(face = "bold"),
    plot.title = ggplot2::element_text(face = "bold")
  )

print(p_theta_bias_mean_se)

ggplot2::ggsave(
  filename = file.path(out_dir, paste0("misspec_bias_mean_se_theta_only_n_",n_total_plot,".pdf")),
  plot = p_theta_bias_mean_se,
  width = 13,
  height = 6,
  device = grDevices::pdf,
  limitsize = FALSE
)
# 
# ggplot2::ggsave(
#   filename = file.path(out_dir, "misspec_bias_mean_se_theta_only.png"),
#   plot = p_theta_bias_mean_se,
#   width = 13,
#   height = 5,
#   dpi = 300,
#   limitsize = FALSE
# )

############################################################
## 12. Compact table for main estimands
############################################################

main_estimands_summary <- mc_performance_summary |>
  dplyr::filter(estimand %in% plot_estimands) |>
  dplyr::select(
    regime_id,
    regime_label,
    dgp_frailty_dist,
    n_total,
    theta_true,
    estimand,
    true_value,
    mean_estimate,
    empirical_SD,
    mean_SE,
    bias,
    RMSE,
    coverage_probability,
    n_success
  ) |>
  dplyr::arrange(
    regime_id,
    dgp_frailty_dist,
    theta_true,
    factor(estimand, levels = plot_estimands)
  )

write.csv(
  main_estimands_summary,
  file = file.path(out_dir, "mc_main_estimands_summary_theta_p0_p1.csv"),
  row.names = FALSE
)

message("Misspecification simulation completed. Outputs saved in: ", normalizePath(out_dir))
