############################################################
## 01_dg_gamma_frailty_functions.R
##
## Functions for a defective Gompertz shared Gamma frailty model
## with long-term survivor fraction when alpha < 0.
##
## Model:
##   h_ij(t | u_j) = u_j * lambda_ij * exp(alpha_ij * t)
##   alpha_ij      = X_alpha_ij %*% gamma
##   lambda_ij     = exp(X_beta_ij %*% beta)
##   u_j           ~ Gamma(shape = 1/theta, rate = 1/theta)
##
## If alpha_ij < 0, H_ij(infinity) is finite and the model has
## a positive long-term survivor fraction.
## If alpha_ij >= 0, H_ij(infinity) = infinity and the cure fraction is 0.
##
############################################################

############################################################
## 1. Basic Gompertz functions
############################################################

gompertz_cumhaz <- function(time, alpha, lambda, eps = 1e-8) {
  H <- numeric(length(time))
  idx_zero <- abs(alpha) < eps
  idx_nonzero <- !idx_zero

  ## Exponential limit when alpha is approximately zero
  H[idx_zero] <- lambda[idx_zero] * time[idx_zero]

  ## Gompertz cumulative hazard otherwise
  H[idx_nonzero] <- lambda[idx_nonzero] *
    expm1(alpha[idx_nonzero] * time[idx_nonzero]) /
    alpha[idx_nonzero]

  H <- pmax(H, 0)
  H
}


gompertz_Hinf <- function(alpha, lambda, eps = 1e-8) {
  H_inf <- rep(Inf, length(alpha))

  ## Defective regime only when alpha < 0
  idx_defective <- alpha < -eps
  H_inf[idx_defective] <- -lambda[idx_defective] / alpha[idx_defective]

  H_inf
}


dg_parts_flexible <- function(time,
                              X_alpha,
                              X_beta,
                              par_alpha,
                              par_beta,
                              eps = 1e-8) {
  eta_alpha <- drop(X_alpha %*% par_alpha)
  alpha <- eta_alpha

  eta_beta <- drop(X_beta %*% par_beta)
  lambda <- exp(eta_beta)

  H <- gompertz_cumhaz(
    time = time,
    alpha = alpha,
    lambda = lambda,
    eps = eps
  )

  log_h <- eta_beta + alpha * time

  H_inf <- gompertz_Hinf(
    alpha = alpha,
    lambda = lambda,
    eps = eps
  )

  list(
    alpha = alpha,
    lambda = lambda,
    H = H,
    H_inf = H_inf,
    log_h = log_h
  )
}


############################################################
## 2. Negative log-likelihood with integrated Gamma frailty
############################################################

make_nll_dg_gamma_frailty <- function(time,
                                      status,
                                      cluster_id,
                                      X_alpha,
                                      X_beta,
                                      eps = 1e-8) {
  p_alpha <- ncol(X_alpha)
  p_beta  <- ncol(X_beta)

  function(par) {
    par_alpha <- par[seq_len(p_alpha)]
    par_beta  <- par[p_alpha + seq_len(p_beta)]
    log_theta <- par[p_alpha + p_beta + 1]

    theta <- exp(log_theta)

    if (!is.finite(theta) || theta <= 0) return(1e20)

    parts <- dg_parts_flexible(
      time = time,
      X_alpha = X_alpha,
      X_beta = X_beta,
      par_alpha = par_alpha,
      par_beta = par_beta,
      eps = eps
    )

    H <- parts$H
    log_h <- parts$log_h

    if (any(!is.finite(H)) || any(!is.finite(log_h))) return(1e20)
    if (any(H < 0)) return(1e20)

    a <- 1 / theta
    r <- 1 / theta

    D_j <- as.numeric(rowsum(status, cluster_id, reorder = FALSE))
    A_j <- as.numeric(rowsum(H, cluster_id, reorder = FALSE))

    if (any(!is.finite(A_j)) || any(A_j < 0)) return(1e20)

    ll_events <- sum(status * log_h)

    ll_clusters <- sum(
      a * log(r) -
        lgamma(a) +
        lgamma(a + D_j) -
        (a + D_j) * log(r + A_j)
    )

    nll <- -(ll_events + ll_clusters)

    if (!is.finite(nll)) return(1e20)
    nll
  }
}


############################################################
## Updated fit_dg_gamma_frailty()
## Includes:
## - AIC and BIC
## - parameter table with SE and 95% CI
## - derived alpha by level, including alpha(z = 1) = alpha_0 + alpha_z
## - marginal cure fraction by level with SE and 95% CI
## - cluster-specific cure fraction by level with SE and 95% CI
## - no bootstrap; uncertainty obtained by delta method
############################################################


############################################################
## 1. Helper functions for qualitative covariate detection
############################################################

is_qualitative_variable <- function(x, max_levels = 10) {
  
  if (is.factor(x) || is.character(x) || is.logical(x)) {
    return(TRUE)
  }
  
  if (is.numeric(x) || is.integer(x)) {
    ux <- sort(unique(x[!is.na(x)]))
    return(length(ux) <= max_levels)
  }
  
  FALSE
}


detect_single_qualitative_covariate <- function(data,
                                                alpha_formula,
                                                beta_formula,
                                                max_levels = 10) {
  
  alpha_vars <- all.vars(alpha_formula)
  beta_vars  <- all.vars(beta_formula)
  
  vars <- union(alpha_vars, beta_vars)
  
  if (length(vars) != 1) {
    return(list(
      detected = FALSE,
      variable = NA_character_,
      levels = NULL,
      reason = "The model does not have exactly one covariate."
    ))
  }
  
  var <- vars[1]
  
  if (!var %in% names(data)) {
    return(list(
      detected = FALSE,
      variable = var,
      levels = NULL,
      reason = "The detected variable is not present in the data."
    ))
  }
  
  x <- data[[var]]
  
  if (!is_qualitative_variable(x, max_levels = max_levels)) {
    return(list(
      detected = FALSE,
      variable = var,
      levels = NULL,
      reason = "The only covariate is not qualitative."
    ))
  }
  
  if (is.factor(x)) {
    lev <- levels(x)
  } else {
    lev <- sort(unique(x[!is.na(x)]))
  }
  
  list(
    detected = TRUE,
    variable = var,
    levels = lev,
    reason = "One qualitative covariate detected."
  )
}


make_newdata_one_qualitative_covariate <- function(data, variable, levels) {
  
  x <- data[[variable]]
  
  if (is.factor(x)) {
    new_x <- factor(levels, levels = levels(x))
  } else if (is.character(x)) {
    new_x <- as.character(levels)
  } else if (is.logical(x)) {
    new_x <- as.logical(levels)
  } else if (is.integer(x)) {
    new_x <- as.integer(levels)
  } else {
    new_x <- as.numeric(levels)
  }
  
  newdata <- data.frame(new_x)
  names(newdata) <- variable
  
  newdata
}


############################################################
## 2. Delta method helper
############################################################

numeric_gradient <- function(fun, par, rel_step = 1e-5) {
  
  grad <- rep(NA_real_, length(par))
  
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


delta_method_scalar <- function(estimate,
                                fun,
                                par,
                                vcov_mat,
                                conf_level = 0.95,
                                rel_step = 1e-5,
                                clamp_01 = FALSE) {
  
  if (is.null(vcov_mat)) {
    return(list(
      estimate = estimate,
      SE = NA_real_,
      CI_lower = NA_real_,
      CI_upper = NA_real_
    ))
  }
  
  grad <- numeric_gradient(
    fun = fun,
    par = par,
    rel_step = rel_step
  )
  
  if (any(!is.finite(grad))) {
    return(list(
      estimate = estimate,
      SE = NA_real_,
      CI_lower = NA_real_,
      CI_upper = NA_real_
    ))
  }
  
  var_est <- as.numeric(t(grad) %*% vcov_mat %*% grad)
  
  if (!is.finite(var_est) || var_est < 0) {
    return(list(
      estimate = estimate,
      SE = NA_real_,
      CI_lower = NA_real_,
      CI_upper = NA_real_
    ))
  }
  
  SE <- sqrt(var_est)
  zcrit <- qnorm(1 - (1 - conf_level) / 2)
  
  CI_lower <- estimate - zcrit * SE
  CI_upper <- estimate + zcrit * SE
  
  if (clamp_01) {
    CI_lower <- max(0, CI_lower)
    CI_upper <- min(1, CI_upper)
  }
  
  list(
    estimate = estimate,
    SE = SE,
    CI_lower = CI_lower,
    CI_upper = CI_upper
  )
}


############################################################
## 3. General model matrix helper
############################################################

get_new_matrices <- function(fit, newdata) {
  
  newdata <- as.data.frame(newdata)
  
  X_alpha_new <- model.matrix(fit$alpha_formula, data = newdata)
  X_beta_new  <- model.matrix(fit$beta_formula,  data = newdata)
  
  list(
    X_alpha = X_alpha_new,
    X_beta = X_beta_new
  )
}


############################################################
## 4. Parameter table, including direct MLEs
############################################################

make_parameter_table <- function(fit, conf_level = 0.95) {
  
  zcrit <- qnorm(1 - (1 - conf_level) / 2)
  
  out <- data.frame(
    term = names(fit$par),
    type = "model_parameter",
    estimate = as.numeric(fit$par),
    SE = as.numeric(fit$se),
    CI_lower = as.numeric(fit$par) - zcrit * as.numeric(fit$se),
    CI_upper = as.numeric(fit$par) + zcrit * as.numeric(fit$se),
    z = as.numeric(fit$par) / as.numeric(fit$se),
    p_value = 2 * pnorm(-abs(as.numeric(fit$par) / as.numeric(fit$se))),
    row.names = NULL
  )
  
  out
}


############################################################
## 5. Derived alpha by level
##    This includes alpha(z = 1) = alpha_0 + alpha_z
############################################################

estimate_alpha_by_level_delta <- function(fit,
                                          conf_level = 0.95,
                                          qualitative_max_levels = 10) {
  
  detected <- detect_single_qualitative_covariate(
    data = fit$data,
    alpha_formula = fit$alpha_formula,
    beta_formula = fit$beta_formula,
    max_levels = qualitative_max_levels
  )
  
  if (!detected$detected) {
    return(NULL)
  }
  
  variable <- detected$variable
  levels_var <- detected$levels
  
  newdata <- make_newdata_one_qualitative_covariate(
    data = fit$data,
    variable = variable,
    levels = levels_var
  )
  
  mats <- get_new_matrices(fit, newdata)
  
  p_alpha <- ncol(fit$X_alpha)
  p_beta  <- ncol(fit$X_beta)
  
  par_alpha <- fit$par[seq_len(p_alpha)]
  
  alpha_hat <- as.numeric(mats$X_alpha %*% par_alpha)
  
  zcrit <- qnorm(1 - (1 - conf_level) / 2)
  
  out <- data.frame(
    term = paste0("alpha:", variable, " = ", levels_var),
    type = "derived_alpha_by_level",
    variable = variable,
    level = as.character(levels_var),
    estimate = alpha_hat,
    SE = NA_real_,
    CI_lower = NA_real_,
    CI_upper = NA_real_,
    z = NA_real_,
    p_value = NA_real_,
    row.names = NULL
  )
  
  if (!is.null(fit$vcov)) {
    
    for (i in seq_len(nrow(newdata))) {
      
      grad <- rep(0, length(fit$par))
      grad[seq_len(p_alpha)] <- mats$X_alpha[i, ]
      
      var_i <- as.numeric(t(grad) %*% fit$vcov %*% grad)
      
      if (is.finite(var_i) && var_i >= 0) {
        
        SE_i <- sqrt(var_i)
        
        out$SE[i] <- SE_i
        out$CI_lower[i] <- out$estimate[i] - zcrit * SE_i
        out$CI_upper[i] <- out$estimate[i] + zcrit * SE_i
        out$z[i] <- out$estimate[i] / SE_i
        out$p_value[i] <- 2 * pnorm(-abs(out$z[i]))
      }
    }
  }
  
  out
}


############################################################
## 6. Marginal cure fraction for a given parameter vector
############################################################

predict_marginal_cure_given_par <- function(fit, par, newdata) {
  
  mats <- get_new_matrices(fit, newdata)
  
  p_alpha <- ncol(fit$X_alpha)
  p_beta  <- ncol(fit$X_beta)
  
  par_alpha <- par[seq_len(p_alpha)]
  par_beta  <- par[p_alpha + seq_len(p_beta)]
  log_theta <- par[p_alpha + p_beta + 1]
  
  theta <- exp(log_theta)
  
  alpha <- as.numeric(mats$X_alpha %*% par_alpha)
  lambda <- exp(as.numeric(mats$X_beta %*% par_beta))
  
  H_inf <- gompertz_Hinf(
    alpha = alpha,
    lambda = lambda,
    eps = fit$eps
  )
  
  cure_fraction <- ifelse(
    is.finite(H_inf),
    (1 + theta * H_inf)^(-1 / theta),
    0
  )
  
  data.frame(
    alpha = alpha,
    lambda = lambda,
    H_inf = H_inf,
    regime = ifelse(alpha < -fit$eps, "defective", "proper"),
    cure_fraction = cure_fraction,
    row.names = NULL
  )
}


############################################################
## 7. Marginal cure fraction by level with delta method
############################################################

estimate_marginal_cure_one_factor_delta <- function(fit,
                                                    conf_level = 0.95,
                                                    qualitative_max_levels = 10,
                                                    rel_step = 1e-5) {
  
  detected <- detect_single_qualitative_covariate(
    data = fit$data,
    alpha_formula = fit$alpha_formula,
    beta_formula = fit$beta_formula,
    max_levels = qualitative_max_levels
  )
  
  if (!detected$detected) {
    return(NULL)
  }
  
  variable <- detected$variable
  levels_var <- detected$levels
  
  newdata <- make_newdata_one_qualitative_covariate(
    data = fit$data,
    variable = variable,
    levels = levels_var
  )
  
  point_est <- predict_marginal_cure_given_par(
    fit = fit,
    par = fit$par,
    newdata = newdata
  )
  
  n_by_level <- sapply(levels_var, function(lv) {
    sum(fit$data[[variable]] == lv, na.rm = TRUE)
  })
  
  out <- data.frame(
    variable = variable,
    level = as.character(levels_var),
    n = as.integer(n_by_level),
    alpha = point_est$alpha,
    lambda = point_est$lambda,
    H_inf = point_est$H_inf,
    regime = point_est$regime,
    cure_fraction = point_est$cure_fraction,
    SE = NA_real_,
    CI_lower = NA_real_,
    CI_upper = NA_real_,
    method = "delta_method",
    row.names = NULL
  )
  
  for (i in seq_len(nrow(newdata))) {
    
    if (!is.finite(point_est$H_inf[i])) {
      
      out$cure_fraction[i] <- 0
      out$SE[i] <- NA_real_
      out$CI_lower[i] <- 0
      out$CI_upper[i] <- NA_real_
      
    } else {
      
      fun_i <- function(par_i) {
        predict_marginal_cure_given_par(
          fit = fit,
          par = par_i,
          newdata = newdata
        )$cure_fraction[i]
      }
      
      dm <- delta_method_scalar(
        estimate = out$cure_fraction[i],
        fun = fun_i,
        par = fit$par,
        vcov_mat = fit$vcov,
        conf_level = conf_level,
        rel_step = rel_step,
        clamp_01 = TRUE
      )
      
      out$SE[i] <- dm$SE
      out$CI_lower[i] <- dm$CI_lower
      out$CI_upper[i] <- dm$CI_upper
    }
  }
  
  out
}


############################################################
## 8. Estimated cluster frailty for a given parameter vector
##    mu_j = E(u_j | data)
############################################################

############################################################
## 1. Estimated cluster frailty for a given parameter vector
##    mu_j = E(u_j | data)
############################################################

estimate_cluster_frailty_given_par <- function(fit, par) {
  
  p_alpha <- ncol(fit$X_alpha)
  p_beta  <- ncol(fit$X_beta)
  
  par_alpha <- par[seq_len(p_alpha)]
  par_beta  <- par[p_alpha + seq_len(p_beta)]
  log_theta <- par[p_alpha + p_beta + 1]
  
  theta <- exp(log_theta)
  
  time_vec <- fit$data[[fit$time]]
  status_vec <- fit$data[[fit$status]]
  cluster_id <- fit$cluster_id
  
  parts <- dg_parts_flexible(
    time = time_vec,
    X_alpha = fit$X_alpha,
    X_beta = fit$X_beta,
    par_alpha = par_alpha,
    par_beta = par_beta,
    eps = fit$eps
  )
  
  D_j <- as.numeric(rowsum(status_vec, cluster_id, reorder = FALSE))
  A_j <- as.numeric(rowsum(parts$H, cluster_id, reorder = FALSE))
  
  a <- 1 / theta
  r <- 1 / theta
  
  post_shape <- a + D_j
  post_rate  <- r + A_j
  
  mu_j <- post_shape / post_rate
  var_u_j <- post_shape / (post_rate^2)
  
  out <- data.frame(
    cluster = fit$cluster_levels,
    D_j = D_j,
    A_j = A_j,
    post_shape = post_shape,
    post_rate = post_rate,
    mu_j = mu_j,
    var_u_j = var_u_j,
    
    ## Alias kept for compatibility with previous code
    u_hat = mu_j,
    
    row.names = NULL
  )
  
  ## Order clusters numerically if possible
  cluster_num <- suppressWarnings(as.numeric(as.character(out$cluster)))
  
  if (all(is.finite(cluster_num))) {
    out <- out[order(cluster_num), ]
  } else {
    out <- out[order(out$cluster), ]
  }
  
  rownames(out) <- NULL
  
  out
}


estimate_cluster_frailty <- function(fit) {
  
  estimate_cluster_frailty_given_par(
    fit = fit,
    par = fit$par
  )
}


############################################################
## 2. Cluster-specific cure fraction for a given parameter vector
############################################################

predict_cluster_cure_given_par <- function(fit, par, newdata) {
  
  mats <- get_new_matrices(fit, newdata)
  
  p_alpha <- ncol(fit$X_alpha)
  p_beta  <- ncol(fit$X_beta)
  
  par_alpha <- par[seq_len(p_alpha)]
  par_beta  <- par[p_alpha + seq_len(p_beta)]
  
  alpha <- as.numeric(mats$X_alpha %*% par_alpha)
  lambda <- exp(as.numeric(mats$X_beta %*% par_beta))
  
  H_inf <- gompertz_Hinf(
    alpha = alpha,
    lambda = lambda,
    eps = fit$eps
  )
  
  frailty_hat <- estimate_cluster_frailty_given_par(
    fit = fit,
    par = par
  )
  
  out <- expand.grid(
    cluster = frailty_hat$cluster,
    profile_id = seq_len(nrow(newdata)),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  
  out <- merge(
    out,
    frailty_hat[, c(
      "cluster",
      "D_j",
      "A_j",
      "post_shape",
      "post_rate",
      "mu_j",
      "var_u_j",
      "u_hat"
    )],
    by = "cluster",
    all.x = TRUE,
    sort = FALSE
  )
  
  out$alpha <- alpha[out$profile_id]
  out$lambda <- lambda[out$profile_id]
  out$H_inf <- H_inf[out$profile_id]
  
  out$regime <- ifelse(
    out$alpha < -fit$eps,
    "defective",
    "proper"
  )
  
  out$cure_fraction_cluster <- ifelse(
    is.finite(out$H_inf),
    exp(-out$mu_j * out$H_inf),
    0
  )
  
  profile_covariates <- newdata[out$profile_id, , drop = FALSE]
  names(profile_covariates) <- paste0("profile_", names(profile_covariates))
  
  out <- cbind(out, profile_covariates)
  
  ## Order clusters numerically if possible
  cluster_num <- suppressWarnings(as.numeric(as.character(out$cluster)))
  
  if (all(is.finite(cluster_num))) {
    out <- out[order(cluster_num, out$profile_id), ]
  } else {
    out <- out[order(out$cluster, out$profile_id), ]
  }
  
  rownames(out) <- NULL
  
  out
}


############################################################
## 10. Cluster-specific cure fraction by level with delta method
############################################################

estimate_cluster_cure_one_factor_delta <- function(fit,
                                                   conf_level = 0.95,
                                                   qualitative_max_levels = 10,
                                                   rel_step = 1e-5) {
  
  detected <- detect_single_qualitative_covariate(
    data = fit$data,
    alpha_formula = fit$alpha_formula,
    beta_formula = fit$beta_formula,
    max_levels = qualitative_max_levels
  )
  
  if (!detected$detected) {
    return(NULL)
  }
  
  variable <- detected$variable
  levels_var <- detected$levels
  
  newdata <- make_newdata_one_qualitative_covariate(
    data = fit$data,
    variable = variable,
    levels = levels_var
  )
  
  point_est <- predict_cluster_cure_given_par(
    fit = fit,
    par = fit$par,
    newdata = newdata
  )
  
  point_est$SE <- NA_real_
  point_est$CI_lower <- NA_real_
  point_est$CI_upper <- NA_real_
  point_est$method <- "delta_method"
  
  for (i in seq_len(nrow(point_est))) {
    
    if (!is.finite(point_est$H_inf[i])) {
      
      point_est$cure_fraction_cluster[i] <- 0
      point_est$SE[i] <- NA_real_
      point_est$CI_lower[i] <- 0
      point_est$CI_upper[i] <- NA_real_
      
    } else {
      
      fun_i <- function(par_i) {
        pred_i <- predict_cluster_cure_given_par(
          fit = fit,
          par = par_i,
          newdata = newdata
        )
        
        pred_i$cure_fraction_cluster[i]
      }
      
      dm <- delta_method_scalar(
        estimate = point_est$cure_fraction_cluster[i],
        fun = fun_i,
        par = fit$par,
        vcov_mat = fit$vcov,
        conf_level = conf_level,
        rel_step = rel_step,
        clamp_01 = TRUE
      )
      
      point_est$SE[i] <- dm$SE
      point_est$CI_lower[i] <- dm$CI_lower
      point_est$CI_upper[i] <- dm$CI_upper
    }
  }
  
  point_est
}


############################################################
## 11. Updated fit function
############################################################

fit_dg_gamma_frailty <- function(data,
                                 time,
                                 status,
                                 cluster,
                                 alpha_formula = ~ z,
                                 beta_formula  = ~ z,
                                 start = NULL,
                                 control = list(maxit = 3000),
                                 eps = 1e-8,
                                 conf_level = 0.95,
                                 compute_cure_if_one_factor = TRUE,
                                 qualitative_max_levels = 10,
                                 rel_step = 1e-5) {
  
  data <- as.data.frame(data)
  
  mf_alpha <- model.frame(alpha_formula, data = data, na.action = na.pass)
  mf_beta  <- model.frame(beta_formula,  data = data, na.action = na.pass)
  
  ok <- complete.cases(
    data[, c(time, status, cluster)],
    mf_alpha,
    mf_beta
  )
  
  data <- data[ok, , drop = FALSE]
  
  time_vec <- data[[time]]
  status_vec <- data[[status]]
  cluster_fac <- factor(data[[cluster]])
  cluster_id <- as.integer(cluster_fac)
  
  if (any(time_vec < 0)) {
    stop("Survival times must be non-negative.")
  }
  
  if (!all(status_vec %in% c(0, 1))) {
    stop("Status must be coded as 0/1.")
  }
  
  X_alpha <- model.matrix(alpha_formula, data = data)
  X_beta  <- model.matrix(beta_formula,  data = data)
  
  p_alpha <- ncol(X_alpha)
  p_beta  <- ncol(X_beta)
  
  if (is.null(start)) {
    
    start_alpha <- rep(0, p_alpha)
    start_beta  <- rep(0, p_beta)
    
    if ("(Intercept)" %in% colnames(X_alpha)) {
      start_alpha[which(colnames(X_alpha) == "(Intercept)")] <- -0.10
    }
    
    if ("(Intercept)" %in% colnames(X_beta)) {
      start_beta[which(colnames(X_beta) == "(Intercept)")] <- -1.50
    }
    
    start <- c(
      start_alpha,
      start_beta,
      log_theta = log(0.50)
    )
  }
  
  par_names <- c(
    paste0("alpha:", colnames(X_alpha)),
    paste0("beta:",  colnames(X_beta)),
    "log_theta"
  )
  
  names(start) <- par_names
  
  nll <- make_nll_dg_gamma_frailty(
    time = time_vec,
    status = status_vec,
    cluster_id = cluster_id,
    X_alpha = X_alpha,
    X_beta = X_beta,
    eps = eps
  )
  
  lower <- c(rep(-Inf, p_alpha + p_beta), log(1e-5))
  upper <- c(rep( Inf, p_alpha + p_beta), log(50))
  
  opt <- optim(
    par = start,
    fn = nll,
    method = "L-BFGS-B",
    lower = lower,
    upper = upper,
    control = control
  )
  
  hess <- tryCatch(
    optimHess(opt$par, nll),
    error = function(e) NULL
  )
  
  vcov_mat <- NULL
  se <- rep(NA_real_, length(opt$par))
  
  if (!is.null(hess)) {
    
    vcov_mat <- tryCatch(
      solve(hess),
      error = function(e) NULL
    )
    
    if (!is.null(vcov_mat)) {
      dimnames(vcov_mat) <- list(par_names, par_names)
      se <- sqrt(diag(vcov_mat))
    }
  }
  
  names(opt$par) <- par_names
  names(se) <- par_names
  
  logLik_value <- -opt$value
  npar <- length(opt$par)
  nobs <- nrow(data)
  nclusters <- length(unique(cluster_id))
  
  fit <- list(
    par = opt$par,
    se = se,
    vcov = vcov_mat,
    convergence = opt$convergence,
    value = opt$value,
    logLik = logLik_value,
    npar = npar,
    nobs = nobs,
    nclusters = nclusters,
    AIC = -2 * logLik_value + 2 * npar,
    BIC = -2 * logLik_value + log(nobs) * npar,
    BIC_cluster = -2 * logLik_value + log(nclusters) * npar,
    theta = exp(opt$par["log_theta"]),
    alpha_formula = alpha_formula,
    beta_formula = beta_formula,
    X_alpha = X_alpha,
    X_beta = X_beta,
    data = data,
    time = time,
    status = status,
    cluster = cluster,
    cluster_id = cluster_id,
    cluster_levels = levels(cluster_fac),
    eps = eps,
    nll = nll,
    optim = opt,
    parameter_table = NULL,
    alpha_by_level = NULL,
    cure_marginal_by_level = NULL,
    cure_cluster_by_level = NULL,
    frailty_by_cluster = NULL,
    cure_message = NULL
  )
  
  class(fit) <- "dg_gamma_frailty"
  
  ##########################################################
  ## Parameter table
  ##########################################################
  
  fit$parameter_table <- make_parameter_table(
    fit = fit,
    conf_level = conf_level
  )
  
  ##########################################################
  ## Cluster frailty estimates
  ##########################################################
  
  fit$frailty_by_cluster <- estimate_cluster_frailty_given_par(
    fit = fit,
    par = fit$par
  )
  
  ##########################################################
  ## If exactly one qualitative covariate is included,
  ## compute derived alpha and cure fractions automatically
  ##########################################################
  
  if (compute_cure_if_one_factor) {
    
    detected <- detect_single_qualitative_covariate(
      data = fit$data,
      alpha_formula = fit$alpha_formula,
      beta_formula = fit$beta_formula,
      max_levels = qualitative_max_levels
    )
    
    if (detected$detected) {
      
      fit$alpha_by_level <- estimate_alpha_by_level_delta(
        fit = fit,
        conf_level = conf_level,
        qualitative_max_levels = qualitative_max_levels
      )
      
      fit$cure_marginal_by_level <- estimate_marginal_cure_one_factor_delta(
        fit = fit,
        conf_level = conf_level,
        qualitative_max_levels = qualitative_max_levels,
        rel_step = rel_step
      )
      
      fit$cure_cluster_by_level <- estimate_cluster_cure_one_factor_delta(
        fit = fit,
        conf_level = conf_level,
        qualitative_max_levels = qualitative_max_levels,
        rel_step = rel_step
      )
      
      if (!is.null(fit$alpha_by_level)) {
        
        alpha_tab <- fit$alpha_by_level[, c(
          "term", "type", "estimate", "SE",
          "CI_lower", "CI_upper", "z", "p_value"
        )]
        
        fit$parameter_table <- rbind(
          fit$parameter_table,
          alpha_tab
        )
      }
      
    } else {
      
      fit$cure_message <- detected$reason
    }
  }
  
  fit
}


############################################################
## 12. Updated print method
############################################################

print.dg_gamma_frailty <- function(x, digits = 4, ...) {
  
  cat("\nFlexible Gompertz shared Gamma frailty model\n")
  cat("--------------------------------------------------\n")
  cat("Log-likelihood:", round(x$logLik, digits), "\n")
  cat("AIC:", round(x$AIC, digits), "\n")
  cat("BIC:", round(x$BIC, digits), "\n")
  cat("BIC using number of clusters:", round(x$BIC_cluster, digits), "\n")
  cat("Theta:", round(x$theta, digits), "\n")
  cat("Number of observations:", x$nobs, "\n")
  cat("Number of clusters:", x$nclusters, "\n")
  cat("Convergence code:", x$convergence, "\n\n")
  
  cat("Parameter estimates\n")
  cat("--------------------------------------------------\n")
  
  tab <- x$parameter_table
  num_cols <- vapply(tab, is.numeric, logical(1))
  tab[num_cols] <- lapply(tab[num_cols], round, digits)
  print(tab, row.names = FALSE)
  
  if (!is.null(x$cure_marginal_by_level)) {
    
    cat("\nMarginal long-term fraction by level\n")
    cat("--------------------------------------------------\n")
    
    tab_cure <- x$cure_marginal_by_level
    num_cols <- vapply(tab_cure, is.numeric, logical(1))
    tab_cure[num_cols] <- lapply(tab_cure[num_cols], round, digits)
    print(tab_cure, row.names = FALSE)
  }
  
  if (!is.null(x$cure_cluster_by_level)) {
    
    cat("\nCluster-specific long-term fraction by level\n")
    cat("--------------------------------------------------\n")
    cat("Stored in: fit$cure_cluster_by_level\n")
    cat("Use head(fit$cure_cluster_by_level) to inspect.\n")
  }
  
  if (!is.null(x$cure_message)) {
    cat("\nNote:", x$cure_message, "\n")
  }
  
  invisible(x)
}


############################################################
## 12. Updated print method
############################################################

print.dg_gamma_frailty <- function(x, digits = 4, ...) {
  
  cat("\nFlexible Gompertz shared Gamma frailty model\n")
  cat("--------------------------------------------------\n")
  cat("Log-likelihood:", round(x$logLik, digits), "\n")
  cat("AIC:", round(x$AIC, digits), "\n")
  cat("BIC:", round(x$BIC, digits), "\n")
  cat("BIC using number of clusters:", round(x$BIC_cluster, digits), "\n")
  cat("Theta:", round(x$theta, digits), "\n")
  cat("Number of observations:", x$nobs, "\n")
  cat("Number of clusters:", x$nclusters, "\n")
  cat("Convergence code:", x$convergence, "\n\n")
  
  cat("Parameter estimates\n")
  cat("--------------------------------------------------\n")
  
  tab <- x$parameter_table
  num_cols <- vapply(tab, is.numeric, logical(1))
  tab[num_cols] <- lapply(tab[num_cols], round, digits)
  print(tab, row.names = FALSE)
  
  if (!is.null(x$cure_marginal_by_level)) {
    
    cat("\nMarginal long-term fraction by level\n")
    cat("--------------------------------------------------\n")
    
    tab_cure <- x$cure_marginal_by_level
    num_cols <- vapply(tab_cure, is.numeric, logical(1))
    tab_cure[num_cols] <- lapply(tab_cure[num_cols], round, digits)
    print(tab_cure, row.names = FALSE)
  }
  
  if (!is.null(x$cure_cluster_by_level)) {
    
    cat("\nCluster-specific long-term fraction by level\n")
    cat("--------------------------------------------------\n")
    cat("Stored in: fit$cure_cluster_by_level\n")
    cat("Use head(fit$cure_cluster_by_level) to inspect.\n")
  }
  
  if (!is.null(x$cure_message)) {
    cat("\nNote:", x$cure_message, "\n")
  }
  
  invisible(x)
}


############################################################
## 4. Prediction utilities
############################################################

get_new_matrices <- function(fit, newdata) {
  newdata <- as.data.frame(newdata)

  X_alpha_new <- model.matrix(fit$alpha_formula, data = newdata)
  X_beta_new  <- model.matrix(fit$beta_formula,  data = newdata)

  list(
    X_alpha = X_alpha_new,
    X_beta = X_beta_new
  )
}


predict_alpha_lambda <- function(fit, newdata) {
  mats <- get_new_matrices(fit, newdata)

  p_alpha <- ncol(fit$X_alpha)
  p_beta  <- ncol(fit$X_beta)

  par_alpha <- fit$par[seq_len(p_alpha)]
  par_beta  <- fit$par[p_alpha + seq_len(p_beta)]

  alpha <- drop(mats$X_alpha %*% par_alpha)
  lambda <- exp(drop(mats$X_beta %*% par_beta))

  data.frame(
    alpha = alpha,
    lambda = lambda,
    regime = ifelse(alpha < -fit$eps, "defective", "proper")
  )
}


predict_survival_dg_gamma_frailty <- function(fit,
                                              newdata,
                                              times,
                                              marginal = TRUE,
                                              frailty = 1) {
  mats <- get_new_matrices(fit, newdata)

  p_alpha <- ncol(fit$X_alpha)
  p_beta  <- ncol(fit$X_beta)

  par_alpha <- fit$par[seq_len(p_alpha)]
  par_beta  <- fit$par[p_alpha + seq_len(p_beta)]
  theta <- fit$theta

  alpha <- drop(mats$X_alpha %*% par_alpha)
  lambda <- exp(drop(mats$X_beta %*% par_beta))

  S <- matrix(NA_real_, nrow = length(times), ncol = nrow(newdata))

  for (i in seq_len(nrow(newdata))) {
    H_t <- gompertz_cumhaz(
      time = times,
      alpha = rep(alpha[i], length(times)),
      lambda = rep(lambda[i], length(times)),
      eps = fit$eps
    )

    if (marginal) {
      S[, i] <- (1 + theta * H_t)^(-1 / theta)
    } else {
      S[, i] <- exp(-frailty * H_t)
    }
  }

  colnames(S) <- paste0("profile_", seq_len(nrow(newdata)))

  data.frame(
    time = times,
    S
  )
}


predict_longterm_fraction <- function(fit,
                                      newdata,
                                      marginal = TRUE,
                                      frailty = 1) {
  mats <- get_new_matrices(fit, newdata)

  p_alpha <- ncol(fit$X_alpha)
  p_beta  <- ncol(fit$X_beta)

  par_alpha <- fit$par[seq_len(p_alpha)]
  par_beta  <- fit$par[p_alpha + seq_len(p_beta)]
  theta <- fit$theta

  alpha <- drop(mats$X_alpha %*% par_alpha)
  lambda <- exp(drop(mats$X_beta %*% par_beta))

  H_inf <- gompertz_Hinf(
    alpha = alpha,
    lambda = lambda,
    eps = fit$eps
  )

  if (marginal) {
    p_longterm <- ifelse(
      is.finite(H_inf),
      (1 + theta * H_inf)^(-1 / theta),
      0
    )
  } else {
    p_longterm <- ifelse(
      is.finite(H_inf),
      exp(-frailty * H_inf),
      0
    )
  }

  p_longterm
}


predict_rmst <- function(fit,
                         newdata,
                         tau,
                         marginal = TRUE,
                         frailty = 1) {
  mats <- get_new_matrices(fit, newdata)

  p_alpha <- ncol(fit$X_alpha)
  p_beta  <- ncol(fit$X_beta)

  par_alpha <- fit$par[seq_len(p_alpha)]
  par_beta  <- fit$par[p_alpha + seq_len(p_beta)]
  theta <- fit$theta

  alpha <- drop(mats$X_alpha %*% par_alpha)
  lambda <- exp(drop(mats$X_beta %*% par_beta))

  rmst <- numeric(nrow(newdata))

  for (i in seq_len(nrow(newdata))) {
    surv_fun <- function(t) {
      H_t <- gompertz_cumhaz(
        time = t,
        alpha = rep(alpha[i], length(t)),
        lambda = rep(lambda[i], length(t)),
        eps = fit$eps
      )

      if (marginal) {
        (1 + theta * H_t)^(-1 / theta)
      } else {
        exp(-frailty * H_t)
      }
    }

    rmst[i] <- integrate(
      surv_fun,
      lower = 0,
      upper = tau,
      rel.tol = 1e-8
    )$value
  }

  rmst
}


############################################################
## 5. Cluster frailty estimation
############################################################


############################################################
## PATCH: fix cluster frailty and cluster-specific cure output
## Run this AFTER source("01_dg_gamma_frailty_functions.R")
## and BEFORE fit_dg_gamma_frailty()
############################################################

estimate_cluster_frailty_given_par <- function(fit, par) {
  
  p_alpha <- ncol(fit$X_alpha)
  p_beta  <- ncol(fit$X_beta)
  
  par_alpha <- par[seq_len(p_alpha)]
  par_beta  <- par[p_alpha + seq_len(p_beta)]
  log_theta <- par[p_alpha + p_beta + 1]
  
  theta <- exp(log_theta)
  
  time_vec <- fit$data[[fit$time]]
  status_vec <- fit$data[[fit$status]]
  cluster_id <- fit$cluster_id
  
  parts <- dg_parts_flexible(
    time = time_vec,
    X_alpha = fit$X_alpha,
    X_beta = fit$X_beta,
    par_alpha = par_alpha,
    par_beta = par_beta,
    eps = fit$eps
  )
  
  D_j <- as.numeric(rowsum(status_vec, cluster_id, reorder = FALSE))
  A_j <- as.numeric(rowsum(parts$H, cluster_id, reorder = FALSE))
  
  a <- 1 / theta
  r <- 1 / theta
  
  post_shape <- a + D_j
  post_rate  <- r + A_j
  
  mu_j <- post_shape / post_rate
  var_u_j <- post_shape / (post_rate^2)
  
  out <- data.frame(
    cluster = fit$cluster_levels,
    D_j = D_j,
    A_j = A_j,
    post_shape = post_shape,
    post_rate = post_rate,
    mu_j = mu_j,
    var_u_j = var_u_j,
    u_hat = mu_j,
    row.names = NULL
  )
  
  cluster_num <- suppressWarnings(as.numeric(as.character(out$cluster)))
  
  if (all(is.finite(cluster_num))) {
    out <- out[order(cluster_num), ]
  } else {
    out <- out[order(out$cluster), ]
  }
  
  rownames(out) <- NULL
  
  out
}


estimate_cluster_frailty <- function(fit) {
  
  estimate_cluster_frailty_given_par(
    fit = fit,
    par = fit$par
  )
}


predict_cluster_cure_given_par <- function(fit, par, newdata) {
  
  mats <- get_new_matrices(fit, newdata)
  
  p_alpha <- ncol(fit$X_alpha)
  p_beta  <- ncol(fit$X_beta)
  
  par_alpha <- par[seq_len(p_alpha)]
  par_beta  <- par[p_alpha + seq_len(p_beta)]
  
  alpha <- as.numeric(mats$X_alpha %*% par_alpha)
  lambda <- exp(as.numeric(mats$X_beta %*% par_beta))
  
  H_inf <- gompertz_Hinf(
    alpha = alpha,
    lambda = lambda,
    eps = fit$eps
  )
  
  frailty_hat <- estimate_cluster_frailty_given_par(
    fit = fit,
    par = par
  )
  
  ## Safety check: keep compatibility with older function versions
  if (!"mu_j" %in% names(frailty_hat) && "u_hat" %in% names(frailty_hat)) {
    frailty_hat$mu_j <- frailty_hat$u_hat
  }
  
  if (!"u_hat" %in% names(frailty_hat) && "mu_j" %in% names(frailty_hat)) {
    frailty_hat$u_hat <- frailty_hat$mu_j
  }
  
  if (!"var_u_j" %in% names(frailty_hat)) {
    if (all(c("post_shape", "post_rate") %in% names(frailty_hat))) {
      frailty_hat$var_u_j <- frailty_hat$post_shape / (frailty_hat$post_rate^2)
    } else {
      frailty_hat$var_u_j <- NA_real_
    }
  }
  
  if (!"post_shape" %in% names(frailty_hat)) {
    frailty_hat$post_shape <- NA_real_
  }
  
  if (!"post_rate" %in% names(frailty_hat)) {
    frailty_hat$post_rate <- NA_real_
  }
  
  needed_cols <- c(
    "cluster",
    "D_j",
    "A_j",
    "post_shape",
    "post_rate",
    "mu_j",
    "var_u_j",
    "u_hat"
  )
  
  missing_cols <- setdiff(needed_cols, names(frailty_hat))
  
  if (length(missing_cols) > 0) {
    stop(
      "The following columns are still missing from frailty_hat: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  out <- expand.grid(
    cluster = frailty_hat$cluster,
    profile_id = seq_len(nrow(newdata)),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  
  out <- merge(
    out,
    frailty_hat[, needed_cols],
    by = "cluster",
    all.x = TRUE,
    sort = FALSE
  )
  
  out$alpha <- alpha[out$profile_id]
  out$lambda <- lambda[out$profile_id]
  out$H_inf <- H_inf[out$profile_id]
  
  out$regime <- ifelse(
    out$alpha < -fit$eps,
    "defective",
    "proper"
  )
  
  out$cure_fraction_cluster <- ifelse(
    is.finite(out$H_inf),
    exp(-out$mu_j * out$H_inf),
    0
  )
  
  profile_covariates <- newdata[out$profile_id, , drop = FALSE]
  names(profile_covariates) <- paste0("profile_", names(profile_covariates))
  
  out <- cbind(out, profile_covariates)
  
  cluster_num <- suppressWarnings(as.numeric(as.character(out$cluster)))
  
  if (all(is.finite(cluster_num))) {
    out <- out[order(cluster_num, out$profile_id), ]
  } else {
    out <- out[order(out$cluster, out$profile_id), ]
  }
  
  rownames(out) <- NULL
  
  out
}


############################################################
## 6. Parameter summary, including derived alpha profiles
############################################################

parameter_summary <- function(fit,
                              alpha_profiles = NULL,
                              alpha_profile_labels = NULL,
                              conf_level = 0.95) {
  if (is.null(fit$vcov)) {
    stop("fit$vcov is NULL. The covariance matrix is required for SE and CI.")
  }

  zcrit <- qnorm(1 - (1 - conf_level) / 2)

  par <- fit$par
  se <- fit$se

  base <- data.frame(
    term = names(par),
    type = "model_parameter",
    estimate = as.numeric(par),
    SE = as.numeric(se),
    CI_lower = as.numeric(par - zcrit * se),
    CI_upper = as.numeric(par + zcrit * se),
    z = as.numeric(par / se),
    p_value = as.numeric(2 * pnorm(-abs(par / se))),
    stringsAsFactors = FALSE
  )

  ## Add theta on the natural scale using the delta method.
  idx_theta <- which(names(par) == "log_theta")
  theta <- exp(par[idx_theta])
  se_theta <- as.numeric(theta * se[idx_theta])

  theta_row <- data.frame(
    term = "theta",
    type = "derived_parameter",
    estimate = as.numeric(theta),
    SE = se_theta,
    CI_lower = as.numeric(exp(par[idx_theta] - zcrit * se[idx_theta])),
    CI_upper = as.numeric(exp(par[idx_theta] + zcrit * se[idx_theta])),
    z = NA_real_,
    p_value = NA_real_,
    stringsAsFactors = FALSE
  )

  out <- rbind(base, theta_row)

  ## Add derived alpha values for user-specified covariate profiles.
  ## Example: alpha for group z = 1 at age_c = 0 is alpha_0 + alpha_z.
  if (!is.null(alpha_profiles)) {
    alpha_profiles <- as.data.frame(alpha_profiles)
    X_alpha_new <- model.matrix(fit$alpha_formula, data = alpha_profiles)

    p_total <- length(fit$par)
    p_alpha <- ncol(fit$X_alpha)

    L <- matrix(0, nrow = nrow(X_alpha_new), ncol = p_total)
    L[, seq_len(p_alpha)] <- X_alpha_new
    colnames(L) <- names(fit$par)

    est <- as.numeric(L %*% fit$par)
    se_der <- sqrt(pmax(diag(L %*% fit$vcov %*% t(L)), 0))

    if (is.null(alpha_profile_labels)) {
      alpha_profile_labels <- apply(
        alpha_profiles,
        1,
        function(x) paste(paste(names(x), x, sep = "="), collapse = ", ")
      )
      alpha_profile_labels <- paste0("alpha_profile: ", alpha_profile_labels)
    }

    derived_alpha <- data.frame(
      term = alpha_profile_labels,
      type = "derived_alpha",
      estimate = est,
      SE = se_der,
      CI_lower = est - zcrit * se_der,
      CI_upper = est + zcrit * se_der,
      z = est / se_der,
      p_value = 2 * pnorm(-abs(est / se_der)),
      stringsAsFactors = FALSE
    )

    out <- rbind(out, derived_alpha)
  }

  out
}


############################################################
## 7. Positive-definite covariance helper
############################################################

make_positive_definite <- function(Sigma, tol = 1e-8) {
  eig <- eigen(Sigma, symmetric = TRUE)
  values <- pmax(eig$values, tol)

  Sigma_pd <- eig$vectors %*% diag(values, nrow = length(values)) %*% t(eig$vectors)
  dimnames(Sigma_pd) <- dimnames(Sigma)

  Sigma_pd
}


############################################################
## 8. Cure fraction for fixed covariate profiles
############################################################

overall_cure_given_par <- function(fit, par, newdata) {
  mats <- get_new_matrices(fit, newdata)

  p_alpha <- ncol(fit$X_alpha)
  p_beta  <- ncol(fit$X_beta)

  par_alpha <- par[seq_len(p_alpha)]
  par_beta  <- par[p_alpha + seq_len(p_beta)]
  log_theta <- par[p_alpha + p_beta + 1]

  theta <- exp(log_theta)

  alpha <- drop(mats$X_alpha %*% par_alpha)
  lambda <- exp(drop(mats$X_beta %*% par_beta))

  H_inf <- gompertz_Hinf(
    alpha = alpha,
    lambda = lambda,
    eps = fit$eps
  )

  cure_fraction <- ifelse(
    is.finite(H_inf),
    (1 + theta * H_inf)^(-1 / theta),
    0
  )

  out <- data.frame(
    profile_id = seq_len(nrow(newdata)),
    alpha = alpha,
    lambda = lambda,
    theta = theta,
    H_inf = H_inf,
    regime = ifelse(alpha < -fit$eps, "defective", "proper"),
    cure_fraction = cure_fraction,
    stringsAsFactors = FALSE
  )

  profile_covariates <- as.data.frame(newdata)
  names(profile_covariates) <- paste0("profile_", names(profile_covariates))

  cbind(out, profile_covariates)
}


overall_cure_fraction_ci <- function(fit,
                                     newdata,
                                     B = 1000,
                                     conf_level = 0.95,
                                     seed = 123) {
  if (is.null(fit$vcov)) {
    stop("fit$vcov is NULL. The covariance matrix is required for bootstrap CIs.")
  }

  set.seed(seed)

  par_hat <- fit$par
  Sigma_hat <- make_positive_definite(fit$vcov)

  alpha_level <- 1 - conf_level
  lower_prob <- alpha_level / 2
  upper_prob <- 1 - alpha_level / 2

  point_est <- overall_cure_given_par(
    fit = fit,
    par = par_hat,
    newdata = newdata
  ) |>
    dplyr::rename(
      alpha_hat = alpha,
      lambda_hat = lambda,
      theta_hat = theta,
      H_inf_hat = H_inf,
      regime_hat = regime,
      cure_fraction_hat = cure_fraction
    )

  par_draws <- MASS::mvrnorm(
    n = B,
    mu = par_hat,
    Sigma = Sigma_hat
  )

  colnames(par_draws) <- names(par_hat)

  boot_list <- vector("list", B)

  for (b in seq_len(B)) {
    boot_list[[b]] <- tryCatch(
      {
        overall_cure_given_par(
          fit = fit,
          par = par_draws[b, ],
          newdata = newdata
        ) |>
          dplyr::mutate(boot_id = b) |>
          dplyr::select(boot_id, profile_id, cure_fraction)
      },
      error = function(e) NULL
    )
  }

  boot_dat <- dplyr::bind_rows(boot_list)

  if (nrow(boot_dat) == 0) {
    stop("All bootstrap replicates failed.")
  }

  boot_summary <- boot_dat |>
    dplyr::group_by(profile_id) |>
    dplyr::summarise(
      B_success = sum(is.finite(cure_fraction)),
      SE = stats::sd(cure_fraction, na.rm = TRUE),
      CI_lower = stats::quantile(cure_fraction, probs = lower_prob, na.rm = TRUE),
      CI_upper = stats::quantile(cure_fraction, probs = upper_prob, na.rm = TRUE),
      .groups = "drop"
    )

  out <- point_est |>
    dplyr::left_join(boot_summary, by = "profile_id") |>
    dplyr::mutate(
      cure_fraction_hat = pmin(pmax(cure_fraction_hat, 0), 1),
      CI_lower = pmin(pmax(CI_lower, 0), 1),
      CI_upper = pmin(pmax(CI_upper, 0), 1)
    )

  out
}


############################################################
## 9. Cluster-specific cure fractions with SE and 95% CI
############################################################

cluster_cure_given_par <- function(fit, par, newdata) {
  mats <- get_new_matrices(fit, newdata)

  p_alpha <- ncol(fit$X_alpha)
  p_beta  <- ncol(fit$X_beta)

  par_alpha <- par[seq_len(p_alpha)]
  par_beta  <- par[p_alpha + seq_len(p_beta)]

  alpha <- drop(mats$X_alpha %*% par_alpha)
  lambda <- exp(drop(mats$X_beta %*% par_beta))

  H_inf <- gompertz_Hinf(
    alpha = alpha,
    lambda = lambda,
    eps = fit$eps
  )

  frailty_hat <- estimate_cluster_frailty_given_par(
    fit = fit,
    par = par
  )

  out <- expand.grid(
    cluster = frailty_hat$cluster,
    profile_id = seq_len(nrow(newdata)),
    KEEP.OUT.ATTRS = FALSE
  ) |>
    tibble::as_tibble() |>
    dplyr::left_join(
      frailty_hat |>
        dplyr::select(cluster, u_hat, post_shape, post_rate),
      by = "cluster"
    ) |>
    dplyr::mutate(
      alpha = alpha[profile_id],
      lambda = lambda[profile_id],
      H_inf = H_inf[profile_id],
      regime = ifelse(alpha < -fit$eps, "defective", "proper"),
      cure_fraction = ifelse(
        is.finite(H_inf),
        exp(-u_hat * H_inf),
        0
      )
    )

  profile_covariates <- newdata[out$profile_id, , drop = FALSE] |>
    tibble::as_tibble() |>
    dplyr::rename_with(~ paste0("profile_", .x))

  dplyr::bind_cols(out, profile_covariates)
}


cluster_cure_fraction_ci <- function(fit,
                                     newdata,
                                     B = 1000,
                                     conf_level = 0.95,
                                     seed = 123) {
  if (is.null(fit$vcov)) {
    stop("fit$vcov is NULL. The covariance matrix is required for bootstrap CIs.")
  }

  set.seed(seed)

  par_hat <- fit$par
  Sigma_hat <- make_positive_definite(fit$vcov)

  alpha_level <- 1 - conf_level
  lower_prob <- alpha_level / 2
  upper_prob <- 1 - alpha_level / 2

  point_est <- cluster_cure_given_par(
    fit = fit,
    par = par_hat,
    newdata = newdata
  ) |>
    dplyr::rename(
      cure_fraction_hat = cure_fraction,
      u_hat_point = u_hat,
      alpha_hat = alpha,
      lambda_hat = lambda,
      H_inf_hat = H_inf,
      regime_hat = regime
    )

  par_draws <- MASS::mvrnorm(
    n = B,
    mu = par_hat,
    Sigma = Sigma_hat
  )

  colnames(par_draws) <- names(par_hat)

  boot_list <- vector("list", B)

  for (b in seq_len(B)) {
    boot_list[[b]] <- tryCatch(
      {
        cluster_cure_given_par(
          fit = fit,
          par = par_draws[b, ],
          newdata = newdata
        ) |>
          dplyr::mutate(boot_id = b) |>
          dplyr::select(
            boot_id,
            cluster,
            profile_id,
            cure_fraction
          )
      },
      error = function(e) NULL
    )
  }

  boot_dat <- dplyr::bind_rows(boot_list)

  if (nrow(boot_dat) == 0) {
    stop("All bootstrap replicates failed.")
  }

  boot_summary <- boot_dat |>
    dplyr::group_by(cluster, profile_id) |>
    dplyr::summarise(
      B_success = sum(is.finite(cure_fraction)),
      SE = stats::sd(cure_fraction, na.rm = TRUE),
      CI_lower = stats::quantile(cure_fraction, probs = lower_prob, na.rm = TRUE),
      CI_upper = stats::quantile(cure_fraction, probs = upper_prob, na.rm = TRUE),
      .groups = "drop"
    )

  out <- point_est |>
    dplyr::left_join(boot_summary, by = c("cluster", "profile_id")) |>
    dplyr::mutate(
      cure_fraction_hat = pmin(pmax(cure_fraction_hat, 0), 1),
      CI_lower = pmin(pmax(CI_lower, 0), 1),
      CI_upper = pmin(pmax(CI_upper, 0), 1)
    )

  out
}


############################################################
## 10. Simulation function
############################################################

simulate_dg_frailty_data <- function(n_cluster = 60,
                                     cluster_size = 30,
                                     theta = 0.60,
                                     alpha_par = c(-0.15, -0.08, 0.03),
                                     beta_par  = c(-1.70, 0.30, 0.15),
                                     censoring_max = 20,
                                     seed = 123) {
  set.seed(seed)

  cluster <- rep(seq_len(n_cluster), each = cluster_size)
  n <- length(cluster)

  z <- rbinom(n, size = 1, prob = 0.50)
  age_c <- rnorm(n, mean = 0, sd = 1)

  ## alpha depends on treatment group and an additional covariate.
  X_alpha <- model.matrix(~ z + age_c)

  ## beta also depends on treatment group and the additional covariate.
  X_beta <- model.matrix(~ z + age_c)

  alpha <- drop(X_alpha %*% alpha_par)
  lambda <- exp(drop(X_beta %*% beta_par))

  u_cluster <- rgamma(
    n_cluster,
    shape = 1 / theta,
    rate = 1 / theta
  )

  u <- u_cluster[cluster]

  H_inf <- gompertz_Hinf(
    alpha = alpha,
    lambda = lambda
  )

  e <- rexp(n)

  ## Event is possible for all individuals with alpha >= 0.
  ## For alpha < 0, some individuals are long-term survivors.
  event_possible <- e < u * H_inf

  T_event <- rep(Inf, n)
  idx_event <- which(event_possible)

  idx_zero <- idx_event[abs(alpha[idx_event]) < 1e-8]
  idx_nonzero <- setdiff(idx_event, idx_zero)

  ## Exponential limit
  T_event[idx_zero] <- e[idx_zero] / (u[idx_zero] * lambda[idx_zero])

  ## Gompertz inverse cumulative hazard
  T_event[idx_nonzero] <-
    log1p(
      alpha[idx_nonzero] *
        e[idx_nonzero] /
        (u[idx_nonzero] * lambda[idx_nonzero])
    ) / alpha[idx_nonzero]

  C <- runif(n, min = 1, max = censoring_max)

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
    true_u = u
  )
}






# Testing for cure fractions


test_equal_cure_fraction <- function(
    fit,
    group_var = "z",
    levels = c(0, 1),
    contrast = c("difference", "log_ratio"),
    vcov_mat = NULL,
    allow_cure_table_approx = FALSE
) {
  
  contrast <- match.arg(contrast)
  
  ## ------------------------------------------------------------
  ## 1. Check cure table
  ## ------------------------------------------------------------
  
  if (is.null(fit$cure_marginal_by_level)) {
    stop("fit$cure_marginal_by_level was not found.")
  }
  
  cure_tab <- fit$cure_marginal_by_level
  
  cure_tab_use <- cure_tab[
    cure_tab$variable == group_var & cure_tab$level %in% levels,
  ]
  
  cure_tab_use <- cure_tab_use[match(levels, cure_tab_use$level), ]
  
  if (nrow(cure_tab_use) != 2) {
    stop("Could not find exactly two group levels in fit$cure_marginal_by_level.")
  }
  
  if (any(cure_tab_use$regime != "defective")) {
    stop(
      "At least one group is not in the defective regime. ",
      "This test is defined here only when both groups are defective."
    )
  }
  
  p0_hat <- cure_tab_use$cure_fraction[1]
  p1_hat <- cure_tab_use$cure_fraction[2]
  
  ## ------------------------------------------------------------
  ## 2. Extract model parameters
  ## ------------------------------------------------------------
  
  if (is.null(fit$parameter_table)) {
    stop("fit$parameter_table was not found.")
  }
  
  pt <- fit$parameter_table
  model_pt <- pt[pt$type == "model_parameter", ]
  
  required_terms <- c(
    "alpha:(Intercept)",
    paste0("alpha:", group_var),
    "beta:(Intercept)",
    paste0("beta:", group_var),
    "log_theta"
  )
  
  missing_terms <- setdiff(required_terms, model_pt$term)
  
  if (length(missing_terms) > 0) {
    stop(
      "The following required terms were not found in fit$parameter_table: ",
      paste(missing_terms, collapse = ", ")
    )
  }
  
  est <- model_pt$estimate[match(required_terms, model_pt$term)]
  
  par <- c(
    alpha0 = unname(est[1]),
    alpha1 = unname(est[2]),
    beta0 = unname(est[3]),
    beta1 = unname(est[4]),
    log_theta = unname(est[5])
  )
  
  ## ------------------------------------------------------------
  ## 3. Function for marginal long-term event-free fractions
  ## ------------------------------------------------------------
  
  cure_fun <- function(par_vec) {
    
    alpha0 <- unname(par_vec["alpha0"])
    alpha1 <- unname(par_vec["alpha1"])
    beta0  <- unname(par_vec["beta0"])
    beta1  <- unname(par_vec["beta1"])
    theta  <- exp(unname(par_vec["log_theta"]))
    
    a0 <- alpha0
    a1 <- alpha0 + alpha1
    
    b0 <- exp(beta0)
    b1 <- exp(beta0 + beta1)
    
    if (a0 >= 0 || a1 >= 0) {
      return(c(
        p0 = NA_real_,
        p1 = NA_real_,
        difference = NA_real_,
        log_ratio = NA_real_
      ))
    }
    
    Hinf0 <- -b0 / a0
    Hinf1 <- -b1 / a1
    
    p0 <- (1 + theta * Hinf0)^(-1 / theta)
    p1 <- (1 + theta * Hinf1)^(-1 / theta)
    
    c(
      p0 = unname(p0),
      p1 = unname(p1),
      difference = unname(p1 - p0),
      log_ratio = unname(log(p1 / p0))
    )
  }
  
  cure_est <- cure_fun(par)
  
  ## Use the values already stored in fit$cure_marginal_by_level for reporting
  cure_est["p0"] <- p0_hat
  cure_est["p1"] <- p1_hat
  cure_est["difference"] <- p1_hat - p0_hat
  cure_est["log_ratio"] <- log(p1_hat / p0_hat)
  
  ## ------------------------------------------------------------
  ## 4. Find variance-covariance matrix
  ## ------------------------------------------------------------
  
  if (is.null(vcov_mat)) {
    
    possible_names <- c(
      "vcov",
      "vcov_mat",
      "vcov_matrix",
      "varcov",
      "cov",
      "cov_matrix"
    )
    
    for (nm in possible_names) {
      if (!is.null(fit[[nm]]) && is.matrix(fit[[nm]])) {
        vcov_mat <- fit[[nm]]
        break
      }
    }
    
    if (is.null(vcov_mat) && !is.null(fit$hessian)) {
      vcov_mat <- tryCatch(
        solve(fit$hessian),
        error = function(e) NULL
      )
    }
  }
  
  ## ------------------------------------------------------------
  ## 5. Delta method using full parameter covariance
  ## ------------------------------------------------------------
  
  if (!is.null(vcov_mat)) {
    
    if (!is.null(rownames(vcov_mat)) && all(required_terms %in% rownames(vcov_mat))) {
      
      vcov_use <- vcov_mat[required_terms, required_terms, drop = FALSE]
      
    } else {
      
      idx <- match(required_terms, model_pt$term)
      vcov_use <- vcov_mat[idx, idx, drop = FALSE]
    }
    
    rownames(vcov_use) <- colnames(vcov_use) <- names(par)
    
    if (!requireNamespace("numDeriv", quietly = TRUE)) {
      stop("Package 'numDeriv' is required. Please install it with install.packages('numDeriv').")
    }
    
    if (contrast == "difference") {
      
      est_contrast <- unname(cure_est["difference"])
      
      grad_contrast <- numDeriv::grad(
        func = function(x) {
          unname(cure_fun(x)["difference"])
        },
        x = par
      )
      
      se_contrast <- sqrt(
        as.numeric(t(grad_contrast) %*% vcov_use %*% grad_contrast)
      )
      
      ci <- est_contrast + c(-1, 1) * qnorm(0.975) * se_contrast
      
      z_stat <- est_contrast / se_contrast
      p_value <- 2 * pnorm(-abs(z_stat))
      
      out <- data.frame(
        contrast = "p1 - p0",
        level0 = levels[1],
        level1 = levels[2],
        p0 = p0_hat,
        p1 = p1_hat,
        estimate = est_contrast,
        SE = se_contrast,
        CI_lower = ci[1],
        CI_upper = ci[2],
        z = z_stat,
        p_value = p_value,
        method = "delta_method_from_model_parameters"
      )
      
    } else {
      
      est_contrast <- unname(cure_est["log_ratio"])
      
      grad_contrast <- numDeriv::grad(
        func = function(x) {
          unname(cure_fun(x)["log_ratio"])
        },
        x = par
      )
      
      se_log <- sqrt(
        as.numeric(t(grad_contrast) %*% vcov_use %*% grad_contrast)
      )
      
      ci_log <- est_contrast + c(-1, 1) * qnorm(0.975) * se_log
      
      z_stat <- est_contrast / se_log
      p_value <- 2 * pnorm(-abs(z_stat))
      
      out <- data.frame(
        contrast = "p1 / p0",
        level0 = levels[1],
        level1 = levels[2],
        p0 = p0_hat,
        p1 = p1_hat,
        estimate = exp(est_contrast),
        SE_log = se_log,
        CI_lower = exp(ci_log[1]),
        CI_upper = exp(ci_log[2]),
        z = z_stat,
        p_value = p_value,
        method = "delta_method_from_model_parameters"
      )
    }
    
    return(out)
  }
  
  ## ------------------------------------------------------------
  ## 6. Approximate method using only cure table SEs
  ## ------------------------------------------------------------
  
  if (!allow_cure_table_approx) {
    stop(
      "No variance-covariance matrix was found. ",
      "Provide vcov_mat = ... for the correct delta-method test. ",
      "Alternatively, set allow_cure_table_approx = TRUE to use an approximate test based only on the SEs in fit$cure_marginal_by_level."
    )
  }
  
  warning(
    "Using an approximate test based only on SEs from fit$cure_marginal_by_level. ",
    "This ignores covariance between p0 and p1."
  )
  
  se0 <- cure_tab_use$SE[1]
  se1 <- cure_tab_use$SE[2]
  
  if (contrast == "difference") {
    
    est_contrast <- p1_hat - p0_hat
    se_contrast <- sqrt(se0^2 + se1^2)
    ci <- est_contrast + c(-1, 1) * qnorm(0.975) * se_contrast
    z_stat <- est_contrast / se_contrast
    p_value <- 2 * pnorm(-abs(z_stat))
    
    out <- data.frame(
      contrast = "p1 - p0",
      level0 = levels[1],
      level1 = levels[2],
      p0 = p0_hat,
      p1 = p1_hat,
      estimate = est_contrast,
      SE = se_contrast,
      CI_lower = ci[1],
      CI_upper = ci[2],
      z = z_stat,
      p_value = p_value,
      method = "approx_from_cure_table_SEs_independence_assumption"
    )
    
  } else {
    
    est_log_ratio <- log(p1_hat / p0_hat)
    se_log <- sqrt((se0 / p0_hat)^2 + (se1 / p1_hat)^2)
    ci_log <- est_log_ratio + c(-1, 1) * qnorm(0.975) * se_log
    z_stat <- est_log_ratio / se_log
    p_value <- 2 * pnorm(-abs(z_stat))
    
    out <- data.frame(
      contrast = "p1 / p0",
      level0 = levels[1],
      level1 = levels[2],
      p0 = p0_hat,
      p1 = p1_hat,
      estimate = exp(est_log_ratio),
      SE_log = se_log,
      CI_lower = exp(ci_log[1]),
      CI_upper = exp(ci_log[2]),
      z = z_stat,
      p_value = p_value,
      method = "approx_from_cure_table_SEs_independence_assumption"
    )
  }
  
  return(out)
}





## Defective gompertz model (without frailty)


#===========================================================
# Main functions: Gompertz model 
#===========================================================

haz_gomp <- function(t, z, alpha0, alpha1, beta0, beta1) {
  a <- alpha0 + alpha1 * z
  b <- exp(beta0 + beta1 * z)
  b * exp(a * t)
}

surv_gomp <- function(t, z, alpha0, alpha1, beta0, beta1, eps = 1e-8) {
  a <- alpha0 + alpha1 * z
  b <- exp(beta0 + beta1 * z)
  
  S <- ifelse(
    abs(a) < eps,
    exp(-b * t),
    exp(-(b / a) * (exp(a * t) - 1))
  )
  
  return(S)
}

loglik_gomp_ind <- function(t, delta, z, alpha0, alpha1, beta0, beta1, eps = 1e-8) {
  a <- alpha0 + alpha1 * z
  b <- exp(beta0 + beta1 * z)
  
  ll <- ifelse(
    abs(a) < eps,
    delta * log(b) - b * t,
    delta * (log(b) + a * t) - (b / a) * (exp(a * t) - 1)
  )
  
  return(ll)
}

#===========================================================
# Log-likelihood function
#===========================================================

negloglik_gomp <- function(par, t, delta, z) {
  alpha0 <- par[1]
  alpha1 <- par[2]
  beta0  <- par[3]
  beta1  <- par[4]
  
  ll <- loglik_gomp_ind(
    t = t,
    delta = delta,
    z = z,
    alpha0 = alpha0,
    alpha1 = alpha1,
    beta0 = beta0,
    beta1 = beta1
  )
  
  
  if (any(!is.finite(ll))) return(1e10)
  
  return(-sum(ll))
}







fit_gompertz_regression <- function(t, delta, z,
                                    init = c(alpha0 = 0.01, alpha1 = 0.00,
                                             beta0 = -2.00, beta1 = 0.00),
                                    method = "BFGS",
                                    maxit = 5000,
                                    reltol = 1e-10,
                                    eps = 1e-8) {
  
  #-----------------------------------------
  # log-likelihood
  #-----------------------------------------
  loglik_gomp_ind <- function(t, delta, z, alpha0, alpha1, beta0, beta1, eps = 1e-8) {
    a <- alpha0 + alpha1 * z
    b <- exp(beta0 + beta1 * z)
    
    ll <- ifelse(
      abs(a) < eps,
      delta * log(b) - b * t,
      delta * (log(b) + a * t) - (b / a) * (exp(a * t) - 1)
    )
    
    return(ll)
  }
  
  #-----------------------------------------
  # log-likelihood
  #-----------------------------------------
  negloglik_gomp <- function(par, t, delta, z, eps = 1e-8) {
    alpha0 <- par[1]
    alpha1 <- par[2]
    beta0  <- par[3]
    beta1  <- par[4]
    
    ll <- loglik_gomp_ind(
      t = t,
      delta = delta,
      z = z,
      alpha0 = alpha0,
      alpha1 = alpha1,
      beta0 = beta0,
      beta1 = beta1,
      eps = eps
    )
    
    if (any(!is.finite(ll))) return(1e10)
    
    return(-sum(ll))
  }
  
  #-----------------------------------------
  # Fit model
  #-----------------------------------------
  fit <- optim(
    par = init,
    fn = negloglik_gomp,
    t = t,
    delta = delta,
    z = z,
    eps = eps,
    method = method,
    hessian = TRUE,
    control = list(maxit = maxit, reltol = reltol)
  )
  
  #-----------------------------------------
  # Basic summaries
  #-----------------------------------------
  est <- fit$par
  logLik_val <- -fit$value
  k <- length(est)
  n <- length(t)
  
  #-----------------------------------------
  # Variance-covariance matrix
  #-----------------------------------------
  vcov_mat <- tryCatch(
    solve(fit$hessian),
    error = function(e) {
      warning("Hessian could not be inverted. Returning NA matrix.")
      matrix(NA_real_, nrow = k, ncol = k)
    }
  )
  
  rownames(vcov_mat) <- names(est)
  colnames(vcov_mat) <- names(est)
  
  #-----------------------------------------
  # Standard errors and confidence intervals
  #-----------------------------------------
  se <- sqrt(diag(vcov_mat))
  
  lower <- est - 1.96 * se
  upper <- est + 1.96 * se
  
  results_table <- data.frame(
    Parameter = names(est),
    Estimate = as.numeric(est),
    SE = as.numeric(se),
    Lower95 = as.numeric(lower),
    Upper95 = as.numeric(upper),
    row.names = NULL
  )
  
  #-----------------------------------------
  # Information criteria
  #-----------------------------------------
  AIC_val <- -2 * logLik_val + 2 * k
  BIC_val <- -2 * logLik_val + log(n) * k
  
  fit_stats <- data.frame(
    logLik = logLik_val,
    AIC = AIC_val,
    BIC = BIC_val,
    n = n,
    npar = k,
    convergence = fit$convergence
  )
  
  #-----------------------------------------
  # Return object
  #-----------------------------------------
  out <- list(
    coefficients = est,
    vcov = vcov_mat,
    summary = results_table,
    fit_stats = fit_stats,
    logLik = logLik_val,
    AIC = AIC_val,
    BIC = BIC_val,
    optim = fit
  )
  
  class(out) <- "gompertz_regression_fit"
  return(out)
}





###############################
### Summarize the estimates ###
###############################

summarize_gompertz_with_cure <- function(fit, conf_level = 0.95, bound_ci = TRUE) {
  #----------------------------------------------------------
  # Checks
  #----------------------------------------------------------
  if (is.null(fit$coefficients) || is.null(fit$vcov)) {
    stop("The fitted object must contain 'coefficients' and 'vcov'.")
  }
  
  est <- fit$coefficients
  vcov_mat <- fit$vcov
  
  needed <- c("alpha0", "alpha1", "beta0", "beta1")
  if (!all(needed %in% names(est))) {
    stop("The coefficient vector must contain: alpha0, alpha1, beta0, beta1.")
  }
  
  zcrit <- qnorm(1 - (1 - conf_level) / 2)
  
  #----------------------------------------------------------
  # Parameter summary
  #----------------------------------------------------------
  par_est <- est[needed]
  par_se  <- sqrt(diag(vcov_mat[needed, needed]))
  par_low <- par_est - zcrit * par_se
  par_up  <- par_est + zcrit * par_se
  
  param_table <- data.frame(
    Parameter = needed,
    Estimate  = as.numeric(par_est),
    SE        = as.numeric(par_se),
    Lower95   = as.numeric(par_low),
    Upper95   = as.numeric(par_up),
    row.names = NULL
  )
  
  #----------------------------------------------------------
  # Internal function for cure fraction by group
  #----------------------------------------------------------
  cure_one_group <- function(z, label) {
    a <- est["alpha0"] + est["alpha1"] * z
    eta_b <- est["beta0"] + est["beta1"] * z
    b <- exp(eta_b)
    
    # Cure fraction only exists in defective regime
    if (a >= 0) {
      return(data.frame(
        Parameter = label,
        Estimate  = NA_real_,
        SE        = NA_real_,
        Lower95   = NA_real_,
        Upper95   = NA_real_,
        row.names = NULL
      ))
    }
    
    # p(z) = exp(b/a)
    p <- exp(b / a)
    
    # Gradient wrt (alpha0, alpha1, beta0, beta1)
    dp_da   <- p * (-b / a^2)
    dp_deta <- p * (b / a)
    
    grad <- c(
      alpha0 = dp_da,
      alpha1 = dp_da * z,
      beta0  = dp_deta,
      beta1  = dp_deta * z
    )
    
    var_p <- as.numeric(t(grad) %*% vcov_mat[needed, needed] %*% grad)
    
    if (!is.finite(var_p) || var_p < 0) {
      se_p <- NA_real_
      low  <- NA_real_
      up   <- NA_real_
    } else {
      se_p <- sqrt(var_p)
      low  <- p - zcrit * se_p
      up   <- p + zcrit * se_p
      
      if (bound_ci) {
        low <- max(0, low)
        up  <- min(1, up)
      }
    }
    
    data.frame(
      Parameter = label,
      Estimate  = p,
      SE        = se_p,
      Lower95   = low,
      Upper95   = up,
      row.names = NULL
    )
  }
  
  cure_table <- rbind(
    cure_one_group(z = 0, label = "p0"),
    cure_one_group(z = 1, label = "p1")
  )
  
  #----------------------------------------------------------
  # Combined summary table
  #----------------------------------------------------------
  summary_table <- rbind(param_table, cure_table)
  
  #----------------------------------------------------------
  # Fit statistics
  #----------------------------------------------------------
  fit_stats <- data.frame(
    logLik = fit$logLik,
    AIC    = fit$AIC
  )
  
  #----------------------------------------------------------
  # Return
  #----------------------------------------------------------
  out <- list(
    summary = summary_table,
    fit_stats = fit_stats
  )
  
  return(out)
}





###########################
# Contrast (cure fraction)
###########################

test_equal_cure_fraction_gompertz <- function(
    res_final,
    fit_gomp = NULL,
    vcov_mat = NULL,
    contrast = c("difference", "log_ratio"),
    allow_summary_approx = FALSE
) {
  
  contrast <- match.arg(contrast)
  
  ## ------------------------------------------------------------
  ## 1. Extract model parameters
  ## ------------------------------------------------------------
  
  if (!is.null(fit_gomp) && !is.null(fit_gomp$coefficients)) {
    
    par <- fit_gomp$coefficients[c("alpha0", "alpha1", "beta0", "beta1")]
    
  } else {
    
    if (is.null(res_final$summary)) {
      stop("res_final$summary was not found.")
    }
    
    tab <- res_final$summary
    
    required_pars <- c("alpha0", "alpha1", "beta0", "beta1")
    
    if (!all(required_pars %in% tab$Parameter)) {
      stop("Could not find alpha0, alpha1, beta0, and beta1 in res_final$summary.")
    }
    
    par <- tab$Estimate[match(required_pars, tab$Parameter)]
    names(par) <- required_pars
  }
  
  par <- c(
    alpha0 = unname(par["alpha0"]),
    alpha1 = unname(par["alpha1"]),
    beta0  = unname(par["beta0"]),
    beta1  = unname(par["beta1"])
  )
  
  ## ------------------------------------------------------------
  ## 2. Function for marginal long-term event-free fractions
  ## ------------------------------------------------------------
  
  cure_fun <- function(par_vec) {
    
    alpha0 <- unname(par_vec["alpha0"])
    alpha1 <- unname(par_vec["alpha1"])
    beta0  <- unname(par_vec["beta0"])
    beta1  <- unname(par_vec["beta1"])
    
    a0 <- alpha0
    a1 <- alpha0 + alpha1
    
    b0 <- exp(beta0)
    b1 <- exp(beta0 + beta1)
    
    if (a0 >= 0 || a1 >= 0) {
      return(c(
        p0 = NA_real_,
        p1 = NA_real_,
        difference = NA_real_,
        log_ratio = NA_real_
      ))
    }
    
    p0 <- exp(b0 / a0)
    p1 <- exp(b1 / a1)
    
    c(
      p0 = unname(p0),
      p1 = unname(p1),
      difference = unname(p1 - p0),
      log_ratio = unname(log(p1 / p0))
    )
  }
  
  cure_est <- cure_fun(par)
  
  if (any(is.na(cure_est))) {
    stop(
      "At least one group is not in the defective regime. ",
      "This test is defined only when both group-specific shape parameters are negative."
    )
  }
  
  ## ------------------------------------------------------------
  ## 3. Use p0 and p1 from res_final$summary for reporting
  ## ------------------------------------------------------------
  
  if (is.null(res_final$summary)) {
    stop("res_final$summary was not found.")
  }
  
  tab <- res_final$summary
  
  if (all(c("p0", "p1") %in% tab$Parameter)) {
    
    p0_hat <- tab$Estimate[tab$Parameter == "p0"]
    p1_hat <- tab$Estimate[tab$Parameter == "p1"]
    
  } else {
    
    p0_hat <- cure_est["p0"]
    p1_hat <- cure_est["p1"]
  }
  
  cure_est["p0"] <- p0_hat
  cure_est["p1"] <- p1_hat
  cure_est["difference"] <- p1_hat - p0_hat
  cure_est["log_ratio"] <- log(p1_hat / p0_hat)
  
  ## ------------------------------------------------------------
  ## 4. Extract or find variance-covariance matrix
  ## ------------------------------------------------------------
  
  if (is.null(vcov_mat)) {
    
    possible_vcov_names <- c(
      "vcov",
      "vcov_mat",
      "vcov_matrix",
      "varcov",
      "cov",
      "cov_matrix"
    )
    
    if (!is.null(fit_gomp)) {
      for (nm in possible_vcov_names) {
        if (!is.null(fit_gomp[[nm]]) && is.matrix(fit_gomp[[nm]])) {
          vcov_mat <- fit_gomp[[nm]]
          break
        }
      }
      
      if (is.null(vcov_mat) && !is.null(fit_gomp$hessian)) {
        vcov_mat <- tryCatch(
          solve(fit_gomp$hessian),
          error = function(e) NULL
        )
      }
    }
    
    if (is.null(vcov_mat) && !is.null(res_final)) {
      for (nm in possible_vcov_names) {
        if (!is.null(res_final[[nm]]) && is.matrix(res_final[[nm]])) {
          vcov_mat <- res_final[[nm]]
          break
        }
      }
    }
  }
  
  ## ------------------------------------------------------------
  ## 5. Delta method using full parameter covariance matrix
  ## ------------------------------------------------------------
  
  if (!is.null(vcov_mat)) {
    
    required_pars <- c("alpha0", "alpha1", "beta0", "beta1")
    
    if (!is.null(rownames(vcov_mat)) && all(required_pars %in% rownames(vcov_mat))) {
      
      vcov_use <- vcov_mat[required_pars, required_pars, drop = FALSE]
      
    } else {
      
      vcov_use <- vcov_mat[seq_along(required_pars), seq_along(required_pars), drop = FALSE]
    }
    
    rownames(vcov_use) <- colnames(vcov_use) <- required_pars
    
    if (!requireNamespace("numDeriv", quietly = TRUE)) {
      stop("Package 'numDeriv' is required. Please install it with install.packages('numDeriv').")
    }
    
    if (contrast == "difference") {
      
      est_contrast <- unname(cure_est["difference"])
      
      grad_contrast <- numDeriv::grad(
        func = function(x) {
          unname(cure_fun(x)["difference"])
        },
        x = par
      )
      
      se_contrast <- sqrt(
        as.numeric(t(grad_contrast) %*% vcov_use %*% grad_contrast)
      )
      
      ci <- est_contrast + c(-1, 1) * qnorm(0.975) * se_contrast
      
      z_stat <- est_contrast / se_contrast
      p_value <- 2 * pnorm(-abs(z_stat))
      
      out <- data.frame(
        contrast = "p1 - p0",
        p0 = unname(p0_hat),
        p1 = unname(p1_hat),
        estimate = unname(est_contrast),
        SE = unname(se_contrast),
        CI_lower = unname(ci[1]),
        CI_upper = unname(ci[2]),
        z = unname(z_stat),
        p_value = unname(p_value),
        method = "delta_method_from_model_parameters"
      )
      
    } else {
      
      est_contrast <- unname(cure_est["log_ratio"])
      
      grad_contrast <- numDeriv::grad(
        func = function(x) {
          unname(cure_fun(x)["log_ratio"])
        },
        x = par
      )
      
      se_log <- sqrt(
        as.numeric(t(grad_contrast) %*% vcov_use %*% grad_contrast)
      )
      
      ci_log <- est_contrast + c(-1, 1) * qnorm(0.975) * se_log
      
      z_stat <- est_contrast / se_log
      p_value <- 2 * pnorm(-abs(z_stat))
      
      out <- data.frame(
        contrast = "p1 / p0",
        p0 = unname(p0_hat),
        p1 = unname(p1_hat),
        estimate = unname(exp(est_contrast)),
        SE_log = unname(se_log),
        CI_lower = unname(exp(ci_log[1])),
        CI_upper = unname(exp(ci_log[2])),
        z = unname(z_stat),
        p_value = unname(p_value),
        method = "delta_method_from_model_parameters"
      )
    }
    
    return(out)
  }
  
  ## ------------------------------------------------------------
  ## 6. Approximate method using only SEs for p0 and p1
  ## ------------------------------------------------------------
  
  if (!allow_summary_approx) {
    stop(
      "No variance-covariance matrix was found. ",
      "Provide vcov_mat = ... for the correct delta-method test, ",
      "or set allow_summary_approx = TRUE to use an approximation based only on the SEs of p0 and p1."
    )
  }
  
  warning(
    "Using an approximate test based only on SEs of p0 and p1. ",
    "This ignores covariance between p0 and p1."
  )
  
  if (!all(c("p0", "p1") %in% tab$Parameter)) {
    stop("p0 and p1 were not found in res_final$summary.")
  }
  
  se0 <- tab$SE[tab$Parameter == "p0"]
  se1 <- tab$SE[tab$Parameter == "p1"]
  
  if (contrast == "difference") {
    
    est_contrast <- p1_hat - p0_hat
    se_contrast <- sqrt(se0^2 + se1^2)
    ci <- est_contrast + c(-1, 1) * qnorm(0.975) * se_contrast
    z_stat <- est_contrast / se_contrast
    p_value <- 2 * pnorm(-abs(z_stat))
    
    out <- data.frame(
      contrast = "p1 - p0",
      p0 = unname(p0_hat),
      p1 = unname(p1_hat),
      estimate = unname(est_contrast),
      SE = unname(se_contrast),
      CI_lower = unname(ci[1]),
      CI_upper = unname(ci[2]),
      z = unname(z_stat),
      p_value = unname(p_value),
      method = "approx_from_summary_SEs_independence_assumption"
    )
    
  } else {
    
    est_log_ratio <- log(p1_hat / p0_hat)
    se_log <- sqrt((se0 / p0_hat)^2 + (se1 / p1_hat)^2)
    ci_log <- est_log_ratio + c(-1, 1) * qnorm(0.975) * se_log
    z_stat <- est_log_ratio / se_log
    p_value <- 2 * pnorm(-abs(z_stat))
    
    out <- data.frame(
      contrast = "p1 / p0",
      p0 = unname(p0_hat),
      p1 = unname(p1_hat),
      estimate = unname(exp(est_log_ratio)),
      SE_log = unname(se_log),
      CI_lower = unname(exp(ci_log[1])),
      CI_upper = unname(exp(ci_log[2])),
      z = unname(z_stat),
      p_value = unname(p_value),
      method = "approx_from_summary_SEs_independence_assumption"
    )
  }
  
  return(out)
}
