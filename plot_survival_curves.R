library(dplyr)
library(tidyr)
library(ggplot2)

## Scenario definitions
regime_scenarios <- dplyr::tibble(
  regime_id = c("PP", "DD", "DP"),
  regime_label = c(
    "Proper/proper",
    "Defective/defective",
    "Proper/defective"
  ),
  alpha_0 = c( 0.15, -0.171,  0.15),
  alpha_z = c( 0.10, -0.153, -0.45),
  alpha_w = c( 0.000,  0.000,  0.000),
  beta_0  = c(-1.720, -1.720, -1.720),
  beta_z  = c(-0.335,  0.335,  0.500),
  beta_w  = c( 0.000,  0.000,  0.000)
)

## User choices
theta_values <- c(0.02, 0.25, 0.50, 0.75, 1.00)

frailty_dist_plot <- "gamma"
## Options: "gamma", "lognormal", "invgauss"

time_grid <- seq(0, 22, by = 0.05)

## Gompertz cumulative hazard
gompertz_H <- function(t, a, b, eps = 1e-8) {
  if (abs(a) < eps) {
    b * t
  } else {
    (b / a) * (exp(a * t) - 1)
  }
}

## H(infinity), used only to compute the long-term event-free fraction
gompertz_Hinf <- function(a, b) {
  if (a < 0) {
    -b / a
  } else {
    Inf
  }
}

## Laplace transform for one value of s and theta
laplace_frailty_one <- function(s, theta, dist = c("gamma", "lognormal", "invgauss")) {
  
  dist <- match.arg(dist)
  
  if (!is.finite(s)) {
    return(0)
  }
  
  if (s == 0) {
    return(1)
  }
  
  if (dist == "gamma") {
    return((1 + theta * s)^(-1 / theta))
  }
  
  if (dist == "invgauss") {
    return(exp((1 / theta) * (1 - sqrt(1 + 2 * theta * s))))
  }
  
  if (dist == "lognormal") {
    
    sigma2 <- log(1 + theta)
    mu <- -0.5 * sigma2
    sigma <- sqrt(sigma2)
    
    out <- integrate(
      f = function(x) {
        exp(-s * exp(mu + sigma * x)) * dnorm(x)
      },
      lower = -Inf,
      upper = Inf,
      rel.tol = 1e-8
    )$value
    
    return(out)
  }
}



## Build survival curves for all theta values
curve_dat <- regime_scenarios %>%
  tidyr::crossing(
    theta = theta_values,
    z = c(0, 1),
    time = time_grid
  ) %>%
  mutate(
    
    regime_label = factor(
      regime_label,
      levels = c(
        "Proper/proper",
        "Defective/defective",
        "Proper/defective"
      )
    ),
    
    w = 0,
    a = alpha_0 + alpha_z * z + alpha_w * w,
    b = exp(beta_0 + beta_z * z + beta_w * w),
    H = mapply(gompertz_H, t = time, a = a, b = b),
    survival = mapply(
      laplace_frailty_one,
      s = H,
      theta = theta,
      MoreArgs = list(dist = frailty_dist_plot)
    ),
    group = ifelse(z == 0, "x = 0", "x = 1"),
    regime_group = ifelse(a < 0, "Defective", "Proper"),
    theta_label = factor(
      paste0("theta == ", theta),
      levels = paste0("theta == ", theta_values)
    )
  )

## Long-term event-free fractions for all theta values
p_dat <- regime_scenarios %>%
  tidyr::crossing(
    theta = theta_values,
    z = c(0, 1)
  ) %>%
  mutate(
    
    regime_label = factor(
      regime_label,
      levels = c(
        "Proper/proper",
        "Defective/defective",
        "Proper/defective"
      )
    ),
    
    w = 0,
    a = alpha_0 + alpha_z * z + alpha_w * w,
    b = exp(beta_0 + beta_z * z + beta_w * w),
    H_inf = mapply(gompertz_Hinf, a = a, b = b),
    p_longterm = mapply(
      laplace_frailty_one,
      s = H_inf,
      theta = theta,
      MoreArgs = list(dist = frailty_dist_plot)
    ),
    group = ifelse(z == 0, "x = 0", "x = 1"),
    regime_group = ifelse(a < 0, "Defective", "Proper"),
    theta_label = factor(
      paste0("theta == ", theta),
      levels = paste0("theta == ", theta_values)
    )
  )

## Single figure varying theta
p <- ggplot(curve_dat, aes(x = time, y = survival, color = group, linetype = group)) +
  geom_line(linewidth = 1.0) +
  geom_hline(
    data = p_dat,
    aes(yintercept = p_longterm, color = group),
    linetype = "dotted",
    linewidth = 0.5,
    alpha = 0.75
  ) +
  facet_grid(
    theta_label ~ regime_label,
    labeller = labeller(theta_label = label_parsed)
  ) +
  scale_linetype_manual(
    values = c("x = 0" = "solid", "x = 1" = "dashed")
  ) +
  labs(
    x = "Time",
    y = "Marginal survival probability",
    color = "Group",
    linetype = "Group"
    #title = "Marginal survival curves by regime scenario and frailty variance"
  ) +
  theme_bw(base_size = 20) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

p

ggsave(
  filename = "survival_curves_by_regime_and_theta.pdf",
  plot = p,
  width = 12,
  height = 12,
  units = "in"
)
