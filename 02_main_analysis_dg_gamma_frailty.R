############################################################
## 02_main_analysis_dg_gamma_frailty.R
##
## Main analysis script for the flexible Gompertz shared Gamma
## frailty model with long-term survivor fractions.
##
## This script:
##   1. Fit the proposed model to real dataset
##   2. Creates simple descriptive summaries by cluster
##   3. Plots Kaplan-Meier curves by cluster and overall by group
##   4. Fits the flexible Gompertz shared Gamma frailty model and alternative models
##   5. Produces parameter estimates
##   6. Estimates overall cure fractions with SE and 95% CI
##   7. Estimates cluster-specific cure fractions with SE and 95% CI
##
## Before running:
##   Put these files and residuals.R and 01_dg_gamma_frailty_functions.R in the same folder.
############################################################

rm(list = ls())

############################################################
## 1. Packages and functions
############################################################

required_packages <- c(
  "dplyr",
  "tidyr",
  "tibble",
  "ggplot2",
  "survival",
  "MASS",
  "tidyselect",
  "janitor",
  "tidyverse",
  "readxl",
  "survminer",
  "nortest",
  "janitor"
)

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(paste0("Package '", pkg, "' is required but is not installed."))
  }
}


library(tidyverse)
library(janitor)
library(readxl)
library(survival)
library(survminer)
library(dplyr)
library(ggplot2)
library(extrafrail)
library(survival)
library(nortest)
library(tidyr)
library(tidyselect)

source("residuals.R")
source("01_dg_gamma_frailty_functions.R")

###########################
### Colorrectal dataset ###
###########################

df <- read_excel("dataset_colorrectal_clean_10-12-23.xlsx") %>% 
  clean_names() 

dim(df)


dat_sim<-df %>% filter(dtdiag < as.Date("2018-01-01 UTC") & time_years>0) %>%
  mutate(
    sexo=as.factor(ifelse(sexo==1,"M","F")),
    ecgrup=as.factor(ecgrup),
    ecgrup_cat=ifelse( (ecgrup=="I" | ecgrup=="II"),"I or II","III or IV"),
    cluster=drs,
    status=status_cancer_specific,
    time=time_years,
    x1=quimio,
    x2=radio,
    x3=idade,
    x4=ifelse( (quimio==1 & radio==1),1,0),
    z=ifelse(x4==1,0,1)
  ) %>% filter(!(status_cancer_specific == 0 & time_years < 0.5)) %>% 
dplyr::select(time,status,sexo,ecgrup,ecgrup_cat,x1,x2,age_c=x3,x4,z,cluster=rras)


print(table(dat_sim$status))
print(mean(dat_sim$status))
print(length(unique(dat_sim$cluster)))


######################################
##K-M: Group, Sex and Clinical stage##
######################################

km <- survfit(
  Surv(time, status) ~ z,
  data = dat_sim
)


p_km <- ggsurvplot(
  km,
  data = dat_sim,
  conf.int = FALSE,
  pval = TRUE,
  pval.method = TRUE,
  censor=FALSE,
  pval.coord = c(0, 0.08),
  pval.method.coord = c(0, 0.14),
  break.time.by = 2,
  xlim=c(0,22),
  xlab = "Time (years)",
  ylab = "Survival function",
  legend.title = "Chemotherapy+Radiotherapy",
  legend.labs = c("Yes", "No"),
  palette = c("#2E75B6", "#C00000"),
  linetype = c("solid", "dashed"),
  size = 1.2,
  risk.table = FALSE,
  ggtheme = theme_bw(base_size = 20)
)

## Put legend on top
p_km$plot <- p_km$plot +
  theme(
    legend.position = "top",
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 20)
  ) +
  labs(
    title = NULL
  )

p_km


# ggsave(
#   filename = "Kaplan_Meier_application_with_log_rank.pdf",
#   plot = p_km$plot,
#   width = 9,
#   height = 7,
#   units = "in"
# )


#######
# Sex #
#######


km_sex <- survfit(
  Surv(time, status) ~ sexo,
  data = dat_sim
)


p_km_sex <- ggsurvplot(
  km_sex,
  data = dat_sim,
  conf.int = FALSE,
  pval = TRUE,
  pval.method = TRUE,
  censor=FALSE,
  pval.coord = c(0, 0.08),
  pval.method.coord = c(0, 0.14),
  break.time.by = 2,
 xlim=c(0,22),
  xlab = "Time (years)",
  ylab = "Survival function",
  legend.title = "Sex",
  legend.labs = c("Female", "Male"),
  palette = c("#2E75B6", "#C00000"),
  linetype = c("solid", "dashed"),
  size = 1.2,
  risk.table = FALSE,
  ggtheme = theme_bw(base_size = 20)
)

## Put legend on top
p_km_sex$plot <- p_km_sex$plot +
  theme(
    legend.position = "top",
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 20)
  ) +
  labs(
    title = NULL
  )

p_km_sex


# ggsave(
#   filename = "km_curve_by_sex.pdf",
#   plot = p_km_sex$plot,
#   width = 9,
#   height = 7,
#   units = "in"
# )


# Clinical stage

km <- survfit(
  Surv(time, status) ~ecgrup_cat ,
  data = dat_sim
)


p_km <- ggsurvplot(
  km,
  data = dat_sim,
  conf.int = FALSE,
  pval = TRUE,
  pval.method = TRUE,
  censor=FALSE,
  pval.coord = c(0, 0.08),
  pval.method.coord = c(0, 0.14),
  break.time.by = 2,
  xlim=c(0,22),
  xlab = "Time (years)",
  ylab = "Survival function",
  legend.title = "Clinical stage",
  legend.labs = c("I or II", "III or IV"),
  palette = c("#2E75B6", "#C00000"),
  linetype = c("solid", "dashed"),
  size = 1.2,
  risk.table = FALSE,
  ggtheme = theme_bw(base_size = 20)
)

## Put legend on top
p_km$plot <- p_km$plot +
  theme(
    legend.position = "top",
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 20)
  ) +
  labs(
    title = NULL
  )

p_km


# ggsave(
#   filename = "km_curve_by_clinical_stage.pdf",
#   plot = p_km$plot,
#   width = 9,
#   height = 7,
#   units = "in"
# )

############################################################
## 3. Simple descriptive summaries by cluster
############################################################


km=survfit(Surv(time, status) ~ z,data = dat_sim)

km_sum <- summary(km, times = c(1, 5, 10,20))
surv_rates <- data.frame(
  Time = km_sum$time,
  Group = gsub("z=", "", km_sum$strata),
  Survival = km_sum$surv,
  Lower95 = km_sum$lower,
  Upper95 = km_sum$upper
)

surv_rates



dat_desc <- dat_sim |>
  dplyr::mutate(
    cluster = factor(cluster),
    status_label = factor(
      status,
      levels = c(0, 1),
      labels = c("Censored", "Event")
    ),
    z_label = factor(
      z,
      levels = c(0, 1),
      labels = c("z = 0", "z = 1")
    )
  )

## Cluster-level numerical summary
cluster_summary <- dat_desc |>
  dplyr::group_by(cluster) |>
  dplyr::summarise(
    n = dplyr::n(),
    n_events = sum(status == 1),
    n_censored = sum(status == 0),
    event_rate = mean(status == 1),
    mean_time = mean(time),
    sd_time = stats::sd(time),
    median_time = stats::median(time),
    prop_z1 = mean(z == 1),
    mean_age_c = mean(age_c),
    sd_age_c = stats::sd(age_c),
   # true_u = dplyr::first(true_u),
    .groups = "drop"
  ) |>
  dplyr::arrange(cluster)

cluster_summary

# write.csv(
#   cluster_summary,
#   file = file.path(output_dir, "cluster_summary.csv"),
#   row.names = FALSE
# )


tab_by_cluster <- dat_desc |>
    dplyr::select(
      cluster,
      status_label,
      time,
      z_label,
      age_c
    ) |>
    gtsummary::tbl_summary(
      by = cluster,
      label = list(
        status_label ~ "Outcome",
        time ~ "Observed time",
        z_label ~ "Group",
        age_c ~ "Centered age"
      ),
      statistic = list(
        gtsummary::all_continuous() ~ "{mean} ({sd})",
        gtsummary::all_categorical() ~ "{n} ({p}%)"
      ),
      digits = list(
        gtsummary::all_continuous() ~ 3,
        gtsummary::all_categorical() ~ c(0, 1)
      ),
      missing = "no"
    ) |>
    gtsummary::add_overall(last = FALSE) |>
    gtsummary::bold_labels()

tab_cluster_by_outcome_simple <- dat_desc |>
    dplyr::select(
      cluster,
      status_label,
      time,
      z_label,
      age_c
    ) |>
    gtsummary::tbl_strata(
      strata = cluster,
      .tbl_fun =
        ~ .x |>
        gtsummary::tbl_summary(
          by = status_label,
          label = list(
            time ~ "Observed time",
            z_label ~ "Group",
            age_c ~ "Centered age"
          ),
          statistic = list(
            gtsummary::all_continuous() ~ "{mean} ({sd})",
            gtsummary::all_categorical() ~ "{n} ({p}%)"
          ),
          digits = list(
            gtsummary::all_continuous() ~ 3,
            gtsummary::all_categorical() ~ c(0, 1)
          ),
          missing = "no"
        ) |>
        gtsummary::add_n() |>
        gtsummary::bold_labels()
    )

print(tab_by_cluster)
print(tab_cluster_by_outcome_simple)


############################################################
## 4. Kaplan-Meier curves by cluster and overall using z only
############################################################

############################################################
## Kaplan-Meier curves by cluster + overall KM curve
## Panels ordered from smallest to largest cluster
## Using only the group variable z
############################################################


############################################################
## 1. Prepare data
############################################################

dat_km <- dat_sim %>%
  mutate(
    cluster_num = as.numeric(as.character(cluster)),
    cluster = factor(
      cluster_num,
      levels = sort(unique(cluster_num))
    ),
    z_label = factor(
      z,
      levels = c(0, 1),
      labels = c("z = 0", "z = 1")
    )
  )

dat_km

############################################################
## 2. Overall Kaplan-Meier curves by group
##    using all clusters together
############################################################

fit_km_overall <- survfit(
  Surv(time, status) ~ z_label,
  data = dat_km
)

km_overall <- survminer::surv_summary(
  fit_km_overall,
  data = dat_km
) %>%
  mutate(
    z_label = gsub("z_label=", "", strata),
    curve_type = "Overall"
  ) %>%
  dplyr::select(
    time,
    surv,
    z_label,
    curve_type
  )


############################################################
## 3. Kaplan-Meier curves by cluster and group
############################################################

fit_km_cluster <- survfit(
  Surv(time, status) ~ cluster + z_label,
  data = dat_km
)

km_cluster <- survminer::surv_summary(
  fit_km_cluster,
  data = dat_km
) %>%
  tidyr::separate(
    strata,
    into = c("cluster", "z_label"),
    sep = ", ",
    remove = FALSE
  ) %>%
  mutate(
    cluster = gsub("cluster=", "", cluster),
    z_label = gsub("z_label=", "", z_label),
    cluster = factor(
      cluster,
      levels = as.character(sort(unique(dat_km$cluster_num)))
    ),
    z_label = factor(
      z_label,
      levels = c("z = 0", "z = 1")
    ),
    curve_type = "Cluster-specific"
  ) %>%
  dplyr::select(
    time,
    surv,
    cluster,
    z_label,
    curve_type
  )


############################################################
## 4. Repeat the overall KM curves inside each cluster panel
############################################################

km_overall_by_cluster <- tidyr::crossing(
  cluster = levels(dat_km$cluster),
  km_overall
) %>%
  mutate(
    cluster = factor(
      cluster,
      levels = levels(dat_km$cluster)
    ),
    z_label = factor(
      z_label,
      levels = c("z = 0", "z = 1")
    )
  )


############################################################
## 5. Combine cluster-specific and overall curves
############################################################

km_plot_data <- bind_rows(
  km_cluster,
  km_overall_by_cluster
) %>%
  mutate(
    cluster = factor(
      cluster,
      levels = levels(dat_km$cluster)
    ),
    z_label = factor(
      z_label,
      levels = c("z = 0", "z = 1")
    ),
    curve_type = factor(
      curve_type,
      levels = c("Cluster-specific", "Overall")
    )
  )


############################################################
## 6. Plot: one panel per cluster, ordered numerically
############################################################

p_km_cluster_overall <- ggplot(
  km_plot_data,
  aes(
    x = time,
    y = surv,
    color = z_label,
    linetype = curve_type,
    linewidth = curve_type
  )
) +
  geom_step() +
  facet_wrap(
    ~ cluster,
    ncol = 3
  ) +
  scale_y_continuous(
    limits = c(0, 1)
  ) +
  scale_linetype_manual(
    values = c(
      "Cluster-specific" = "solid",
      "Overall" = "dashed"
    )
  ) +
  scale_linewidth_manual(
    values = c(
      "Cluster-specific" = 0.7,
      "Overall" = 1.1
    )
  ) +
  labs(
    x = "Time",
    y = "Survival probability",
    color = "Group",
    linetype = "Curve",
    linewidth = "Curve",
    title = "Kaplan-Meier curves by cluster and group",
    subtitle = "Dashed curves represent the overall Kaplan-Meier estimates using all clusters"
  ) +
  theme_bw(base_size = 20) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold")
  )

p_km_cluster_overall



# ggsave(
#   filename = file.path("km_curves_by_cluster_with_overall.pdf"),
#   plot = p_km_cluster_overall,
#   width = 12,
#   height = 18,
#   device = cairo_pdf
# )


############################################################
## Kaplan-Meier curves by cluster and group
## Without overall curves
############################################################

km_plot_data_cluster_only <- km_plot_data %>%
  dplyr::filter(curve_type == "Cluster-specific")



p_km_cluster_only <- ggplot(
  km_plot_data_cluster_only,
  aes(
    x = time,
    y = surv,
    color = z_label,
    linetype = z_label
  )
) +
  geom_step(linewidth = 1.1) +
  facet_wrap(~ cluster, ncol = 3) +
  scale_color_manual(
    name = "Chemotherapy+Radiotherapy",
    labels = c("Yes", "No"),
    values = c("#2E75B6", "#C00000")
  ) +
  scale_linetype_manual(
    name = "Chemotherapy+Radiotherapy",
    labels = c("Yes", "No"),
    values = c("solid", "dashed")
  ) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    x = "Time (years)",
    y = "Survival function",
    title = "Kaplan-Meier curves stratified by region and treatment group"
  ) +
  theme_bw(base_size = 20) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold")
  )

p_km_cluster_only


ggsave(
  filename = file.path("km_curves_by_cluster.pdf"),
  plot = p_km_cluster_only,
  width = 12,
  height = 18,
  device = cairo_pdf
)





############################################################
## 5. Fit flexible Gompertz shared Gamma frailty model
############################################################

## The model below includes z and age_c in both alpha and beta.
## If you want only z, change both formulas to ~ z.


fit <- fit_dg_gamma_frailty(
  data = dat_sim,
  time = "time",
  status = "status",
  cluster = "cluster",
  alpha_formula = ~ z ,
  beta_formula  = ~ z 
)

print(fit)


test_equal_cure_fraction(
  fit = fit,
  group_var = "z",
  levels = c(0, 1),
  contrast = "difference"
)



################################
### Defective Gompertz model ###
# without shared frailty model #
################################

time=dat_sim$time
delta=dat_sim$status
z=dat_sim$z

fit_gomp <- fit_gompertz_regression(t = time, delta = status, z = z)
res_final <- summarize_gompertz_with_cure(fit_gomp)

res_final$summary
res_final$fit_stats



test_equal_cure_fraction_gompertz(
  res_final = res_final,
  fit_gomp = fit_gomp,
  contrast = "difference",
  allow_summary_approx = TRUE
)

#############
# Residuals 
#############



times_obs <- sort(unique(dat_sim$time))

alpha_profiles <- data.frame(
  z = c(0, 1)
)

S_model <- predict_survival_dg_gamma_frailty(
  fit = fit,
  newdata = alpha_profiles,
  times = times_obs,
  marginal = TRUE
)

S_model_long <- S_model %>%
  pivot_longer(
    cols = starts_with("profile_"),
    names_to = "profile",
    values_to = "Spop"
  ) %>%
  mutate(
    z = case_when(
      profile == "profile_1" ~ 0,
      profile == "profile_2" ~ 1
    )
  ) %>%
  select(z, time, Spop)

dat_rq <- dat_sim %>%
  mutate(
    z = as.numeric(z)
  ) %>%
  left_join(
    S_model_long,
    by = c("z", "time")
  )


dat_rq <- dat_rq %>%
  mutate(
    rq_res = RQ.res(
      Spop = Spop,
      delta = status,
      seed = 123
    )
  )


p_rq_qq <- ggplot(dat_rq, aes(sample = rq_res)) +
  stat_qq(size = 1.4) +
  stat_qq_line(linewidth = 1) +
  labs(
    x = "Theoretical N(0,1) quantiles",
    y = "Normalized randomized quantile residuals",
  ) +
  theme_bw(base_size = 18)

p_rq_qq

# ggsave(
#   filename = "QQplot_randomized_quantile_residuals.pdf",
#   plot = p_rq_qq,
#   width = 9,
#   height = 7,
#   device = cairo_pdf
# )


#abline(0, 1, lty = 2, lwd = 2)

# cairo_pdf("QQplot_randomized_quantile_residuals.pdf", width = 9, height = 7)
# envelopeDS(rq, nsim = 1000, conf = 0.95, seed = 123)
# dev.off()

p_resid <- envelopeDS_ggplot(
  x = dat_rq$rq_res,
  nsim = 1000,
  conf = 0.95,
  seed = 123,
  axis_limits = c(-4, 4),
)

p_resid
 
# ggsave(
#   filename = "QQplot_randomized_quantile_residuals_v2.pdf",
#   plot = p_resid,
#   width = 9,
#   height = 7,
#   device = cairo_pdf
# )



#Normality test

ks_test  <- ks.test(dat_rq$rq_res, "pnorm")
ad_test  <- ad.test(dat_rq$rq_res)
cvm_test <- cvm.test(dat_rq$rq_res)
ks_test
ad_test
cvm_test




#Age at diagnosis as covariate
fit2 <- fit_dg_gamma_frailty(
  data = dat_sim,
  time = "time",
  status = "status",
  cluster = "cluster",
  alpha_formula = ~ z +sexo+scale(age_c)+ecgrup_cat,
  beta_formula  = ~ z+sexo+scale(age_c)+ecgrup_cat 
)

print(fit2)



# data("readmission")
# 
# fit <- fit_dg_gamma_frailty(
#   data = readmission,
#   time = "time",
#   status = "event",
#   cluster = "id",
#   alpha_formula = ~ dukes,
#   beta_formula  = ~ dukes 
# )
# 
# print(fit)



fit$cure_cluster_by_level

cure_cluster_ordered <- fit$cure_cluster_by_level %>%
  dplyr::mutate(
    cluster_num = as.numeric(as.character(cluster))
  ) %>%
  dplyr::arrange(cluster_num, profile_id) %>%
  dplyr::select(-cluster_num)

cure_cluster_ordered


############################################################
## 9. Cluster frailty estimates
############################################################

frailty_hat <- estimate_cluster_frailty(fit) |>
  dplyr::mutate(
    dplyr::across(
      .cols = where(is.numeric),
      .fns = ~ round(.x, 4)
    )
  )

print(frailty_hat)

# write.csv(
#   frailty_hat,
#   file = file.path(output_dir, "estimated_cluster_frailties.csv"),
#   row.names = FALSE
# )

############################################################
## 10. Model-based marginal survival curves by group
############################################################

times <- seq(0, 22, by = 0.10)

alpha_profiles <- data.frame(
  z = c(0, 1)
)

S_model <- predict_survival_dg_gamma_frailty(
  fit = fit,
  newdata = alpha_profiles,
  times = times,
  marginal = TRUE
)

S_model_long <- S_model |>
  tidyr::pivot_longer(
    cols = tidyselect::starts_with("profile_"),
    names_to = "profile",
    values_to = "survival"
  ) |>
  dplyr::mutate(
    profile_id = as.integer(sub("profile_", "", profile)),
    group = paste0("z = ", alpha_profiles$z[profile_id])
  )



p_model_survival <- ggplot2::ggplot(
  S_model_long,
  ggplot2::aes(
    x = time,
    y = survival,
    linetype = group
  )
) +
  ggplot2::geom_line(linewidth = 1) +
  ggplot2::scale_linetype_manual(
    name = "Chemotherapy+radiotherapy",
    labels = c("Yes", "No"),
    values = c("solid", "dashed")
  ) +
  ggplot2::scale_y_continuous(limits = c(0, 1)) +
  ggplot2::labs(
    x = "Time (years)",
    y = "Marginal survival probability",
    subtitle = "Defective Gompertz shared Gamma frailty model"
  ) +
  ggplot2::theme_bw(base_size = 20) +
  ggplot2::theme(
    legend.position = "bottom"
  )

print(p_model_survival)

# ggplot2::ggsave(
#   filename = file.path( "model_based_marginal_survival_curves.pdf"),
#   plot = p_model_survival,
#   width = 8,
#   height = 6,
#   device = grDevices::cairo_pdf
# )


############################################
# Estimated Gompertz curve along K-M curve #
############################################


############################################################
## Model-based marginal survival curves + overall K-M curves
############################################################


############################################################
## 1. Model-based marginal survival curves
############################################################

times <- seq(0, 22, by = 0.10)

S_model <- predict_survival_dg_gamma_frailty(
  fit = fit,
  newdata = alpha_profiles,
  times = times,
  marginal = TRUE
)

S_model_long <- S_model |>
  tidyr::pivot_longer(
    cols = tidyselect::starts_with("profile_"),
    names_to = "profile",
    values_to = "survival"
  ) |>
  dplyr::mutate(
    profile_id = as.integer(sub("profile_", "", profile)),
    group = paste0("z = ", alpha_profiles$z[profile_id]),
    curve_type = "Model-based"
  )


############################################################
## 2. Overall Kaplan-Meier curves by group
##    using all clusters together
############################################################

dat_km <- fit$data |>
  dplyr::mutate(
    z_label = factor(
      z,
      levels = c(0, 1),
      labels = c("z = 0", "z = 1")
    )
  )

fit_km_overall <- survival::survfit(
  survival::Surv(time, status) ~ z_label,
  data = dat_km
)

KM_overall_long <- survminer::surv_summary(
  fit_km_overall,
  data = dat_km
) |>
  dplyr::mutate(
    group = gsub("z_label=", "", strata),
    curve_type = "Kaplan-Meier"
  ) |>
  dplyr::select(
    time,
    survival = surv,
    group,
    curve_type
  )


############################################################
## 3. Plot model-based curves and overall K-M curves together
############################################################
p_model_survival_km <- ggplot2::ggplot() +
  
  ## Overall K-M curves
  ggplot2::geom_step(
    data = KM_overall_long,
    ggplot2::aes(
      x = time,
      y = survival,
      linetype = curve_type,
      color = curve_type,
      group = interaction(group, curve_type)
    ),
    linewidth = 0.9
  ) +
  
  ## Model-based marginal curves
  ggplot2::geom_line(
    data = S_model_long,
    ggplot2::aes(
      x = time,
      y = survival,
      linetype = curve_type,
      color = curve_type,
      group = interaction(group, curve_type)
    ),
    linewidth = 1.1
  ) +
  
  ## Separate panels by group
  ggplot2::facet_wrap(
    ~ group,
    labeller = ggplot2::labeller(
      group = c(
        "z = 0" = "Chemotherapy+radiotherapy",
        "z = 1" = "Chemotherapy or radiotherapy",
        "z=0"  = "Chemotherapy+radiotherapy",
        "z=1"  = "Chemotherapy or radiotherapy",
        "0"    = "Chemotherapy+radiotherapy",
        "1"    = "Chemotherapy or radiotherapy"
      )
    )
  ) +
  
  ggplot2::scale_linetype_manual(
    name = "Curve",
    values = c(
      "Model-based" = "solid",
      "Kaplan-Meier" = "dashed"
    )
  ) +
  
  ggplot2::scale_color_manual(
    name = "Curve",
    values = c(
      "Model-based" = "#2E75B6",
      "Kaplan-Meier" = "gray40"
    )
  ) +
  ggplot2::scale_x_continuous(
    breaks = seq(0, max(S_model_long$time, na.rm = TRUE), by = 2)
  ) +
  ggplot2::coord_cartesian(ylim = c(0, 1)) +
  
  ggplot2::labs(
    x = "Time (years)",
    y = "Marginal survival function"
  ) +
  
  ggplot2::theme_bw(base_size = 20) +
  ggplot2::theme(
    legend.position = "bottom",
    strip.text = ggplot2::element_text(face = "bold")
  )

print(p_model_survival_km)

# ggplot2::ggsave(
#   filename = file.path( "model_based_marginal_survival_curves_v2.pdf"),
#   plot = p_model_survival_km,
#   width = 12,
#   height = 6,
#   device = grDevices::cairo_pdf
# )


p_model_survival_km_single_panel <- ggplot2::ggplot() +
  
  ggplot2::geom_step(
    data = KM_overall_long,
    ggplot2::aes(
      x = time,
      y = survival,
      color = group,
      linetype = curve_type
    ),
    linewidth = 0.9
  ) +
  
  ggplot2::geom_line(
    data = S_model_long,
    ggplot2::aes(
      x = time,
      y = survival,
      color = group,
      linetype = curve_type
    ),
    linewidth = 1.1
  ) +
  
  ggplot2::scale_linetype_manual(
    values = c(
      "Model-based" = "solid",
      "Kaplan-Meier" = "dashed"
    )
  ) +
  
  ggplot2::coord_cartesian(ylim = c(0, 1)) +
  
  ggplot2::labs(
    x = "Time",
    y = "Marginal survival probability",
    color = "Group",
    linetype = "Curve",
    #title = "Model-based marginal survival curves and overall Kaplan-Meier curves",
    subtitle = "Defective Gompertz shared Gamma frailty model"
  ) +
  
  ggplot2::theme_bw(base_size = 20) +
  ggplot2::theme(
    legend.position = "bottom"
  )

print(p_model_survival_km_single_panel)

# ggplot2::ggsave(
#   filename = file.path( "model_based_marginal_survival_curves_v3.pdf"),
#   plot = p_model_survival_km_single_panel,
#   width = 9,
#   height = 7,
#   device = grDevices::cairo_pdf
# )








# Data - Plot long-term survivors by cluster/group

dat <- tribble(
  ~cluster, ~mu_i,  ~var_ui, ~group, ~cure, ~lower, ~upper,
  1,  0.753, 0.0009, "x = 0", 45.1, 43.0, 47.3,
  1,  0.753, 0.0009, "x = 1", 55.6, 54.8, 56.4,
  2,  0.842, 0.0009, "x = 0", 41.1, 38.9, 43.2,
  2,  0.842, 0.0009, "x = 1", 51.9, 51.2, 52.6,
  3,  1.013, 0.0008, "x = 0", 34.3, 32.1, 36.4,
  3,  1.013, 0.0008, "x = 1", 45.4, 44.7, 46.1,
  4,  1.121, 0.0003, "x = 0", 30.6, 28.4, 32.7,
  4,  1.121, 0.0003, "x = 1", 41.7, 41.0, 42.4,
  5,  0.908, 0.0007, "x = 0", 38.3, 36.0, 40.5,
  5,  0.908, 0.0007, "x = 1", 49.3, 48.7, 49.8,
  6,  1.094, 0.0017, "x = 0", 31.5, 29.3, 33.6,
  6,  1.094, 0.0017, "x = 1", 42.6, 42.0, 43.3,
  7,  0.849, 0.0018, "x = 0", 40.8, 38.5, 43.0,
  7,  0.849, 0.0018, "x = 1", 51.6, 50.7, 52.5,
  8,  1.152, 0.0035, "x = 0", 29.6, 27.4, 31.8,
  8,  1.152, 0.0035, "x = 1", 40.7, 39.6, 41.8,
  9,  1.159, 0.0019, "x = 0", 29.4, 27.3, 31.5,
  9,  1.159, 0.0019, "x = 1", 40.5, 39.7, 41.4,
  10, 1.116, 0.0021, "x = 0", 30.7, 28.6, 32.9,
  10, 1.116, 0.0021, "x = 1", 41.9, 41.1, 42.7,
  11, 0.908, 0.0022, "x = 0", 38.3, 36.1, 40.5,
  11, 0.908, 0.0022, "x = 1", 49.3, 48.4, 50.1,
  12, 0.855, 0.0017, "x = 0", 40.5, 38.3, 42.7,
  12, 0.855, 0.0017, "x = 1", 51.4, 50.5, 52.2,
  13, 1.049, 0.0041, "x = 0", 33.0, 30.8, 35.2,
  13, 1.049, 0.0041, "x = 1", 44.1, 43.3, 45.0,
  14, 0.999, 0.0016, "x = 0", 34.8, 32.6, 37.0,
  14, 0.999, 0.0016, "x = 1", 45.9, 45.3, 46.5,
  15, 0.991, 0.0019, "x = 0", 35.1, 32.9, 37.3,
  15, 0.991, 0.0019, "x = 1", 46.2, 45.6, 46.8,
  16, 1.105, 0.0052, "x = 0", 31.1, 28.8, 33.4,
  16, 1.105, 0.0052, "x = 1", 42.3, 41.0, 43.5,
  17, 1.087, 0.0088, "x = 0", 31.7, 29.1, 34.3,
  17, 1.087, 0.0088, "x = 1", 42.9, 41.1, 44.6
)

# Order clusters from largest to smallest predicted frailty
cluster_order <- dat %>%
  distinct(cluster, mu_i) %>%
  arrange(desc(mu_i)) %>%
  mutate(
    cluster_label = paste0(
      "Cluster ", cluster, 
      " (", "\u03bc", " = ", sprintf("%.3f", mu_i), ")"
    )
  )

dat_plot <- dat %>%
  left_join(cluster_order, by = c("cluster", "mu_i")) %>%
  mutate(
    cluster_label = factor(cluster_label, levels = rev(cluster_order$cluster_label)),
    group = recode(
      group,
      "x = 0" = "Chemotherapy + radiotherapy",
      "x = 1" = "Chemotherapy or radiotherapy"
    ),
    group = factor(
      group,
      levels = c("Chemotherapy + radiotherapy", "Chemotherapy or radiotherapy")
    )
  )

# Forest plot
p <- ggplot(dat_plot, aes(x = cure, y = cluster_label, color = group, shape = group)) +
  geom_errorbarh(
    aes(xmin = lower, xmax = upper),
    height = 0.18,
    position = position_dodge(width = 0.55),
    linewidth = 0.9
  ) +
  geom_point(
    position = position_dodge(width = 0.55),
    size = 4
  ) +
  scale_shape_manual(
    values = c(
      "Chemotherapy + radiotherapy" = 16,  # circle
      "Chemotherapy or radiotherapy" = 15  # square
    )
  ) +
  labs(
    x = "Estimated long-term event-free fraction (%)",
    y = expression("Clusters by predicted frailty "),
    color = "Group",
    shape = "Group"
  ) +
  theme_bw(base_size = 18) +
  theme(
    legend.position = "top",
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 17),
    axis.title = element_text(size = 18),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 14),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  )

p


# ggsave(
#   filename = "cluster_specific_cure_fractions_forestplot.pdf",
#   plot = p,
#   width = 12,
#   height = 6.5
# )



###################
# Gallardo papers #
###################

# Weighted Lindley - Frailty term

# Basal distribution - nonparametric

fit1_w <- frailty.fit(Surv(time, status) ~ z + cluster(cluster), 
                      dist.frail="WL", dist="np",
                      data = dat_sim)
summary(fit1_w)

# Basal distribution - Exp

fit1_w_e <- frailty.fit(Surv(time, status) ~ z + cluster(cluster), 
                        dist.frail="WL", dist="exponential",
                        data = dat_sim)
summary(fit1_w_e)
-2*fit1_w_e$logLik+2*3


# Basal distribution - Weibull

fit1_w_w <- frailty.fit(Surv(time, status) ~ z + cluster(cluster), 
                        dist.frail="WL", dist="weibull",
                        data = dat_sim)
summary(fit1_w_w)
-2*fit1_w_w$logLik+2*4



# Gamma - Frailty term

# Basal distribution - nonparametric

fit1_g <- frailty.fit(Surv(time, status) ~ z + cluster(cluster), 
                      dist.frail="gamma", dist="np",
                      data = dat_sim)
summary(fit1_g)

# Basal distribution - Exp

fit1_g_e <- frailty.fit(Surv(time, status) ~ z + cluster(cluster), 
                        dist.frail="gamma", dist="exponential",
                        data = dat_sim)
summary(fit1_g_e)
-2*fit1_g_e$logLik+2*3



# Basal distribution - Weibull

fit1_g_w <- frailty.fit(Surv(time, status) ~ z + cluster(cluster), 
                        dist.frail="gamma", dist="weibull",
                        data = dat_sim)
summary(fit1_g_w)
-2*fit1_g_w$logLik+2*4



# standard Cox model with cluster

fit_cox_cluster <- coxph(
  Surv(time, status) ~ z + cluster(cluster),
  data = dat_sim,
  ties = "efron"
)

summary(fit_cox_cluster)

# Cox frailty model tradicional

fit_cox_gamma_frailty <- coxph(
  Surv(time, status) ~ z + frailty(cluster, distribution = "gamma"),
  data = dat_sim
)

summary(fit_cox_gamma_frailty)


