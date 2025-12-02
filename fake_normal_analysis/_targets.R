analysis <- "fake_normal_analysis"

here::i_am(file.path(analysis, "_targets.R"))
setwd(here::here(analysis))

## setup targets
source(here::here("_targets_setup.R"))

# Run the R scripts in the R/ folder with your custom functions:
## tar_source(here::here(analysis, "R"))

## prognostic factors used in all analyses
## prognostic <- c("natheb", "ocs", "bescat2l") ## natheb & ocs has some levels which are super sparse!!!

data_grouping <- c(
  "X1",
  "X3",
  "X4",
  "X7",
  "X8",
  "X11",
  "X12",
  "X13",
  "X14",
  "X17"
)
prognostic <- data_grouping[1:2]
subgroups <- data_grouping[-1 * c(1:2)]

y_lhs <- rlang::expr(Y)
y_family <- brmsfamily("gaussian")

## pre-planned treatment effect size and sigma (sigma is chosen here
## as the Fisher information for a logit transformed response rate
## corresponding to the expected placebo rate)... TODO
planned_design <- list(
  delta = 0.35,
  sigma = 1.24,
  se_trt = sqrt(2) * 1.24 / sqrt(2 * 250)
)

overall_analysis <- purrr::partial(
  overall_analysis_impl,
  endpoint = y_lhs,
  model_family = y_family
)

stratified_naive_analysis <- purrr::partial(
  stratified_naive_analysis_impl,
  endpoint = y_lhs,
  model_family = y_family
)
stratified_shrinkage_analysis <- purrr::partial(
  stratified_shrinkage_analysis_impl,
  endpoint = y_lhs,
  model_family = y_family
)
stratified_within_group_shrinkage_analysis <- purrr::partial(
  stratified_within_group_shrinkage_analysis_impl,
  endpoint = y_lhs,
  model_family = y_family
)
shrinkage_r2d2_analysis <- purrr::partial(
  shrinkage_r2d2_analysis_impl,
  endpoint = y_lhs,
  model_family = y_family,
  sigma_scale = 1
)
shrinkage_horseshoe_analysis <- purrr::partial(
  shrinkage_horseshoe_analysis_impl,
  endpoint = y_lhs,
  model_family = y_family,
  sigma_scale = 1
)

predictive_effect <- predictive_effect_continuous_impl

# Replace the target list below with your own:

source(here::here("_targets_pipeline.R"))


c(list(
  tar_target(name = endpoint_family, command = y_family),
  tar_target(name = endpoint_y, command = y_lhs),
  tar_target(name = design, command = planned_design),
  tar_target(
    name = complete_data,
    command = with_globals(load_benchtm_continuous())
  ),
  tar_target(name = munged_data, command = complete_data),
  main_pipeline
))
