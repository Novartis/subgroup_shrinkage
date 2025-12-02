stratified_naive_analysis_impl <- function(
  endpoint,
  model_family,
  sdat,
  prognostic = NULL,
  subgroup = NULL,
  prognostic_use = "use",
  sigma_ref,
  ...,
  empty = FALSE
) {
  ########################################################################
  ## now subgroup model without shrinkage

  check_is_family(model_family)

  checkmate::assert_choice(prognostic_use, prognostic_use_def[1:2])

  if(prognostic_use == "use") {
    ## leave things unchanged
  } else if(prognostic_use == "drop") {
    prognostic <- c()
  }
  
  ## common choice for models
  prior_scale <- prior_scales(model_family, sigma_ref)

  prognostic_sub <- setdiff(prognostic, subgroup)

  model_rhs <- paste(
    c("1", prognostic_sub, paste0("trt", glue::glue("*{subgroup}"))),
    collapse = " + "
  )
  model_rhs_expr <- rlang::parse_expr(model_rhs)
  model_form <- rlang::call2("~", endpoint, model_rhs_expr)

  model <- bf(model_form, family = model_family, center = FALSE)

  ## get_prior(model, data = sdat, drop_unused_levels=FALSE)

  model_data_hash <- rlang::hash(sdat)
  
  svars <- prior_scale$stanvar
    ## this comment is included in the model to force compilation for each subgroup
##    stanvar(
##      name = "model_subgroup_label",
##      scode = paste0("// Model for subgroup: ", subgroup, " of data ", model_data_hash, "\n"),
##      block = "functions"
##    )

  fit_brm_sub <- cache_brm(
    model,
    data = sdat,
    drop_unused_levels = FALSE,
    ## prior = prior(gamma(0.5, 0.5), class="alpha"),
    control = getOption("brms.control"),
    prior = prior_scale$prior,
    seed = sample.int(.Machine$integer.max, 1),
    init = 0.1,
    stanvars = svars,
    refresh = 250,
    empty = empty
  )

  if (FALSE) {
    ## check against: coxph(Surv(aval, 1-cnsr)~trt*sex, data=sdat)
    summary(fit_brm_sub)
  }
  fit_brm_sub$model_type <- "stratified_naive"

  fit_brm_sub
}

stratified_shrinkage_analysis_impl <- function(
  endpoint,
  model_family,
  sdat,
  prognostic = NULL,
  subgroup,
  prognostic_use = "use",
  sigma_ref,
  se_trt_ref,
  nu = (qnorm(1 - 0.1) + qnorm(1 - 0.025)),
  eta = 1.5 * nu,
  ...,
  empty = FALSE
) {
  check_is_family(model_family)

  checkmate::assert_choice(prognostic_use, prognostic_use_def[1:2])

  if(prognostic_use == "use") {
    ## leave things unchanged
  } else if(prognostic_use == "drop") {
    prognostic <- c()
  }
  
  subgroup_is_prognostic <- subgroup %in% prognostic
  model_rhs_base <- paste(c("1", "trt", prognostic), collapse = " + ")

  ########################################################################
  ## now fit subgroup shrinkage model

  ## note that if the subgroup is also a prognostic factor, then we
  ## only fit the trt by subgroup interaction, since the prognostic
  ## factor is already accounted for
  if (subgroup_is_prognostic) {
    model_rhs <- paste0(
      model_rhs_base,
      " + ",
      glue::glue("( 0 + trt || {subgroup})")
    )
  } else {
    model_rhs <- paste0(
      model_rhs_base,
      " + ",
      glue::glue("( 1 + trt || {subgroup})")
    )
  }

  model_rhs_expr <- rlang::parse_expr(model_rhs)
  model_form <- rlang::call2("~", endpoint, model_rhs_expr)

  model <- bf(model_form, family = model_family, center = FALSE)

  ## nu <- qnorm(1-0.1) + qnorm(1-0.025)

  ## common choice for models
  prior_scale <- prior_scales(model_family, sigma_ref)

  prior_shrink <- prior_string(
    "normal(0, prior_tau_trt_sd)",
    class = "sd",
    coef = "trt",
    group = subgroup
  )

  if (!subgroup_is_prognostic) {
    prior_shrink <- prior_shrink +
      prior_string(
        "normal(0, prior_tau_inter_sd)",
        class = "sd",
        coef = "Intercept",
        group = subgroup
      )
  }

  model_data_hash <- rlang::hash(sdat)
  
  prior_shrink_vars <- stanvar(eta * se_trt_ref, "prior_tau_inter_sd") +
    stanvar(nu * se_trt_ref, "prior_tau_trt_sd")
    ## this comment is included in the model to force compilation for each subgroup
##    stanvar(
##      name = "model_subgroup_label",
##      scode = paste0("// Model for subgroup: ", subgroup, " of data ", model_data_hash, " and nu ", nu, "\n"),
##      block = "functions"
##    )

  fit_brm_shrink <- cache_brm(
    model,
    prior = prior_scale$prior + prior_shrink,
    stanvars = prior_scale$stanvar + prior_shrink_vars,
    data = sdat,
    drop_unused_levels = FALSE,
    refresh = 250,
    init = 0.2,
    control = getOption("brms.control"),
    empty = empty,
    seed = sample.int(.Machine$integer.max, 1)
  )

  fit_brm_shrink$model_type <- "stratified_shrinkage"

  fit_brm_shrink
}

stratified_within_group_shrinkage_analysis_impl <- function(
  endpoint,
  model_family,
  sdat,
  prognostic = NULL,
  subgroup,
  prognostic_use = "use",
  sigma_ref,
  ##se_trt_ref,
  ##nu = (qnorm(1 - 0.1) + qnorm(1 - 0.025)),
  delta_ref,
  xi = 1,
  ...,
  empty = FALSE
) {
  check_is_family(model_family)

  checkmate::assert_choice(prognostic_use, prognostic_use_def[1:2])

  if(prognostic_use == "use") {
    ## leave things unchanged
  } else if(prognostic_use == "drop") {
    prognostic <- c()
  }
  
  only_prognostic <- setdiff(prognostic, subgroup)
  model_rhs_base <- paste(
    c("0", subgroup, "trt", only_prognostic),
    collapse = " + "
  )

  ########################################################################
  ## now fit subgroup shrinkage model with an intercept per subgroup level

  model_rhs <- paste0(
    model_rhs_base,
    " + ",
    glue::glue("( 0 + trt || {subgroup})")
  )
  model_rhs_expr <- rlang::parse_expr(model_rhs)

  model_form <- rlang::call2("~", endpoint, model_rhs_expr)

  model <- bf(model_form, family = model_family, center = FALSE)

  ## get_prior(model, data = sdat, drop_unused_levels=FALSE)

  ## common choice for models
  prior_scale <- prior_scales(model_family, sigma_ref)

  prior_scale_def <- subset(prior_scale$prior, coef != "Intercept")

  prior_shrink <- prior_string(
    "normal(0, prior_tau_trt_sd)",
    class = "sd",
    coef = "trt",
    group = subgroup
  )

  ## nu <- qnorm(1-0.1) + qnorm(1-0.025)
  model_prior_default <- default_prior(
    model,
    data = sdat,
    drop_unused_levels = FALSE
  )

  subgroup_coefs <- filter(model_prior_default, class == "b") |>
    pull(coef) |>
    str_subset(paste0("^", subgroup))

  ## add per subgroup level the intercept prior
  for (inter in subgroup_coefs) {
    prior_shrink <- prior_shrink +
      prior_string("normal(0, prior_inter_sd)", class = "b", coef = inter)
  }

  model_data_hash <- rlang::hash(sdat)
  
  ##prior_shrink_vars <- stanvar(nu * se_trt_ref, "prior_tau_trt_sd") +
  prior_shrink_vars <- stanvar(xi * abs(delta_ref), "prior_tau_trt_sd")
    ## this comment is included in the model to force compilation for
    ## each subgroup and data set (sigh)
##    stanvar(
##      name = "model_subgroup_label",
##      scode = paste0("// Model for subgroup: ", subgroup, " of data ", model_data_hash, " and xi ", xi, "\n"),
##      block = "functions"
##    )

  fit_brm_shrink <- cache_brm(
    model,
    prior = prior_scale_def + prior_shrink,
    stanvars = prior_scale$stanvar + prior_shrink_vars, ## + sv_weibull_ph,
    data = sdat,
    drop_unused_levels = FALSE,
    refresh = 250,
    init = 0.2,
    control = getOption("brms.control"),
    empty = empty,
    seed = sample.int(.Machine$integer.max, 1)
  )

  fit_brm_shrink$model_type <- "stratified_shrinkageByGroup"

  fit_brm_shrink
}


