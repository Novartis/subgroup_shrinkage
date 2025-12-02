overall_analysis_impl <- function(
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
  ## overall model

  ## note that the overall model ignores the subgroup as this model
  ## ignores this on purpose

  check_is_family(model_family)

  fit_brm_ov <- NA

  checkmate::assert_choice(prognostic_use, prognostic_use_def[1:2])

  if(prognostic_use == "use") {
    ## leave things unchanged
  } else if(prognostic_use == "drop") {
    prognostic <- c()
  }
  
  ## common choice for models
  prior_scale <- prior_scales(model_family, sigma_ref)

  model_rhs <- paste(c("1", "trt", prognostic), collapse = " + ")
  model_rhs_expr <- rlang::parse_expr(model_rhs)
  model_form <- rlang::call2("~", endpoint, model_rhs_expr)

  model <- bf(model_form, family = model_family, center = FALSE)

  svars <- prior_scale$stanvar

  if (
    inherits(model_family, "customfamily") && model_family$name == "weibull_ph"
  ) {
    prior_scale <- prior_scale + prior(gamma(0.5, 0.5), class = "alpha")
    svars <- svars + sv_weibull_ph
  }

  fit_brm_ov <- cache_brm(
    model,
    data = sdat,
    refresh = 250,
    prior = prior_scale$prior,
    stanvars = svars,
    init = 0.2,
    control = getOption("brms.control"),
    empty = empty,
    seed = sample.int(.Machine$integer.max, 1)
  )

  ## check against: coxph(Surv(aval, 1-cnsr)~trt, data=sdat)

  if (FALSE) {
    summary(fit_brm_ov)
  }

  fit_brm_ov$model_type <- "overall"
  fit_brm_ov
}

shrinkage_r2d2_analysis_impl <- function(
  endpoint,
  model_family,
  sigma_scale,
  sdat,
  prognostic = NULL,
  subgroup = NULL,
  prognostic_use = "use",
  cons_D2 = 0.5,
  sigma_ref,
  contrasts.subgroup = TRUE,
  ...,
  empty = FALSE
) {
  ########################################################################
  ## global R2D2 model

  check_is_family(model_family)
  checkmate::assert_choice(prognostic_use, prognostic_use_def)

  shrink_prognostic <- FALSE
  if(prognostic_use == "use") {
    ## leave things unchanged
  } else if(prognostic_use == "drop") {
    prognostic <- c()
  } else if(prognostic_use == "shrink") {
    shrink_prognostic <- TRUE
  }

  ## change factors so that they are parametrized wrt to the
  ## global mean... possibly do this globally
  for (g in subgroup) {
    if (!is.factor(sdat[[g]])) next
    num_levels <- nlevels(sdat[[g]])
    if (contrasts.subgroup) {
      ## do proper contrasts
      ##contrasts(sdat[[g]]) <- scale_contrasts(prevalence=table(sdat[[g]]), contrasts=contr.sum(levels(sdat[[g]]), contrasts=TRUE))
      contrasts(sdat[[g]]) <- contr.sum(levels(sdat[[g]]), contrasts = TRUE)
    } else {
      ## do a cell-means parametrization
      ##contrasts(sdat[[g]], nlevels(sdat[[g]])) <- scale_contrasts(prevalence=table(sdat[[g]]), contrasts=contr.sum(levels(sdat[[g]]), contrasts=FALSE))
      contrasts(sdat[[g]], nlevels(sdat[[g]])) <- contr.sum(
        levels(sdat[[g]]),
        contrasts = FALSE
      )
    }
    ##cat("For factor ", g, " applying for levles ", paste(levels(sdat[[g]]), collapse=", "), " in total ", num_contrasts, " parameters...\n")
    ##print(contrasts(sdat[[g]]))
  }
  for (g in c(prognostic, "trt")) {
    if (!is.factor(sdat[[g]])) next
    ##contrasts(sdat[[g]]) <- scale_contrasts(prevalence=table(sdat[[g]]), contrasts=contr.treatment(levels(sdat[[g]])))
    contrasts(sdat[[g]]) <- contr.treatment(levels(sdat[[g]]))
  }

  fit_brm <- NA

  ## filter out overall which is a dummy subgroup for all patients
  safe_subgroups <- setdiff(subgroup, "overall")

  if(!shrink_prognostic) { 
    model_rhs_base <- paste(c("1", "trt", prognostic), collapse = " + ")
  } else {
    model_rhs_base <- paste(c("1", "trt"), collapse = " + ")
  }
  
  safe_subgroups_non_prognostic <- setdiff(safe_subgroups, prognostic)

  ## note that we have to include an intercept for the candidate set
  ## as well - otherwise R will do a cell-means parametrization for
  ## the first subgroup. As part of the candidate set the intercept
  ## will be regularized by the R2D2 prior to 0.
  ##model_rhs_cand <- paste(c("1", paste("trt", safe_subgroups, sep = "_")), collapse = " + ")

  model_rhs_cand_terms <- c(
    "1",
    safe_subgroups_non_prognostic,
    paste0("trt:", safe_subgroups)
  )

  if(shrink_prognostic) {
    model_rhs_cand_terms <- c("1", unique(prognostic, model_rhs_cand_terms[-1]))
  }

  model_rhs_cand <- paste(model_rhs_cand_terms, collapse = " + ")

  model_rhs_cand_expr <- rlang::parse_expr(model_rhs_cand)
  model_form_cand <- rlang::call2("~", rlang::expr(cand), model_rhs_cand_expr)

  model_rhs_base_expr <- rlang::parse_expr(model_rhs_base)
  model_form_base <- rlang::call2("~", rlang::expr(base), model_rhs_base_expr)

  model_form_nonlin <- rlang::call2("~", endpoint, rlang::expr(base + cand))

  model_formula <- bf(
    model_form_nonlin,
    model_form_base,
    model_form_cand,
    nl = TRUE,
    center = FALSE
  )

  ## get_prior(model_formula, sdat)

  ## common choice for models
  prior_scale <- prior_scales(model_family, sigma_ref, nlpar = "base")

  global_prior <- prior_string(
    paste0(
      "R2D2(mean_R2=0.5, prec_R2=2, cons_D2=",
      cons_D2,
      ", autoscale=TRUE)"
    ),
    class = "b",
    nlpar = "cand"
  )

  ## autoscaling of the R2D2 prior works only for a gaussian endpoint
  ## which has a distributional parameter "sigma" defined. Whenever
  ## this distributional parameter is not part of the model we add one
  ## here to the family. brms will then instantiate this parameter and
  ## do the autoscaling as intended. The sigma is then defined as the
  ## respective normal approximation corresponding to the overall
  ## intercept here.

  if (!("sigma" %in% model_family$dpars)) {
    model_family$dpars <- c(model_family$dpars, "sigma")
    sigma_scale_arg <- rlang::enexpr(sigma_scale)
    global_prior <- global_prior +
      eval(substitute(
        prior(constant(s), class = sigma),
        list(s = sigma_scale_arg)
      ))
  }

  model_prior_default <- default_prior(
    model_formula,
    data = sdat,
    drop_unused_levels = FALSE
  )

  svars <- prior_scale$stanvar +
    stanvar(
      name = "exponential_mean_rate",
      scode = "
real post_rate_mean(vector Y, array[] int cens, real prior_a, real prior_b) {
  // see https://stats.stackexchange.com/questions/577233/parameters-estimations-with-right-censored-data
  // result from Ibrahim et al. for right censored exponential data with a gamma prior
  for(i in 1:size(cens)) {
    if(cens[i] != 0 && cens[i] != 1) reject(\"Estimator only supports right censoring or event.\");
  }
  return (prior_a + sum(1-to_vector(cens)))/(prior_b + sum(Y));
}
",
      block = "functions"
    )

  if (
    inherits(model_family, "customfamily") && model_family$name == "weibull_ph"
  ) {
    global_prior <- global_prior + prior(gamma(0.5, 0.5), class = "alpha")
    svars <- svars + sv_weibull_ph
  }

  ## finally we inject some code which forces the intercept of the
  ## candidate set to be 0... as we fit this one with the base set
  ## already

  svars <- svars +
    stanvar(
      name = "force_zero_cand_inter",
      scode = "b_cand[1] = 0.0;",
      block = "tparam",
      position = "end"
    )

  fit_brm <- cache_brm(
    model_formula,
    family = model_family,
    data = sdat,
    refresh = 250,
    prior = prior_scale$prior + global_prior,
    stanvars = svars,
    init = 0.2,
    control = getOption("brms.control"),
    empty = empty,
    seed = sample.int(.Machine$integer.max, 1)
  )

  ## check against: coxph(Surv(aval, 1-cnsr)~trt, data=sdat)

  if (FALSE) {
    summary(fit_brm)
  }

  fit_brm$model_type <- "r2d2"
  fit_brm
}


shrinkage_horseshoe_analysis_impl <- function(
  endpoint,
  model_family,
  sigma_scale,
  sdat,
  prognostic,
  subgroup = NULL,
  prognostic_use = "use",
  par_ratio = 0.2,
  sigma_ref,
  contrasts.subgroup = TRUE,
  ...,
  empty = FALSE
) {
  ########################################################################
  ## global horseshoe model

  check_is_family(model_family)
  checkmate::assert_choice(prognostic_use, prognostic_use_def)

  shrink_prognostic <- FALSE
  if(prognostic_use == "use") {
    ## leave things unchanged
  } else if(prognostic_use == "drop") {
    prognostic <- c()
  } else if(prognostic_use == "shrink") {
    shrink_prognostic <- TRUE
  }

  ## change factors so that they are parametrized wrt to the
  ## global mean... possibly do this globally
  for (g in subgroup) {
    if (!is.factor(sdat[[g]])) next
    num_levels <- nlevels(sdat[[g]])
    if (contrasts.subgroup) {
      ## do proper contrasts
      ##contrasts(sdat[[g]]) <- scale_contrasts(prevalence=table(sdat[[g]]), contrasts=contr.sum(levels(sdat[[g]]), contrasts=TRUE))
      contrasts(sdat[[g]]) <- contr.sum(levels(sdat[[g]]), contrasts = TRUE)
    } else {
      ## do a cell-means parametrization
      ##contrasts(sdat[[g]], nlevels(sdat[[g]])) <- scale_contrasts(prevalence=table(sdat[[g]]), contrasts=contr.sum(levels(sdat[[g]]), contrasts=FALSE))
      contrasts(sdat[[g]], nlevels(sdat[[g]])) <- contr.sum(
        levels(sdat[[g]]),
        contrasts = FALSE
      )
    }
    ##cat("For factor ", g, " applying for levles ", paste(levels(sdat[[g]]), collapse=", "), " in total ", num_contrasts, " parameters...\n")
    ##print(contrasts(sdat[[g]]))
  }
  for (g in c(prognostic, "trt")) {
    if (!is.factor(sdat[[g]])) next
    ##contrasts(sdat[[g]]) <- scale_contrasts(prevalence=table(sdat[[g]]), contrasts=contr.treatment(levels(sdat[[g]])))
    contrasts(sdat[[g]]) <- contr.treatment(levels(sdat[[g]]))
  }

  fit_brm <- NA

  ## filter out overall which is a dummy subgroup for all patients
  safe_subgroups <- setdiff(subgroup, "overall")

  model_rhs_base <- paste(c("1", "trt", prognostic), collapse = " + ")

  if(!shrink_prognostic) { 
    model_rhs_base <- paste(c("1", "trt", prognostic), collapse = " + ")
  } else {
    model_rhs_base <- paste(c("1", "trt"), collapse = " + ")
  }
  
  safe_subgroups_non_prognostic <- setdiff(safe_subgroups, prognostic)

  ## note that we have to include an intercept for the candidate set
  ## as well - otherwise R will do a cell-means parametrization for
  ## the first subgroup. As part of the candidate set the intercept
  ## will be regularized by the R2D2 prior to 0.
  ##model_rhs_cand <- paste(c("1", paste("trt", safe_subgroups, sep = "_")), collapse = " + ")

  model_rhs_cand_terms <- c(
    "1",
    safe_subgroups_non_prognostic,
    paste0("trt:", safe_subgroups)
  )

  if(shrink_prognostic) {
    model_rhs_cand_terms <- c("1", unique(prognostic, model_rhs_cand_terms[-1]))
  }

  model_rhs_cand <- paste(model_rhs_cand_terms, collapse = " + ")

  model_rhs_cand_expr <- rlang::parse_expr(model_rhs_cand)
  model_form_cand <- rlang::call2("~", rlang::expr(cand), model_rhs_cand_expr)

  model_rhs_base_expr <- rlang::parse_expr(model_rhs_base)
  model_form_base <- rlang::call2("~", rlang::expr(base), model_rhs_base_expr)

  model_form_nonlin <- rlang::call2("~", endpoint, rlang::expr(base + cand))

  model_formula <- bf(
    model_form_nonlin,
    model_form_base,
    model_form_cand,
    nl = TRUE,
    center = FALSE
  )

  ## get_prior(model_formula, sdat)

  ## common choice for models
  prior_scale <- prior_scales(model_family, sigma_ref, nlpar = "base")

  global_prior <- prior_string(
    paste0(
      "horseshoe(df=1, df_global=1, scale_slab=", ## aligns with Wolbers et al.
      ##"horseshoe(df=12, df_global=3, scale_slab=",
      sigma_ref,
      ", df_slab = 4, par_ratio = ",
      par_ratio,
      ", autoscale=TRUE)"
    ),
    class = "b",
    nlpar = "cand"
  )

  ## autoscaling of the R2D2 prior works only for a gaussian endpoint
  ## which has a distributional parameter "sigma" defined. Whenever
  ## this distributional parameter is not part of the model we add one
  ## here to the family. brms will then instantiate this parameter and
  ## do the autoscaling as intended. The sigma is then defined as the
  ## respective normal approximation corresponding to the overall
  ## intercept here.

  if (!("sigma" %in% model_family$dpars)) {
    model_family$dpars <- c(model_family$dpars, "sigma")
    sigma_scale_arg <- rlang::enexpr(sigma_scale)
    global_prior <- global_prior +
      eval(substitute(
        prior(constant(s), class = sigma),
        list(s = sigma_scale_arg)
      ))
  }

  model_prior_default <- default_prior(
    model_formula,
    data = sdat,
    drop_unused_levels = FALSE
  )

  svars <- prior_scale$stanvar +
    stanvar(
      name = "exponential_mean_rate",
      scode = "
real post_rate_mean(vector Y, array[] int cens, real prior_a, real prior_b) {
  // see https://stats.stackexchange.com/questions/577233/parameters-estimations-with-right-censored-data
  // result from Ibrahim et al. for right censored exponential data with a gamma prior
  for(i in 1:size(cens)) {
    if(cens[i] != 0 && cens[i] != 1) reject(\"Estimator only supports right censoring or event.\");
  }
  return (prior_a + sum(1-to_vector(cens)))/(prior_b + sum(Y));
}
",
      block = "functions"
    )

  if (
    inherits(model_family, "customfamily") && model_family$name == "weibull_ph"
  ) {
    global_prior <- global_prior + prior(gamma(0.5, 0.5), class = "alpha")
    svars <- svars + sv_weibull_ph
  }

  ## finally we inject some code which forces the intercept of the
  ## candidate set to be 0... as we fit this one with the base set
  ## already

  svars <- svars +
    stanvar(
      name = "force_zero_cand_inter",
      scode = "b_cand[1] = 0.0;",
      block = "tparam",
      position = "end"
    )

  fit_brm <- cache_brm(
    model_formula,
    family = model_family,
    data = sdat,
    refresh = 250,
    prior = prior_scale$prior + global_prior,
    stanvars = svars,
    init = 0.2,
    control = getOption("brms.control"),
    empty = empty,
    seed = sample.int(.Machine$integer.max, 1)
  )

  ## check against: coxph(Surv(aval, 1-cnsr)~trt, data=sdat)

  if (FALSE) {
    summary(fit_brm)
  }

  fit_brm$model_type <- "r2d2"
  fit_brm
}


## scale contrast matrix such that the standard deviation over each
## column is unity assuming that the prevalence of each categorical
## level is according to the specified prevalence recall that the
## contrast matrix C is used as mu = C * beta. Thus, each row of C
## gets replicated according to the number of entries of a given
## category (each row corresponds to one category). The argument
## prevalence should be equal to table(factor_level).
scale_contrasts <- function(prevalence, contrasts) {
  contr <- contrasts
  checkmate::assert_numeric(
    prevalence,
    lower = 0,
    finite = TRUE,
    any.missing = FALSE,
    len = nrow(contr)
  )
  wm <- apply(contr, 2, weighted.mean, w = prevalence)
  wsquare <- apply(contr^2, 2, weighted.mean, w = prevalence)
  col_scale <- sqrt(wsquare - wm^2)
  col_scale[col_scale == 0] <- 1
  scale(contr, FALSE, col_scale)
}


shrinkage_r2d2m2_analysis <- function(
  sdat,
  prognostic,
  subgroup,
  model_family = c("cox", "weibull_ph"),
  ...,
  empty = FALSE
) {
  ########################################################################
  ## global R2D2M2 model using hierarchical model instead

  model_family <- match.arg(model_family)

  stop("Function requires updating to handle prognostic factors accordingly!")

  fit_brm <- NA

  ## filter out overall which is a dummy subgroup for all patients
  safe_subgroups <- setdiff(subgroup, "overall")

  model_rhs_cand <- paste(
    paste0("(1 + trt || ", safe_subgroups, ")"),
    collapse = " + "
  )

  model_formula <- bf(
    aval | cens(cnsr) ~ base + cand,
    base ~ 1 + trt,
    as.formula(paste0("cand ~ 0 + ", model_rhs_cand)),
    nl = TRUE,
    center = FALSE
  )

  global_prior <- prior(
    normal(0, 10),
    class = b,
    coef = Intercept,
    nlpar = base
  ) +
    prior(normal(0, 2), class = b, coef = trt, nlpar = base) +
    prior(
      R2D2(mean_R2 = 0.4, prec_R2 = 10, main = TRUE),
      class = sd,
      nlpar = cand
    )

  if (model_family == "cox") {
    ## model <- bf(model_formula, family = brmsfamily("cox"), center = FALSE)
    ## get_prior(model, sdat)
    fit_brm <- cache_brm(
      model_formula,
      family = brmsfamily("cox"),
      data = sdat,
      refresh = 250,
      prior = global_prior,
      ## prior = prior(gamma(0.5, 0.5), class="alpha"),
      ## stanvars=sv_weibull_ph,
      init = 0.2,
      control = getOption("brms.control"),
      empty = empty,
      seed = sample.int(.Machine$integer.max, 1)
    )
  }
  if (model_family == "weibull_ph") {
    ## model <- bf(model_formula,
    ##            family = family_weibull_ph("log", "identity"),
    ##            center = FALSE)
    ## get_prior(model, sdat)
    fit_brm <- cache_brm(
      model_formula,
      family = family_weibull_ph("log", "identity"),
      data = sdat,
      refresh = 250,
      prior = global_prior + prior(gamma(0.5, 0.5), class = "alpha"),
      stanvars = sv_weibull_ph,
      empty = FALSE,
      init = 0.2,
      control = getOption("brms.control"),
      empty = empty,
      seed = sample.int(.Machine$integer.max, 1)
    )
  }
  ## check against: coxph(Surv(aval, 1-cnsr)~trt, data=sdat)

  if (FALSE) {
    summary(fit_brm)
  }

  fit_brm$model_type <- "r2d2m2"
  fit_brm
}

