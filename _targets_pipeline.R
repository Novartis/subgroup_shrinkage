# consider enabling to style things when committing using
# https://lorenzwalthert.github.io/precommit/

## notes: the pipeline is designed to declare each method as a
## target. This defines a chunk of variations of the same model. This
## chunk is then kept as separate from the other chunks until the
## point when all summarization steps have occured. Only one the
## models have beeing used to predict and then the resulting posterior
## is summarized to a single score, then all results are
## combined. Otherwise objects in between get quickly too large.

global_models <- c(
  "pool_overall",
  ##  "shrinkage_r2d2",
  "shrinkage_r2d2sym",
  ##  "shrinkage_horseshoe",
  "shrinkage_horseshoesym"
)
groupwise_models <- c(
  "stratified_naive",
  ##  "stratified_shrinkage",
  "stratified_within_group_shrinkage"
)
models <- c(global_models, groupwise_models)

as_symbol_list_prefix <- function(models, prefix = "") {
  lapply(lapply(models, \(x) paste0(prefix, x)), as.symbol)
}

global_model_split_iteration <- list(
  model_global = as_symbol_list_prefix(global_models, "global_"),
  model_target = as_symbol_list_prefix(global_models)
)

diag_iteration <- list(
  model_diag = as_symbol_list_prefix(models, "diag_"),
  model_target = as_symbol_list_prefix(models)
)
prior_iteration <- list(
  model_prior = as_symbol_list_prefix(models, "prior_"),
  model_target = as_symbol_list_prefix(models),
  model_target_overall = as_symbol_list_prefix(models, "modelevaloverall_")
)
model_eval_iteration <- list(
  model_eval = as_symbol_list_prefix(models, "modeleval_"),
  model_target = as_symbol_list_prefix(models)
)
model_score_iteration <- list(
  model_score = as_symbol_list_prefix(models, "modelscore_"),
  model_eval_target = as_symbol_list_prefix(models, "modeleval_")
)

main_pipeline <- list(
  tar_target(
    name = replicate,
    ##command = seq(1L, 2L)
    command = seq(1L, 10L)
  ),
  ## render report on subgroups, requires that munged_data (with
  ## missings) is defined
  tar_render(
    name = subgroup_report,
    path = here::here("reports", "subgroup_summaries.qmd"),
    output_file = here::here(analysis, "reports", "subgroup_summaries.html"),
    retrieval = "worker",
    deployment = "worker"
  ),
  tar_target(name = method_tuning, command = method_tuning_def),
  tar_target(name = shrinkage, command = unique(method_tuning$shrinkage)),
  tar_target(name = prognostic_use_global, command = prognostic_use_def),
  tar_target(
    name = prognostic_use_stratified,
    command = prognostic_use_def[1:2]
  ),
  tar_target(
    name = munged_complete_data,
    command = mutate(
      complete_data,
      overall = factor("all", levels = c("all", "future")),
      across(where(is.factor), ~ as.integer(.x), .names = "{.col}_level")
    )
  ),
  tar_target(name = studies, command = levels(munged_complete_data$studyid)),
  tar_target(
    name = split_data,
    command = with_globals(standardize_and_split_data(
      munged_complete_data,
      studies
    )),
    pattern = map(studies),
    iteration = "list"
  ),
  tar_target(
    name = split_model_data,
    command = split_data$model,
    pattern = map(split_data),
    iteration = "list"
  ),
  tar_target(
    name = prediction_data,
    command = split_data$prediction,
    pattern = map(split_data),
    iteration = "list"
  ),
  tar_target(name = subgroup, command = subgroups),
  tar_target(
    name = overall,
    command = with_globals(overall_analysis(
      split_model_data,
      prognostic = prognostic,
      sigma_ref = design$sigma
    )),
    pattern = map(split_model_data),
    iteration = "list",
    deployment = "worker"
  ),
  ## stratified naive
  tar_target(
    name = stratified_naive,
    command = fit_model(
      stratified_naive_analysis,
      model_name = paste(
        "stratified_naive_analysis",
        "base",
        prognostic_use_stratified,
        sep = "/"
      ),
      model_data = split_model_data,
      prediction_data = prediction_data,
      prognostic = prognostic,
      subgroup = subgroup,
      prognostic_use = prognostic_use_stratified,
      rep = replicate,
      sigma_ref = design$sigma
    ) |>
      bind_cols(shrinkage = NA),
    pattern = cross(
      map(split_model_data, prediction_data),
      subgroup,
      prognostic_use_stratified,
      replicate
    ),
    deployment = "worker"
  ),
  ## pool overall
  tar_target(
    name = global_pool_overall,
    command = fit_model(
      overall_analysis,
      model_name = paste(
        "pool_overall_analysis",
        "base",
        prognostic_use_stratified,
        sep = "/"
      ),
      model_data = split_model_data,
      prediction_data = prediction_data,
      prognostic = prognostic,
      subgroup = subgroups,
      prognostic_use = prognostic_use_stratified,
      rep = replicate,
      sigma_ref = design$sigma
    ) |>
      bind_cols(shrinkage = NA),
    pattern = cross(
      map(split_model_data, prediction_data),
      prognostic_use_stratified,
      replicate
    ),
    iteration = "vector",
    deployment = "worker"
  ),
  tar_eval(
    tar_target(
      name = model_target,
      command = model_global[model_global$subgroup == subgroup, ],
      pattern = cross(model_global, subgroup),
      iteration = "vector",
      deployment = "worker"
    ),
    values = global_model_split_iteration
  ),
  ## stratified shrinkage
  ## tar_target(
  ##   name = stratified_shrinkage,
  ##   command = fit_model(
  ##     stratified_shrinkage_analysis,
  ##     model_name = paste("stratified_shrinkage_analysis", shrinkage, sep = "/"),
  ##     model_data = split_model_data,
  ##     prediction_data = prediction_data,
  ##     prognostic = prognostic,
  ##     subgroup = subgroup,
  ##     rep = replicate,
  ##     sigma_ref = design$sigma,
  ##     se_trt_ref = design$se_trt,
  ##     nu = (qnorm(1 - 0.1) + qnorm(1 - 0.025)) /
  ##       tuning("stratified_shrinkage", shrinkage, "nu")
  ##   ) |>
  ##     bind_cols(shrinkage = shrinkage),
  ##   pattern = cross(
  ##     map(split_model_data, overall, prediction_data),
  ##     subgroup,
  ##     shrinkage,
  ##     replicate
  ##   ),
  ##   deployment = "worker"
  ## ),
  ## stratified within group shrinkage
  tar_target(
    name = stratified_within_group_shrinkage,
    command = fit_model(
      stratified_within_group_shrinkage_analysis,
      model_name = paste(
        "stratified_shrinkage_within_group_analysis",
        shrinkage,
        prognostic_use_stratified,
        sep = "/"
      ),
      model_data = split_model_data,
      prediction_data = prediction_data,
      prognostic = prognostic,
      subgroup = subgroup,
      prognostic_use = prognostic_use_stratified,
      rep = replicate,
      sigma_ref = design$sigma,
      ##se_trt_ref = design$se_trt,
      ##nu = (qnorm(1 - 0.1) + qnorm(1 - 0.025)) / 2
      ##nu = (qnorm(1 - 0.1) + qnorm(1 - 0.025)) /
      ##  tuning("stratified_within_group_shrinkage", shrinkage, "nu")
      delta_ref = design$delta,
      xi = tuning("stratified_within_group_shrinkage", shrinkage, "xi"),
      compiled_stratified_shrinkage_within_group_analysis
    ) |>
      bind_cols(shrinkage = shrinkage),
    pattern = cross(
      map(split_model_data, overall, prediction_data),
      subgroup,
      prognostic_use_stratified,
      shrinkage,
      replicate
    ),
    deployment = "worker"
  ),
  ## R2D2
  tar_model_compile(
    compiled_shrinkage_r2d2_analysis,
    shrinkage_r2d2_analysis,
    split_model_data[[1]],
    prognostic = prognostic,
    subgroup = subgroups,
    sigma_ref = design$sigma,
    empty = TRUE,
    deployment = "worker"
  ),
  ##   ## tar_target(
  ##   ##   name = global_shrinkage_r2d2,
  ##   ##   command = fit_model(
  ##   ##     shrinkage_r2d2_analysis,
  ##   ##     model_name = paste("shrinkage_r2d2_analysis", shrinkage, sep = "/"),
  ##   ##     model_data = split_model_data,
  ##   ##     prediction_data = prediction_data,
  ##   ##     prognostic = prognostic,
  ##   ##     subgroup = subgroups,
  ##   ##     rep = replicate,
  ##   ##     cons_D2 = tuning("shrinkage_r2d2", shrinkage, "D2"),
  ##   ##     sigma_ref = design$sigma,
  ##   ##     compiled_shrinkage_r2d2_analysis
  ##   ##   ) |>
  ##   ##     bind_cols(shrinkage = shrinkage),
  ##   ##   pattern = cross(map(split_model_data, prediction_data), shrinkage, replicate),
  ##   ##   deployment = "worker"
  ##   ## ),
  ##   ## R2D2 symmetric over-parametrized
  tar_target(
    name = global_shrinkage_r2d2sym,
    command = fit_model(
      shrinkage_r2d2_analysis,
      model_name = paste(
        "shrinkage_r2d2sym_analysis",
        shrinkage,
        prognostic_use_global,
        sep = "/"
      ),
      model_data = split_model_data,
      prediction_data = prediction_data,
      prognostic = prognostic,
      subgroup = subgroups,
      prognostic_use = prognostic_use_global,
      rep = replicate,
      cons_D2 = tuning("shrinkage_r2d2sym", shrinkage, "D2"),
      sigma_ref = design$sigma,
      contrasts.subgroup = FALSE,
      compiled_shrinkage_r2d2_analysis
    ) |>
      bind_cols(shrinkage = shrinkage),
    pattern = cross(
      map(split_model_data, prediction_data),
      shrinkage,
      prognostic_use_global,
      replicate
    ),
    deployment = "worker"
  ),
  ## horseshoe
  tar_model_compile(
    compiled_shrinkage_horseshoe_analysis,
    shrinkage_horseshoe_analysis,
    split_model_data[[1]],
    prognostic = prognostic,
    subgroup = subgroups,
    sigma_ref = design$sigma,
    empty = TRUE,
    deployment = "worker"
  ),
  ##   ## tar_target(
  ##   ##   name = global_shrinkage_horseshoe,
  ##   ##   command = fit_model(
  ##   ##     shrinkage_horseshoe_analysis,
  ##   ##     model_name = paste("shrinkage_horseshoe_analysis", shrinkage, sep = "/"),
  ##   ##     model_data = split_model_data,
  ##   ##     prediction_data = prediction_data,
  ##   ##     prognostic = prognostic,
  ##   ##     subgroup = subgroups,
  ##   ##     rep = replicate,
  ##   ##     prior_ratio = tuning("shrinkage_horseshoe", shrinkage, "ratio"),
  ##   ##     sigma_ref = design$sigma,
  ##   ##     compiled_shrinkage_horseshoe_analysis
  ##   ##   ) |>
  ##   ##     bind_cols(shrinkage = shrinkage),
  ##   ##   pattern = cross(map(split_model_data, prediction_data), shrinkage, replicate),
  ##   ##   deployment = "worker"
  ##   ## ),
  ##   ## horseshoe with symmetric subgroup coding
  tar_target(
    name = global_shrinkage_horseshoesym,
    command = fit_model(
      shrinkage_horseshoe_analysis,
      model_name = paste(
        "shrinkage_horseshoesym_analysis",
        shrinkage,
        prognostic_use_global,
        sep = "/"
      ),
      model_data = split_model_data,
      prediction_data = prediction_data,
      prognostic = prognostic,
      subgroup = subgroups,
      prognostic_use = prognostic_use_global,
      rep = replicate,
      prior_ratio = tuning("shrinkage_horseshoesym", shrinkage, "ratio"),
      sigma_ref = design$sigma,
      contrasts.subgroup = FALSE,
      compiled_shrinkage_horseshoe_analysis
    ) |>
      bind_cols(shrinkage = shrinkage),
    pattern = cross(
      map(split_model_data, prediction_data),
      shrinkage,
      prognostic_use_global,
      replicate
    ),
    deployment = "worker"
  ),
  ##   ## note that the target model_fits is added to this targets list below
  ##   ## (targets will figure out correctly the order of things)
  ##   ## tar_target(
  ##   ##   name = model_estimates,
  ##   ##   command = model_prediction(model_fits),
  ##   ##   pattern = map(model_fits),
  ##   ##   retrieval = "worker",
  ##   ##   deployment = "worker",
  ##   ##   storage = "worker"
  ##   ## ),
  tar_eval(
    tar_target(
      name = model_eval,
      command = model_prediction(model_target),
      pattern = map(model_target),
      retrieval = "worker",
      deployment = "worker",
      storage = "worker"
    ),
    values = model_eval_iteration
  ),
  tar_eval(
    tar_target(
      name = model_score,
      command = score_models(model_eval_target),
      pattern = map(model_eval_target),
      retrieval = "worker",
      deployment = "worker",
      storage = "worker"
    ),
    values = model_score_iteration
  ),
  ##   ## tar_target(
  ##   ##   name = scores,
  ##   ##   command = score_models(model_estimates),
  ##   ##   pattern = map(model_estimates),
  ##   ##   retrieval = "worker",
  ##   ##   deployment = "worker",
  ##   ##   storage = "worker"
  ##   ## ),
  tar_target(
    name = relative_scores,
    command = relative_scores_ref(
      absolute_scores,
      filter(modelscore_pool_overall, model == "pool_overall_analysis/base/use")
    ),
    ##pattern = map(scores),
    ##retrieval = "worker",
    deployment = "main"
  ),
  tar_target(
    name = scores,
    command = dplyr::bind_rows(absolute_scores, relative_scores),
    deployment = "main"
  ),
  tar_target(
    name = ranks,
    command = rank_scores(scores),
    ##pattern = map(scores),
    ##retrieval = "worker",
    deployment = "main"
  ),
  ## collect all the diagnostics
  tar_eval(
    tar_target(
      name = model_diag,
      command = select(
        model_target,
        analysis,
        model_studies,
        prediction_studies,
        subgroup,
        sampler_diag,
        rep
      ) |>
        unnest_wider(sampler_diag) |>
        mutate(divergent_num = as.integer(divergent_num)),
      ##retrieval = "worker",
      ##deployment = "worker"
      retrieval = "main",
      deployment = "main"
    ),
    values = diag_iteration
  ),
  ## collect summary and prior from all models for the overall group
  tar_eval(
    list(
      tar_target(
        name = model_target_overall,
        command = filter(model_target, subgroup == "overall")
      ),
      tar_target(
        name = model_prior,
        command = select(
          model_target_overall,
          analysis,
          model_studies,
          model,
          subgroup,
          rep
        ) |>
          rowwise() |>
          mutate(
            posterior_sum = list(summary(model)),
            prior_sum = list(brms::prior_summary(model)),
            model = NULL
          ) |>
          ungroup(),
        pattern = map(model_target_overall),
        retrieval = "worker",
        deployment = "worker",
        storage = "worker"
      )
    ),
    values = prior_iteration
  ),
  tar_render(
    name = model_setup,
    path = here::here("reports", "model_setup.qmd"),
    output_file = here::here(
      "reports",
      paste0(
        stringr::str_remove(analysis, "_analysis$"),
        "-model-setup-",
        Sys.getenv("TAR_PROJECT", "main"),
        ".html"
      )
    ),
    retrieval = "worker",
    deployment = "worker"
  ),
  ## report of final rankings
  tar_render_rep(
    name = cmp_report,
    path = here::here("reports", "results.qmd"),
    params = expand_grid(
      ##format = c("html", "docx"),
      format = c("html"),
      effect = endpoint_effects(family(overall[[1]]))
    ) |>
      mutate(
        output_file = here(
          "reports",
          paste0(
            str_remove(analysis, "_analysis$"),
            "-results-",
            gsub("\\.", "_", effect),
            "-",
            Sys.getenv("TAR_PROJECT", "main"),
            ".",
            format
          )
        ),
        format = NULL
      ),
    ##output_file = here::here(analysis, "reports", "results.html"),
    retrieval = "worker",
    deployment = "worker"
  )
)

## ## extract all model fitting targets
## model_fit_targets <- tar_select_targets(main_pipeline, all_of(models))

## ## which we have to combine themselves first
## main_pipeline$model_fits_separate <- mapply(
##   tar_combine_raw,
##   paste0("fit_", models),
##   model_fit_targets,
##   MoreArgs = list(
##     command = quote(quote(dplyr::bind_rows(!!!.x))),
##     deployment = "worker",
##     retrieval = "worker",
##     storage = "worker"
##   )
## )

## ## and then we combine these into a single output target which we will
## ## loop over row-wise
## main_pipeline$model_fits <- do.call(
##   tar_combine_raw,
##   c(list(
##     name = "model_fits",
##     command = quote(quote(
##       dplyr::bind_rows(!!!.x, .id = "model_fit") |>
##         group_by(analysis, model_studies, rep) |>
##         tar_group()
##     )),
##     deployment = "main",
##     main_pipeline$model_fits_separate,
##     iteration = "group"
##   ))
##)

diag_targets <- tar_select_targets(main_pipeline, starts_with("diag_"))
prior_targets <- tar_select_targets(main_pipeline, starts_with("prior_"))
modelscore_targets <- tar_select_targets(
  main_pipeline,
  starts_with("modelscore_")
)

main_pipeline <- c(
  list(
    tar_combine(name = diags, diag_targets),
    tar_combine(name = priors, prior_targets),
    tar_combine(name = absolute_scores, modelscore_targets)
  ),
  main_pipeline
)

message(
  "Adding \"overall\" subgroup to analysis to estimate overall effect per method."
)
subgroups <- c("overall", setdiff(subgroups, "overall"))

if (FALSE) {
  list()
}
