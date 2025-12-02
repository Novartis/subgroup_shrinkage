here::i_am("R/utils_targets.R")

# 

latest_cmdstan <- function(dir) {
  cinstalls <- dir(dir, full.names=TRUE)
  versions <- stringr::str_extract(cinstalls, "2.[0-9][0-9].[0-9]")
  latest <- max(versions, na.rm=TRUE)
  latest_install <- which(versions == latest)
  normalizePath(cinstalls[latest_install])
}

configure_targets <- function(analysis) {
  ## sets up the targets store and other basics which must be
  ## available prior to calling anything else from targets
  targets::tar_config_set(workers = 10)
  
# 
}

setup_globals <- function() {
  ggplot2::theme_bw(12)
  global_options <- list()
  global_options$mc.cores <- 1
  global_options$brms.threads <- brms::threading(threads = 2, grainsize = 100)
  global_options$clustermq.scheduler <- "multiprocess"

# 
  
  library(brms)
  global_options <- modifyList(
    global_options,
    list(
      width = 120,
      brms.backend = "cmdstanr",
      brms.chains = 4,
      brms.iter = 2000,
      ## brms.chains=2, brms.iter=500,
      ## brms.chains=1, brms.iter=50,
      ##brms.control = list(adapt_delta = 0.9),
      brms.control = list(adapt_delta = 0.95),
      brms.normalize = FALSE,
      cmdstanr_write_stan_file_dir = file.path(
        targets::tar_config_get("store"),
        "_brms-cache",
        Sys.info()["machine"]
      ),
      rcpp.cache.dir = file.path(
        targets::tar_config_get("store"),
        "_rcpp-cache",
        Sys.info()["machine"]
      ),
      ## clustermq.scheduler = "multiprocess",
      clustermq.scheduler = "LOCAL",
      knitr.duplicate.label = "allow"
    )
  )
  dir.create(global_options$cmdstanr_write_stan_file_dir, FALSE, TRUE)
  dir.create(global_options$rcpp.cache.dir, FALSE, TRUE)
  source(here::here("R/utils.R")) ## defines the next function
  ## loads the modSimUtils Stan simulation functions
  load_sim_functions()
  options(global_options)
}

with_globals <- function(expr) {
  setup_globals()
  eval(expr)
}

## Function left here for the records... not used at the moment, since
## the iteration via patterns does not work as expected...
tar_model_subgroup <- function(
  name,
  model,
  model_data,
  subgroup,
  prediction_data,
  pattern = NULL,
  tidy_eval = targets::tar_option_get("tidy_eval"),
  iteration = targets::tar_option_get("iteration")
) {
  name_model <- deparse(substitute(name))
  name_model_fit <- paste0(name_model, "_model_fit")
  name_prediction <- paste0(name_model, "_prediction")
  sym_model_fit <- as.symbol(name_model_fit)
  sym_subgroup <- substitute(subgroup)
  sym_prediction_data <- substitute(prediction_data)
  command_model <- substitute(
    with_globals(model(model_data, subgroup)),
    env = list(
      model = substitute(model),
      model_data = substitute(model_data),
      subgroup = sym_subgroup
    )
  )
  command_prediction <- substitute(
    with_globals(predictive_effect(model_fit, prediction_data, subgroup, trt)),
    env = list(
      model_fit = sym_model_fit,
      prediction_data = sym_prediction_data,
      subgroup = sym_subgroup
    )
  )
  envir <- tar_option_get("envir")
  pattern <- as.expression(substitute(pattern))
  pattern <- tar_tidy_eval(pattern, envir, tidy_eval)
  list(
    tar_target_raw(
      name_model_fit,
      command_model,
      deployment = "worker",
      pattern = pattern,
      iteration = "list"
    ),
    tar_target_raw(
      name_prediction,
      command_prediction,
      deployment = "worker",
      pattern = pattern,
      iteration = iteration
    )
  )
}

## tar_model_diagnostic <- function(model_target, pattern)

fit_model <- function(
  run_model,
  model_name,
  model_data,
  prediction_data,
  endpoint,
  prognostic,
  subgroup,
  replication = 1L,
  ...
) {
  if (missing(model_name)) {
    model_name <- deparse(substitute(run_model))
  }
  setup_globals()
  dummy <- sample.int(.Machine$integer.max, 1)
  fit <- run_model(
    model_data,
    prognostic = prognostic,
    subgroup = subgroup,
    ...
  )
  ##model_studies <- unique(as.character(model_data$studyid))
  ##prediction_studies <- unique(as.character(prediction_data$studyid))
  model_studies <- unique(as.integer(model_data$studyid))
  prediction_studies <- unique(as.integer(prediction_data$studyid))
  fit_diag <- sampler_diagnostics(fit)
  tibble(
    analysis = model_name,
    model = list(fit),
    model_studies = list(model_studies),
    prediction_data = list(prediction_data),
    prediction_studies = list(prediction_studies),
    prognostic = list(prognostic),
    subgroup = subgroup,
    rep = replication,
    dummy = dummy,
    sampler_diag = list(fit_diag)
  )
}

model_prediction <- function(fitted_model) {
  ## with_globals(mutate(rowwise(fitted_model), pred=list(predictive_effect(model, prediction_data, subgroup, trt, metric))) |> ungroup() )

  res <- list()
  with_globals({
    for (i in seq_len(nrow(fitted_model))) {
      ##print(i)
      res_study <- list()
      model_studies <- paste(fitted_model$model_studies[[i]], collapse = ",")
      for (j in seq_len(length(fitted_model$prediction_studies[[i]]))) {
        pred_studyid <- fitted_model$prediction_studies[[i]][j]
        out_of_sample <- ! (pred_studyid %in% fitted_model$model_studies[[i]])
        ##print(j)
        ##print(pred_studyid)
        pred_data <- dplyr::filter(
          fitted_model$prediction_data[[i]],
          studyid_level == pred_studyid
        )
        ##cat("Predicting data set:\n")
        ##print(head(pred_data))
        res_study[[as.character(pred_studyid)]] <- with(
          fitted_model,
          dplyr::mutate(
            predictive_effect(model[[i]], pred_data, subgroup[i], trt),
            model_studies = list(model_studies[[i]]),
            prediction_studies = list(prediction_studies[[i]]),
            prediction_type = factor(out_of_sample, c(TRUE, FALSE), c("out-of-sample", "within-sample")),
            rep = rep[[i]]
          )
        )
      }
      ##names(res_study) <- fitted_model$prediction_studies[[i]]
      res[[i]] <- bind_rows(res_study, .id = "predicted_studyid")
    }
  })
  names(res) <- fitted_model$analysis
  bind_rows(res, .id = "model") |>
    as_small_rvar_data_frame()
}

## defines per method the tuning parameter values for each level high/low
# fmt: skip
method_tuning_def <- tibble::tribble(~method, ~shrinkage, ~param, ~value,
  "stratified_shrinkage", "high", "nu", 2,
  "stratified_shrinkage", "low", "nu", 1,
  "stratified_within_group_shrinkage", "high", "nu", 2,
  "stratified_within_group_shrinkage", "low", "nu", 1,
  "stratified_within_group_shrinkage", "high", "xi", 0.5,
  "stratified_within_group_shrinkage", "low", "xi", 1,
  "shrinkage_r2d2", "high", "D2", 0.2,
  "shrinkage_r2d2", "low", "D2", 0.5,
  "shrinkage_r2d2sym", "high", "D2", 0.2,
  "shrinkage_r2d2sym", "low", "D2", 0.5,
  "shrinkage_horseshoe", "high", "ratio", 0.5,
  "shrinkage_horseshoe", "low", "ratio", 1.0,
  "shrinkage_horseshoesym", "high", "ratio", 0.5,
  "shrinkage_horseshoesym", "low", "ratio", 1.0,
)

## helper function to extract tuning parameter values
tuning <- function(method, shrinkage, param) {
  dplyr::inner_join(
    method_tuning_def,
    tibble(method, shrinkage, param),
    by = c("method", "shrinkage", "param")
  ) |>
    pull(value)
}

## use of prognostic variables is varied between using as is, dropping
## them and making them part of the shrinkage part of the models
prognostic_use_def <- c("use", "drop", "shrink")

## see
## https://github.com/stan-dev/posterior/issues/307#issuecomment-1788221264
## for details on why this is needed to get smallish data.frames of
## acceptable size to store... short version is: always apply this
## function before serializing tibbles or data.frames to disk to save
## substantial amount of size
as_small_rvar_data_frame <- function(data) {
  ## convert to a data frame and clear rvar caches
  df <- as.data.frame(data)
  rvar_i <- sapply(df, is_rvar)
  df[, rvar_i] <- lapply(
    df[, rvar_i, drop = FALSE],
    posterior:::invalidate_rvar_cache
  )
  df
}

## utilities to debug differences between runs (like for exact
## reproducibility matters)
tar_load_case <- function(object, case, store=tar_config_get("store")) {
  env <- new.env()
  withr::with_envvar(c("TAR_PROJECT"=case), tar_load(object, envir=env, store=store))
  obj <- get(object, envir=env)
  obj
}

tar_objects <- function(project="main", store=tar_config_get("store", project=project)) {
  dir(file.path(store, "objects"), full.names=TRUE)
}

tar_hash_objects <- function(project="main", store=tar_config_get("store", project=project)) {
  obj <- tar_objects(project, store=store)
  tibble(project=project, object=sapply(obj, basename), hash=tools::md5sum(obj))
}

tar_model_hashes_fixed <- function(model, project="main") {
  obj <- sapply(tar_objects(project), basename)
  ## model objects contain the date and time and need to be converted
  ## to their respective posterior before hashing
  obj <- obj[str_starts(obj, model)]
  hashes <- sapply(obj, \(x) {
    tar_load_case(x, project) |>
      rowwise() |>
      mutate(model=list(as_draws_matrix(model)), sampler_diag= NULL) |>
      rlang::hash()
  })
  tibble(project=project, object=obj, hash=hashes)
}

join_runs <- function(run1, run2) {
  left_join(run1, run2, by=c("object"), suffix=c("_1", "_2")) |>
    mutate(target=str_remove(object, "_[^_]+$"))
}

unequal_rows <- function(o1, o2) {
  u <- o1 != o2
  rowSums(u) != 0
}



## see https://discourse.mc-stan.org/t/turn-off-caching-in-rvar/39480/4?u=wds15
if (FALSE) {
  rvar_safe_qs2_format <- targets::tar_format(
    read = \(path) qs2::qs_read(path),
    marshal = \(object) object,
    unmarshal = \(object) object,

    write = function(object, path) {
      if (tibble::is_tibble(object)) {
        object <- dplyr::mutate(
          object,
          across(where(posterior::is_rvar), posterior:::invalidate_rvar_cache)
        )
      }

      qs2::qs_save(object, path)
    },
  )

  tar_option_set(format = rvar_safe_qs2_format)
}
