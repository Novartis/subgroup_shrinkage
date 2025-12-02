## functions related to data generation based on the benchtm R package

# 
  if (!require(benchtm, quietly = TRUE)) {
    message("benchtm not available. Trying to install from source...")
    devtools::install_github("Sophie-Sun/benchtm")
    assertthat::assert_that(require(benchtm))
  }
# 


##' .. Function to sample subgroup data using the benchtm R package
##' (for details on benchtm see https://doi.org/10.1002/bimj.202100337
##' and https://github.com/Sophie-Sun/benchtm). The benchtm packages
##' generates data based on categorical or continuous baseline
##' covariates. This function additionally generates subgroup
##' variables for the continuous baseline variables.
##'
##' @title Sample random subgroup benchmarking data
##' @param row Row number which scenario to use out of
##'   benchtm::data_scen or benchtm::data_scen_TTE to use.
##' @param type One of "continuous", "binary", "survival".
##' @return List with entries: X: Baseline covariates (continuous not
##'   categorized), S: Baseline subgroups (continuous data categorized
##'   into subgroups), trt: treatment indicator, Y: outcome data (for
##'   survival data a data frame with times and event indicator)
generate_scen_data_subgr <- function(
  row,
  type = c("continuous", "binary", "survival")
) {
  type <- match.arg(type)
  if (type != "survival") {
    data(scen_param)
    dat <- generate_scen_data(scen_param[row, ])
  }
  if (type == "survival") {
    data(scen_param)
    dat <- generate_scen_data(dplyr::filter(scen_param, type == "survival")[
      row,
    ])
  }

  ## use 10 subgroup defining variables (many more can probably not shown in a forest plot)
  ## X1, X4, X8, X11, X14, X17 are the variables used in the data generating mechanism
  ## additionally use X3 (categorical with 5 categories), X7 (categorical with on category of only ~15%),
  ## X12 and X13 (both continuous)
  vars <- c("X1", "X3", "X4", "X7", "X8", "X11", "X12", "X13", "X14", "X17")
  ## subgroup variables (categorize X12, X13)
  S <- dat[, vars]
  S$X12 <- cut(S$X12, c(-Inf, 0.18, 0.3, 0.38, Inf), labels = letters[1:4])
  S$X13 <- cut(S$X13, c(-Inf, 0.03, 0.11, Inf), labels = letters[1:3])
  S$X11 <- cut(S$X11, c(-Inf, 0.32, 0.47, 0.6, Inf), labels = letters[1:4])
  S$X14 <- cut(S$X14, c(-Inf, 0.27, 0.40, Inf), labels = letters[1:3])
  S$X17 <- cut(S$X17, c(-Inf, 0.49, 0.69, Inf), labels = letters[1:3])

  if (type == "survival") {
    return(list(
      X = dat[, vars],
      S = S,
      trt = dat[, "trt"],
      Y = dat[, c("Y", "event")]
    ))
  }
  return(list(
    X = dat[, vars],
    S = S,
    trt = dat[, "trt"],
    Y = dat[, c("Y"), drop = FALSE]
  ))
}

## example call
## dat <- generate_scen_data_subgr(row = 10, type = "survival")

load_benchtm_survival <- function() {
  fdata1 <- generate_scen_data_subgr(row = 10, type = "survival")
  fdata2 <- generate_scen_data_subgr(row = 10, type = "survival")
  fdata <- bind_rows(
    with(fdata1, data.frame(Y = Y$Y, event = Y$event, trt, S, studyid = 1L)),
    with(fdata2, data.frame(Y = Y$Y, event = Y$event, trt, S, studyid = 2L))
  ) |>
    mutate(
      studyid = factor(studyid),
      event = as.integer(event),
      trt = as.integer(trt)
    )
  return(fdata)
}

load_benchtm_continuous <- function() {
  fdata1 <- generate_scen_data_subgr(row = 10, type = "continuous")
  fdata2 <- generate_scen_data_subgr(row = 10, type = "continuous")
  fdata <- bind_rows(
    with(fdata1, data.frame(Y = Y$Y, trt, S, studyid = 1L)),
    with(fdata2, data.frame(Y = Y$Y, trt, S, studyid = 2L))
  ) |>
    mutate(studyid = factor(studyid), trt = as.integer(trt))
  return(fdata)
}
