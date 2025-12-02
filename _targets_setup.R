# Load packages required to define the pipeline:
library(targets)
library(tarchetypes) # Load other packages as needed.

# Run the R scripts in the R/ folder with your custom functions:
tar_source(here::here("R"))

# Set target options:
tar_option_set(
  packages = c(
    "tibble",
    "dplyr",
    "tidyr",
    "lubridate",
    "here",
    "assertthat",
    "stringr",
    "purrr",
    "tidybayes",
    "ggplot2",
    "posterior",
    "RBesT",
    "survival"
  ), # packages that your targets need to run
  format = "qs", # Optionally set the default storage format. qs is fast.
  #
  # For distributed computing in tar_make(), supply a {crew} controller
  # as discussed at https://books.ropensci.org/targets/crew.html.
  # Choose a controller that suits your needs. For example, the following
  # sets a controller with 2 workers which will run as local R processes:
  #
  #   controller = crew::crew_controller_local(workers = 2)
  #
  # Alternatively, if you want workers to run on a high-performance computing
  # cluster, select a controller from the {crew.cluster} package. The following
  # example is a controller for Sun Grid Engine (SGE).
  #
  #   controller = crew.cluster::crew_controller_sge(
  #     workers = 50,
  #     # Many clusters install R as an environment module, and you can load it
  #     # with the script_lines argument. To select a specific verison of R,
  #     # you may need to include a version string, e.g. "module load R/4.3.0".
  #     # Check with your system administrator if you are unsure.
  #     script_lines = "module load R"
  #   )
  #
  # Set other options as needed.
  seed=67890233,
  deployment = "main", ## run things by default on main process for easier debugging
  workspace_on_error = TRUE ## allow to load a workspace in case of an error
  ##, storage = "worker" ## rely on fast shared file system (this option avoided long delays at the end of pipeline... KEEP THIS)
  ## , retrieval = "worker" ## makes the worker store stuff and reload it from the cache rather than sending it around => used for some heavy and large objects
  , retrieval = "worker" ## consider setting to auto once we run targets >= 1.11.0
)

# 
  tar_option_set(
    controller = crew::crew_controller_local(workers = 10, seconds_idle = 10)
  )
# 

tar_option_set(
  memory = "auto", ## unloads any target once a step is finished for
                   ## all non-dynamic branches
  garbage_collection = TRUE
) ## runs after every target garbage collection

## call setup globals after the storage location has been configured
## (since the caching directory is put there)
setup_globals()
