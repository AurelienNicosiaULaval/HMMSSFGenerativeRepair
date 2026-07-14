# Regenerate article assets from the compact, versioned simulation summaries.

source(file.path("analysis", "simulation_study", "render_article_assets.R"))

root_dir <- normalizePath(".", mustWork = TRUE)
if (basename(root_dir) != "HMMSSF_GenerativeRepair") {
  stop(
    "Run this script from the HMMSSF_GenerativeRepair repository root.",
    call. = FALSE
  )
}

mode <- Sys.getenv("SIM_MODE", "article")
results_dir <- file.path(
  root_dir,
  "analysis",
  "simulation_study",
  "results",
  mode
)

metadata_path <- file.path(results_dir, "simulation_run_metadata.csv")
required_paths <- c(
  metadata_path,
  file.path(results_dir, "simulation_status.csv"),
  file.path(results_dir, "simulation_diagnostics.csv"),
  file.path(results_dir, "simulation_calibration_summary.csv")
)
missing_paths <- required_paths[!file.exists(required_paths)]
if (length(missing_paths) > 0L) {
  stop(
    "Missing required simulation summary file(s): ",
    paste(missing_paths, collapse = ", "),
    call. = FALSE
  )
}

metadata <- utils::read.csv(metadata_path, stringsAsFactors = FALSE)
metadata_value <- function(name, type = c("character", "integer", "numeric")) {
  type <- match.arg(type)
  value <- metadata$value[metadata$setting == name]
  if (length(value) != 1L) {
    stop("Metadata setting must occur exactly once: ", name, call. = FALSE)
  }
  switch(
    type,
    character = as.character(value),
    integer = as.integer(value),
    numeric = as.numeric(value)
  )
}

config <- list(
  mode = metadata_value("mode"),
  root_dir = root_dir,
  results_dir = results_dir,
  article_generated_dir = file.path(root_dir, "article", "generated"),
  article_figure_dir = file.path(root_dir, "article", "figures", "simulation"),
  n_replicates = metadata_value("n_replicates", "integer"),
  n_sims = metadata_value("n_sims", "integer"),
  n_steps = metadata_value("n_steps", "integer"),
  n_workers = metadata_value("n_workers", "integer"),
  epsilon = metadata_value("epsilon", "numeric"),
  alpha = metadata_value("alpha", "numeric"),
  base_seed = metadata_value("base_seed", "integer")
)

if (!identical(config$mode, mode)) {
  stop(
    "Requested mode does not match simulation metadata: ",
    mode,
    " versus ",
    config$mode,
    call. = FALSE
  )
}

dir.create(config$article_generated_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(config$article_figure_dir, recursive = TRUE, showWarnings = FALSE)

summaries <- list(
  status = utils::read.csv(
    file.path(results_dir, "simulation_status.csv"),
    stringsAsFactors = FALSE
  ),
  diagnostics = utils::read.csv(
    file.path(results_dir, "simulation_diagnostics.csv"),
    stringsAsFactors = FALSE
  ),
  calibration = utils::read.csv(
    file.path(results_dir, "simulation_calibration_summary.csv"),
    stringsAsFactors = FALSE
  )
)

render_article_assets(results = NULL, summaries = summaries, config = config)
message("Article assets regenerated from: ", results_dir)
