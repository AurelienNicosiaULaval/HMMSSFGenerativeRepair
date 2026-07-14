# Run the HMM-SSF simulation study used by the article.

source(file.path("analysis", "simulation_study", "scenario_designs.R"))
source(file.path("analysis", "simulation_study", "run_scenarios.R"))
source(file.path("analysis", "simulation_study", "summarise_results.R"))
source(file.path("analysis", "simulation_study", "render_article_assets.R"))

config <- simulation_study_config()
prepare_simulation_study(config)

message("Running simulation study in ", config$mode, " mode")
message("Results directory: ", config$results_dir)

results <- run_simulation_scenarios(config)
summaries <- summarise_simulation_results(results, config)
render_article_assets(results, summaries, config)

saveRDS(
  list(
    config = config,
    summaries = summaries,
    storage_policy = list(
      save_full_results = isTRUE(config$save_full_results),
      full_results_env = "SIM_SAVE_FULL",
      full_results_note = "Full diagnosis and simulation objects are not saved by default."
    )
  ),
  file.path(config$results_dir, "simulation_study_bundle_light.rds")
)

if (isTRUE(config$save_full_results)) {
  saveRDS(
    list(config = config, results = results, summaries = summaries),
    file.path(config$results_dir, "simulation_study_bundle.rds")
  )
} else {
  rm(results)
  invisible(gc())
}

message("Simulation study complete")
message("Article tables written to: ", config$article_generated_dir)
message("Article figures written to: ", config$article_figure_dir)
message("Lightweight bundle written to: ", file.path(config$results_dir, "simulation_study_bundle_light.rds"))
if (!isTRUE(config$save_full_results)) {
  message("Full simulation objects were not saved. Set SIM_SAVE_FULL=TRUE to archive them.")
}
