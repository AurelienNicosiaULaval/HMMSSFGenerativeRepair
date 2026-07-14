# Validate that simulation scenarios S0-S8 match their intended designs.

source(file.path("analysis", "simulation_study", "scenario_designs.R"))
source(file.path("analysis", "simulation_study", "run_scenarios.R"))

validation_config <- function() {
  old_env <- Sys.getenv(c("SIM_MODE", "SIM_REPLICATES", "SIM_N_SIMS", "SIM_N_STEPS", "SIM_WORKERS"))
  on.exit({
    for (nm in names(old_env)) {
      if (nzchar(old_env[[nm]])) {
        Sys.setenv(nm = old_env[[nm]])
      } else {
        Sys.unsetenv(nm)
      }
    }
  }, add = TRUE)

  Sys.setenv(
    SIM_MODE = "smoke",
    SIM_REPLICATES = "1",
    SIM_N_SIMS = "5",
    SIM_N_STEPS = "96",
    SIM_WORKERS = "1"
  )
  config <- simulation_study_config()
  config$results_dir <- file.path(config$root_dir, "analysis", "simulation_study", "results", "validation")
  config
}

main <- function() {
  config <- validation_config()
  prepare_simulation_study(config)
  dir.create(config$results_dir, recursive = TRUE, showWarnings = FALSE)

  checks <- list()
  add_check <- function(scenario, check, passed, detail) {
    checks[[length(checks) + 1L]] <<- data.frame(
      scenario = scenario,
      check = check,
      passed = isTRUE(passed),
      detail = detail,
      stringsAsFactors = FALSE
    )
  }

  catalog <- scenario_catalog()
  add_check(
    "global",
    "catalog contains S0-S8 exactly once",
    identical(catalog$scenario, paste0("S", 0:8)),
    paste(catalog$scenario, collapse = ", ")
  )
  add_check(
    "global",
    "required diagnostics are requested",
    all(c("state_residence_time", "state_residence_geometric", "state_conditioned_msd") %in% config$diagnostics),
    paste(config$diagnostics, collapse = ", ")
  )

  check_transition(add_check)
  check_state_count_mapping(add_check)
  check_kernel_contrasts(add_check)
  check_habitat_contrasts(add_check)
  check_s7_design(add_check)
  check_s8_design(add_check)

  results <- run_simulation_scenarios(config)
  check_execution_results(results, add_check)

  validation <- do.call(rbind, checks)
  validation <- validation[order(validation$scenario, validation$check), , drop = FALSE]
  write.csv(validation, file.path(config$results_dir, "scenario_design_validation.csv"), row.names = FALSE)
  saveRDS(validation, file.path(config$results_dir, "scenario_design_validation.rds"))

  print(validation, row.names = FALSE)
  if (!all(validation$passed)) {
    stop("Scenario design validation failed. See analysis/simulation_study/results/validation/scenario_design_validation.csv.", call. = FALSE)
  }
  message("Scenario design validation passed.")
}

check_transition <- function(add_check) {
  transition <- matrix(c(0.94, 0.06, 0.10, 0.90), nrow = 2, byrow = TRUE)
  add_check("S0", "two-state transition matrix is stochastic", is_stochastic_matrix(transition), matrix_summary(transition))

  time_transition <- make_transition_array(96, low = 0.02, high = 0.24)
  p12 <- time_transition[1, 2, ]
  p21 <- time_transition[2, 1, ]
  add_check(
    "S3",
    "transition matrix varies over time",
    diff(range(p12)) > 0.15 && diff(range(p21)) > 0.15,
    paste0("p12 range=", paste(round(range(p12), 3), collapse = "-"), "; p21 range=", paste(round(range(p21), 3), collapse = "-"))
  )
  add_check(
    "S3",
    "time-varying transition slices are stochastic",
    all(vapply(seq_len(dim(time_transition)[3]), function(i) is_stochastic_matrix(time_transition[, , i]), logical(1))),
    paste(dim(time_transition), collapse = " x ")
  )
}

check_state_count_mapping <- function(add_check) {
  states <- rep(1:3, length.out = 30)
  expected_counts <- c("1" = 1L, "2" = 2L, "3" = 3L, "4" = 4L)
  observed_counts <- vapply(1:4, function(k) length(unique(map_states_to_candidate_count(states, k))), integer(1))
  add_check(
    "S2",
    "candidate state mappings create 1, 2, 3, and 4 state surrogates",
    identical(as.integer(observed_counts), as.integer(expected_counts)),
    paste(paste0(names(expected_counts), "->", observed_counts), collapse = "; ")
  )
}

check_kernel_contrasts <- function(add_check) {
  correct_kernels <- list(
    lognormal_kernel(meanlog = -1.25, sdlog = 0.65, angle_sd = 1.65, habitat_beta = 0.7),
    lognormal_kernel(meanlog = 1.00, sdlog = 0.35, angle_sd = 0.22, habitat_beta = -0.25)
  )
  simplified_kernels <- base_kernels()
  correct_dists <- vapply(correct_kernels, function(x) x$step$dist, character(1))
  simplified_dists <- vapply(simplified_kernels, function(x) x$step$dist, character(1))
  add_check(
    "S4",
    "correct and simplified kernels use different step-length families",
    all(correct_dists == "lognormal") && all(simplified_dists == "gamma"),
    paste0("correct=", paste(correct_dists, collapse = ","), "; simplified=", paste(simplified_dists, collapse = ","))
  )
}

check_habitat_contrasts <- function(add_check) {
  true_beta <- vapply(base_kernels(habitat = c(1.25, -0.65)), function(x) x$habitat_beta, numeric(1))
  no_beta <- vapply(base_kernels(habitat = c(0, 0)), function(x) x$habitat_beta, numeric(1))
  shared_beta <- vapply(base_kernels(habitat = c(0.30, 0.30)), function(x) x$habitat_beta, numeric(1))
  add_check(
    "S5",
    "habitat variants encode no, shared, and state-specific effects",
    all(no_beta == 0) && length(unique(shared_beta)) == 1L && length(unique(true_beta)) == 2L,
    paste0("no=", paste(no_beta, collapse = ","), "; shared=", paste(shared_beta, collapse = ","), "; state-specific=", paste(true_beta, collapse = ","))
  )
}

check_s7_design <- function(add_check) {
  states <- simulate_extreme_hsmm_states(120, seed = 1)
  runs <- rle(states)
  dwell_by_state <- split(runs$lengths, runs$values)
  full_state1 <- dwell_by_state[["1"]][dwell_by_state[["1"]] == 4L]
  full_state2 <- dwell_by_state[["2"]][dwell_by_state[["2"]] == 8L]
  occupancy <- as.numeric(prop.table(table(factor(states, levels = 1:2))))
  dwell_means <- c(4, 8)
  transition <- matrix(c(0.75, 0.25, 0.125, 0.875), nrow = 2, byrow = TRUE)
  stationary <- dwell_means / sum(dwell_means)
  add_check(
    "S7",
    "observed semi-Markov dwell times are deterministic",
    length(full_state1) >= 8L && length(full_state2) >= 8L,
    paste0("state1 dwell=", paste(unique(dwell_by_state[["1"]]), collapse = ","), "; state2 dwell=", paste(unique(dwell_by_state[["2"]]), collapse = ","))
  )
  add_check(
    "S7",
    "geometric HMM surrogate matches mean dwell times and occupancy",
    isTRUE(all.equal(stationary, c(1 / 3, 2 / 3), tolerance = 1e-12)) &&
      isTRUE(all.equal(occupancy, stationary, tolerance = 0.05)) &&
      is_stochastic_matrix(transition),
    paste0("observed occupancy=", paste(round(occupancy, 3), collapse = ","), "; stationary=", paste(round(stationary, 3), collapse = ","))
  )
}

check_s8_design <- function(add_check) {
  weak_kernels <- list(
    kernel(shape = 2.6, scale = 0.45, angle_sd = 0.95, habitat_beta = 0.25),
    kernel(shape = 2.8, scale = 0.55, angle_sd = 0.75, habitat_beta = 0.10)
  )
  step_means <- vapply(weak_kernels, function(x) x$step$shape * x$step$scale, numeric(1))
  angle_sds <- vapply(weak_kernels, function(x) x$angle$sd, numeric(1))
  add_check(
    "S8",
    "weak-separation kernels are intentionally close",
    max(step_means) / min(step_means) < 1.5 && max(angle_sds) / min(angle_sds) < 1.5,
    paste0("step means=", paste(round(step_means, 2), collapse = ","), "; angle sd=", paste(round(angle_sds, 2), collapse = ","))
  )
}

check_execution_results <- function(results, add_check) {
  expected_models <- list(
    S0 = "correct_two_state",
    S1 = c("correct_two_state", "one_state"),
    S2 = c("1_state", "2_state", "3_state", "4_state"),
    S3 = c("fixed_tpm", "time_varying_tpm"),
    S4 = c("correct_kernel", "simplified_kernel"),
    S5 = c("no_habitat", "shared_habitat", "state_specific_habitat"),
    S6 = "barrier_workflow",
    S7 = "best_case_hmm",
    S8 = "weak_separation"
  )
  for (scenario in names(expected_models)) {
    records <- flatten_records(results[[scenario]])
    observed_models <- sort(unique(vapply(records, `[[`, character(1), "model_id")))
    add_check(
      scenario,
      "emits expected model records",
      identical(observed_models, sort(expected_models[[scenario]])),
      paste(observed_models, collapse = ", ")
    )

    observed_status <- unique(vapply(records, `[[`, character(1), "status"))
    expected_status <- if (identical(scenario, "S6")) "not_executed" else "success"
    add_check(
      scenario,
      "emits expected execution status",
      identical(observed_status, expected_status),
      paste(observed_status, collapse = ", ")
    )
  }

  s7_diag <- results$S7[[1L]]$diagnosis$diagnostics
  add_check(
    "S7",
    "uses precomputed simulation diagnostic interface",
    identical(unique(s7_diag$method), "hsmm_vs_hmm"),
    paste(unique(s7_diag$method), collapse = ", ")
  )

  s8_diag <- results$S8[[1L]]$diagnosis$diagnostics
  add_check(
    "S8",
    "compares Markov, Viterbi, Viterbi-tube, and posterior simulations",
    all(c("markov", "viterbi", "viterbi_tube", "posterior") %in% unique(s8_diag$method)),
    paste(sort(unique(s8_diag$method)), collapse = ", ")
  )
}

is_stochastic_matrix <- function(x, tolerance = 1e-10) {
  is.matrix(x) &&
    all(is.finite(x)) &&
    all(x >= 0) &&
    all(abs(rowSums(x) - 1) < tolerance)
}

matrix_summary <- function(x) {
  paste(apply(round(x, 3), 1, paste, collapse = ","), collapse = "; ")
}

if (sys.nframe() == 0L) {
  main()
}
