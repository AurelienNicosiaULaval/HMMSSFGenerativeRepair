# Scenario runners for the article simulation study.

run_simulation_scenarios <- function(config) {
  catalog <- scenario_catalog()
  results <- vector("list", nrow(catalog))
  names(results) <- catalog$scenario

  for (scenario in catalog$scenario) {
    message("Running ", scenario)
    scenario_fun <- get(paste0("run_", tolower(scenario)), mode = "function")
    records <- scenario_fun(config)
    results[[scenario]] <- records
    save_light_scenario_checkpoint(records, config, scenario)
    if (isTRUE(config$save_full_results)) {
      saveRDS(records, file.path(config$results_dir, paste0(scenario, "_results.rds")))
    }
  }

  if (isTRUE(config$save_full_results)) {
    saveRDS(results, file.path(config$results_dir, "all_scenario_results.rds"))
  }
  results
}

save_light_scenario_checkpoint <- function(records, config, scenario) {
  light_records <- lapply(records, function(record) {
    record$diagnosis <- light_scenario_diagnosis(record$diagnosis)
    record
  })
  saveRDS(
    light_records,
    file.path(config$results_dir, paste0(scenario, "_summary_records.rds"))
  )
  cat(
    paste(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), scenario, "\n"),
    file = file.path(config$results_dir, "completed_scenarios.log"),
    append = TRUE
  )
}

light_scenario_diagnosis <- function(diagnosis) {
  if (is.null(diagnosis) || is.data.frame(diagnosis)) {
    return(diagnosis)
  }
  keep <- list()
  if (!is.null(diagnosis$diagnostics)) {
    keep$diagnostics <- diagnosis$diagnostics
  }
  if (!is.null(diagnosis$method_comparison)) {
    keep$method_comparison <- diagnosis$method_comparison
  }
  if (!is.null(diagnosis$warnings)) {
    keep$warnings <- diagnosis$warnings
  }
  if (!is.null(diagnosis$metadata)) {
    keep$metadata <- diagnosis$metadata
  }
  class(keep) <- c("hmmssf_diagnosis_light", "list")
  keep
}

run_s0 <- function(config) {
  transition <- matrix(c(0.94, 0.06, 0.10, 0.90), nrow = 2, byrow = TRUE)
  kernels <- base_kernels()
  run_replicated_scenario(config, "S0", function(config, replicate_id, seed) {
    obs <- simulate_markov_observation(c(0.6, 0.4), transition, kernels, config$n_steps, seed)
    fit <- make_hmmssf_fit(
      observed_track = obs$track,
      viterbi_path = obs$states,
      initial = c(0.6, 0.4),
      transition = transition,
      kernels = kernels,
      parameters = list(scenario = "S0", specification = "correct_two_state")
    )
    diagnose_record(config, "S0", replicate_id, "correct_two_state", "Correct two-state HMM-SSF", fit)
  })
}

run_s1 <- function(config) {
  transition <- matrix(c(0.94, 0.06, 0.10, 0.90), nrow = 2, byrow = TRUE)
  kernels <- base_kernels()
  run_replicated_scenario(config, "S1", function(config, replicate_id, seed) {
    obs <- simulate_markov_observation(c(0.6, 0.4), transition, kernels, config$n_steps, seed)
    correct_fit <- make_hmmssf_fit(
      observed_track = obs$track,
      viterbi_path = obs$states,
      initial = c(0.6, 0.4),
      transition = transition,
      kernels = kernels,
      parameters = list(scenario = "S1", specification = "correct_two_state")
    )
    one_state_fit <- make_hmmssf_fit(
      observed_track = obs$track,
      viterbi_path = rep(1L, config$n_steps),
      initial = 1,
      transition = matrix(1, nrow = 1, ncol = 1),
      kernels = list(kernel(shape = 2.8, scale = 0.55, angle_sd = 0.90, habitat_beta = 0.20)),
      parameters = list(scenario = "S1", specification = "one_state")
    )
    list(
      diagnose_record(config, "S1", replicate_id, "correct_two_state", "Correct two-state HMM-SSF", correct_fit),
      diagnose_record(config, "S1", replicate_id, "one_state", "One-state SSF surrogate", one_state_fit)
    )
  })
}

run_s2 <- function(config) {
  true_transition <- matrix(
    c(0.90, 0.08, 0.02,
      0.06, 0.88, 0.06,
      0.02, 0.08, 0.90),
    nrow = 3,
    byrow = TRUE
  )
  true_kernels <- three_state_kernels()
  run_replicated_scenario(config, "S2", function(config, replicate_id, seed) {
    obs <- simulate_markov_observation(c(0.4, 0.35, 0.25), true_transition, true_kernels, config$n_steps, seed)
    lapply(1:4, function(k) {
      candidate_kernels <- candidate_kernels_for_state_count(k)
      candidate_states <- map_states_to_candidate_count(obs$states, k)
      candidate_transition <- estimate_transition_from_states(candidate_states, k, pseudocount = 1)
      fit <- make_hmmssf_fit(
        observed_track = obs$track,
        viterbi_path = candidate_states,
        initial = rep(1 / k, k),
        transition = candidate_transition,
        kernels = candidate_kernels,
        parameters = list(scenario = "S2", specification = paste0(k, "_state"))
      )
      diagnose_record(
        config,
        "S2",
        replicate_id,
        paste0(k, "_state"),
        paste0(k, "-state HMM-SSF surrogate"),
        fit
      )
    })
  })
}

run_s3 <- function(config) {
  transition <- make_transition_array(config$n_steps, low = 0.02, high = 0.24)
  kernels <- base_kernels()
  run_replicated_scenario(config, "S3", function(config, replicate_id, seed) {
    obs <- simulate_markov_observation(c(0.6, 0.4), transition, kernels, config$n_steps, seed)
    fixed_fit <- make_hmmssf_fit(
      observed_track = obs$track,
      viterbi_path = obs$states,
      initial = c(0.6, 0.4),
      transition = average_transition(transition),
      kernels = kernels,
      parameters = list(scenario = "S3", specification = "fixed_tpm")
    )
    time_fit <- make_hmmssf_fit(
      observed_track = obs$track,
      viterbi_path = obs$states,
      initial = c(0.6, 0.4),
      transition = transition,
      kernels = kernels,
      parameters = list(scenario = "S3", specification = "time_varying_tpm")
    )
    list(
      diagnose_record(config, "S3", replicate_id, "fixed_tpm", "Fixed TPM HMM-SSF", fixed_fit),
      diagnose_record(config, "S3", replicate_id, "time_varying_tpm", "Time-varying TPM HMM-SSF", time_fit)
    )
  })
}

run_s4 <- function(config) {
  transition <- matrix(c(0.94, 0.06, 0.10, 0.90), nrow = 2, byrow = TRUE)
  correct_kernels <- list(
    lognormal_kernel(meanlog = -1.25, sdlog = 0.65, angle_sd = 1.65, habitat_beta = 0.7),
    lognormal_kernel(meanlog = 1.00, sdlog = 0.35, angle_sd = 0.22, habitat_beta = -0.25)
  )
  simplified_kernels <- base_kernels()
  run_replicated_scenario(config, "S4", function(config, replicate_id, seed) {
    obs <- simulate_markov_observation(c(0.6, 0.4), transition, correct_kernels, config$n_steps, seed)
    correct_fit <- make_hmmssf_fit(
      observed_track = obs$track,
      viterbi_path = obs$states,
      initial = c(0.6, 0.4),
      transition = transition,
      kernels = correct_kernels,
      parameters = list(scenario = "S4", specification = "correct_kernel")
    )
    simplified_fit <- make_hmmssf_fit(
      observed_track = obs$track,
      viterbi_path = obs$states,
      initial = c(0.6, 0.4),
      transition = transition,
      kernels = simplified_kernels,
      parameters = list(scenario = "S4", specification = "simplified_kernel")
    )
    list(
      diagnose_record(config, "S4", replicate_id, "correct_kernel", "Correct movement kernel", correct_fit),
      diagnose_record(config, "S4", replicate_id, "simplified_kernel", "Simplified movement kernel", simplified_fit)
    )
  })
}

run_s5 <- function(config) {
  transition <- matrix(c(0.94, 0.06, 0.10, 0.90), nrow = 2, byrow = TRUE)
  true_kernels <- base_kernels(habitat = c(1.25, -0.65))
  no_habitat <- base_kernels(habitat = c(0, 0))
  shared_habitat <- base_kernels(habitat = c(0.30, 0.30))
  state_specific <- true_kernels
  run_replicated_scenario(config, "S5", function(config, replicate_id, seed) {
    obs <- simulate_markov_observation(c(0.6, 0.4), transition, true_kernels, config$n_steps, seed)
    specs <- list(
      no_habitat = list(label = "No habitat effect", kernels = no_habitat),
      shared_habitat = list(label = "Shared habitat effect", kernels = shared_habitat),
      state_specific_habitat = list(label = "Correct state-specific habitat effect", kernels = state_specific)
    )
    lapply(names(specs), function(model_id) {
      fit <- make_hmmssf_fit(
        observed_track = obs$track,
        viterbi_path = obs$states,
        initial = c(0.6, 0.4),
        transition = transition,
        kernels = specs[[model_id]]$kernels,
        parameters = list(scenario = "S5", specification = model_id)
      )
      diagnose_record(config, "S5", replicate_id, model_id, specs[[model_id]]$label, fit)
    })
  })
}

run_s6 <- function(config) {
  if (!requireNamespace("gmov", quietly = TRUE)) {
    reason <- paste(
      "The published barrier diagnostic is in gmov, but gmov is not installed",
      "in this R library. S6 is therefore recorded as not executed; no barrier",
      "diagnostic was reimplemented in the article scripts."
    )
  } else {
    barrier_exports <- grep(
      "barrier|cross",
      getNamespaceExports("gmov"),
      value = TRUE,
      ignore.case = TRUE
    )
    exported_note <- if (length(barrier_exports) > 0L) {
      paste0("Candidate gmov exports: ", paste(barrier_exports, collapse = ", "), ".")
    } else {
      "No exported gmov function with barrier or cross in its name was found."
    }
    reason <- paste(
      "gmov is installed, but no verified article-level adapter from the",
      "HMM-SSF simulation objects to the published gmov barrier workflow is",
      "available in these scripts.",
      exported_note,
      "S6 is therefore recorded as not executed; no barrier diagnostic was",
      "reimplemented in the article scripts."
    )
  }
  list(not_executed_record(
    "S6",
    "barrier_workflow",
    "Barrier-response workflow",
    reason,
    config
  ))
}

run_s7 <- function(config) {
  kernels <- base_kernels()
  run_replicated_scenario(config, "S7", function(config, replicate_id, seed) {
    observed_states <- simulate_extreme_hsmm_states(config$n_steps, seed)
    observed_track <- simulate_track_from_state_path(observed_states, kernels, seed = seed + 1L)
    dwell_means <- c(state1 = 4, state2 = 8)
    reference_initial <- dwell_means / sum(dwell_means)
    reference_transition <- matrix(
      c(1 - 1 / dwell_means[1], 1 / dwell_means[1],
        1 / dwell_means[2], 1 - 1 / dwell_means[2]),
      nrow = 2,
      byrow = TRUE
    )
    simulated_states <- vector("list", config$n_sims)
    simulated_tracks <- vector("list", config$n_sims)
    for (i in seq_len(config$n_sims)) {
      sim_seed <- seed + 1000L + i
      simulated_states[[i]] <- simulate_states_from_transition(
        initial = reference_initial,
        transition = reference_transition,
        n_steps = config$n_steps,
        seed = sim_seed
      )
      simulated_tracks[[i]] <- simulate_track_from_state_path(simulated_states[[i]], kernels, seed = sim_seed + 1L)
    }
    simulated_states_matrix <- do.call(rbind, simulated_states)
    diagnosis <- diagnose_hmmssf_simulations(
      observed_track = observed_track,
      simulated_tracks = simulated_tracks,
      observed_states = observed_states,
      simulated_states = simulated_states_matrix,
      reference_transition = reference_transition,
      label = "hsmm_vs_hmm",
      diagnostics = config$diagnostics,
      metadata = list(
        scenario = "S7",
        dwell_design = "deterministic alternating semi-Markov dwell times",
        state1_dwell_support = "4",
        state2_dwell_support = "8"
      )
    )
    list(
      scenario = "S7",
      replicate = replicate_id,
      model_id = "best_case_hmm",
      model_label = "Best-case geometric HMM surrogate",
      status = "success",
      note = "Computed with HMMSSFGenerativeRepair::diagnose_hmmssf_simulations(); observed dwell times are deterministic and far from geometric.",
      diagnosis = diagnosis
    )
  })
}

run_s8 <- function(config) {
  transition <- matrix(c(0.90, 0.10, 0.12, 0.88), nrow = 2, byrow = TRUE)
  weak_kernels <- list(
    kernel(shape = 2.6, scale = 0.45, angle_sd = 0.95, habitat_beta = 0.25),
    kernel(shape = 2.8, scale = 0.55, angle_sd = 0.75, habitat_beta = 0.10)
  )
  run_replicated_scenario(config, "S8", function(config, replicate_id, seed) {
    obs <- simulate_markov_observation(c(0.55, 0.45), transition, weak_kernels, config$n_steps, seed)
    fit <- make_hmmssf_fit(
      observed_track = obs$track,
      viterbi_path = obs$states,
      initial = c(0.55, 0.45),
      transition = transition,
      kernels = weak_kernels,
      separation = 0.25,
      parameters = list(scenario = "S8", specification = "weak_state_separation")
    )
    diagnose_record(
      config,
      "S8",
      replicate_id,
      "weak_separation",
      "Weakly separated two-state HMM-SSF",
      fit,
      methods = c("markov", "viterbi", "viterbi_tube", "posterior")
    )
  })
}

run_replicated_scenario <- function(config, scenario, scenario_runner) {
  replicate_ids <- seq_len(config$n_replicates)
  run_one <- function(replicate_id) {
    seed <- safe_scenario_seed(config, scenario, replicate_id)
    tryCatch(
      scenario_runner(config, replicate_id, seed),
      error = function(e) list(error_record(scenario, replicate_id, conditionMessage(e), config))
    )
  }

  if (config$n_workers > 1L) {
    cluster <- parallel::makeCluster(config$n_workers)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    parallel::clusterEvalQ(cluster, library(HMMSSFGenerativeRepair))
    parallel::clusterExport(cluster, ls(envir = .GlobalEnv), envir = .GlobalEnv)
    out <- parallel::parLapplyLB(cluster, replicate_ids, run_one)
  } else {
    out <- lapply(replicate_ids, run_one)
  }
  flatten_records(out)
}

diagnose_record <- function(
  config,
  scenario,
  replicate_id,
  model_id,
  model_label,
  fit,
  methods = "markov"
) {
  model_seed <- sum(utf8ToInt(model_id))
  diagnosis <- diagnose_hmmssf(
    fit = fit,
    observed_track = fit$observed_track,
    n_sims = config$n_sims,
    methods = methods,
    diagnostics = config$diagnostics,
    parameter_uncertainty = FALSE,
    epsilon = config$epsilon,
    seed = safe_scenario_seed(config, scenario, replicate_id) + model_seed
  )

  list(
    scenario = scenario,
    replicate = replicate_id,
    model_id = model_id,
    model_label = model_label,
    status = "success",
    note = "Computed with HMMSSFGenerativeRepair::diagnose_hmmssf().",
    diagnosis = diagnosis
  )
}

candidate_kernels_for_state_count <- function(k) {
  if (k == 1L) {
    return(list(kernel(shape = 2.8, scale = 0.55, angle_sd = 0.90, habitat_beta = 0.20)))
  }
  if (k == 2L) {
    return(base_kernels())
  }
  if (k == 3L) {
    return(three_state_kernels())
  }
  list(
    kernel(shape = 2.5, scale = 0.22, angle_sd = 1.70, habitat_beta = 0.7),
    kernel(shape = 2.7, scale = 0.45, angle_sd = 0.85, habitat_beta = 0.20),
    kernel(shape = 2.9, scale = 0.65, angle_sd = 0.65, habitat_beta = 0.05),
    kernel(shape = 3.2, scale = 1.10, angle_sd = 0.25, habitat_beta = -0.25)
  )
}

map_states_to_candidate_count <- function(states, k) {
  if (k == 1L) {
    return(rep(1L, length(states)))
  }
  if (k == 2L) {
    return(ifelse(states == 1L, 1L, 2L))
  }
  if (k == 3L) {
    return(states)
  }
  out <- states
  split_second_state <- which(states == 2L)
  if (length(split_second_state) > 0L) {
    out[split_second_state[seq_along(split_second_state) %% 2L == 0L]] <- 4L
  }
  out
}

estimate_transition_from_states <- function(states, n_states, pseudocount = 1) {
  counts <- matrix(pseudocount, nrow = n_states, ncol = n_states)
  if (length(states) >= 2L) {
    for (i in seq_len(length(states) - 1L)) {
      counts[states[i], states[i + 1L]] <- counts[states[i], states[i + 1L]] + 1
    }
  }
  counts / rowSums(counts)
}

simulate_extreme_hsmm_states <- function(n_steps, seed) {
  set.seed(seed)
  state <- 1L
  states <- integer(0)
  while (length(states) < n_steps) {
    dwell <- if (state == 1L) {
      4L
    } else {
      8L
    }
    states <- c(states, rep(state, dwell))
    state <- ifelse(state == 1L, 2L, 1L)
  }
  states[seq_len(n_steps)]
}

error_record <- function(scenario, replicate_id, message, config) {
  list(
    scenario = scenario,
    replicate = replicate_id,
    model_id = "scenario_error",
    model_label = "Scenario error",
    status = "error",
    note = message,
    diagnosis = NULL
  )
}

not_executed_record <- function(scenario, model_id, model_label, reason, config) {
  list(
    scenario = scenario,
    replicate = NA_integer_,
    model_id = model_id,
    model_label = model_label,
    status = "not_executed",
    note = reason,
    diagnosis = NULL
  )
}

flatten_records <- function(x) {
  out <- list()
  add_items <- function(item) {
    if (is.null(item)) {
      return(NULL)
    }
    if (is.list(item) && all(c("scenario", "model_id", "status") %in% names(item))) {
      out[[length(out) + 1L]] <<- item
    } else if (is.list(item)) {
      lapply(item, add_items)
    }
    NULL
  }
  add_items(x)
  out
}
