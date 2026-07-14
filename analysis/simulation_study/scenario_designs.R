# Scenario definitions and shared helpers for the article simulation study.

simulation_study_config <- function() {
  mode <- Sys.getenv("SIM_MODE", "smoke")
  if (!mode %in% c("smoke", "article")) {
    stop("`SIM_MODE` must be either 'smoke' or 'article'.", call. = FALSE)
  }

  root_dir <- normalizePath(".", mustWork = TRUE)
  if (basename(root_dir) != "HMMSSF_GenerativeRepair") {
    stop("Run this script from the HMMSSF_GenerativeRepair package root.", call. = FALSE)
  }

  defaults <- if (mode == "article") {
    list(n_replicates = 500L, n_sims = 199L, n_steps = 750L, epsilon = 10, n_workers = 4L)
  } else {
    list(n_replicates = 2L, n_sims = 19L, n_steps = 180L, epsilon = 6, n_workers = 1L)
  }

  n_replicates <- as.integer(Sys.getenv("SIM_REPLICATES", defaults$n_replicates))
  n_workers <- as.integer(Sys.getenv("SIM_WORKERS", defaults$n_workers))
  if (!is.finite(n_workers) || n_workers < 1L) {
    n_workers <- 1L
  }
  available_workers <- parallel::detectCores(logical = FALSE)
  if (!is.finite(available_workers) || available_workers < 1L) {
    available_workers <- 1L
  }
  n_workers <- min(n_workers, available_workers, max(1L, n_replicates))

  list(
    mode = mode,
    root_dir = root_dir,
    results_dir = file.path(root_dir, "analysis", "simulation_study", "results", mode),
    article_generated_dir = file.path(root_dir, "article", "generated"),
    article_figure_dir = file.path(root_dir, "article", "figures", "simulation"),
    n_replicates = n_replicates,
    n_sims = as.integer(Sys.getenv("SIM_N_SIMS", defaults$n_sims)),
    n_steps = as.integer(Sys.getenv("SIM_N_STEPS", defaults$n_steps)),
    n_workers = n_workers,
    epsilon = as.numeric(Sys.getenv("SIM_EPSILON", defaults$epsilon)),
    alpha = as.numeric(Sys.getenv("SIM_ALPHA", "0.05")),
    base_seed = as.integer(Sys.getenv("SIM_BASE_SEED", "73000")),
    save_full_results = simulation_env_flag("SIM_SAVE_FULL", default = FALSE),
    diagnostics = c(
      "ud_wasserstein",
      "msd",
      "sinuosity",
      "state_occupancy",
      "state_residence_time",
      "state_residence_geometric",
      "switching_rate",
      "transition_counts",
      "state_conditioned_step_length",
      "state_conditioned_turning_angle",
      "state_conditioned_msd"
    )
  )
}

simulation_env_flag <- function(name, default = FALSE) {
  value <- Sys.getenv(name, unset = NA_character_)
  if (is.na(value) || !nzchar(value)) {
    return(default)
  }
  value <- tolower(trimws(value))
  if (value %in% c("1", "true", "t", "yes", "y", "oui")) {
    return(TRUE)
  }
  if (value %in% c("0", "false", "f", "no", "n", "non")) {
    return(FALSE)
  }
  stop("Environment variable `", name, "` must be TRUE/FALSE-like.", call. = FALSE)
}

prepare_simulation_study <- function(config) {
  dir.create(config$results_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(config$article_generated_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(config$article_figure_dir, recursive = TRUE, showWarnings = FALSE)
  library(HMMSSFGenerativeRepair)
  invisible(config)
}

scenario_catalog <- function() {
  data.frame(
    scenario = paste0("S", 0:8),
    purpose = c(
      "Calibration under a correct two-state HMM-SSF",
      "Loss induced by collapsing two behavioural regimes into one",
      "Incorrect number of latent states",
      "Missing time variation in the transition matrix",
      "Misspecified state-specific movement kernel",
      "Misspecified habitat-selection structure",
      "Misspecified barrier response",
      "Non-geometric residence times",
      "Sensitivity to state uncertainty and weak state separation"
    ),
    primary_target = c(
      "All diagnostic p-values",
      "MSD and sinuosity",
      "Occupancy, state-conditioned movement, trajectory geometry",
      "Occupancy, switching, residence time, MSD",
      "Step length, turning angle, within-state and global MSD",
      "UD and state-conditioned movement summaries",
      "Barrier crossing",
      "Residence-time and geometric-dwell diagnostics",
      "Robustness to state-assignment strategy"
    ),
    stringsAsFactors = FALSE
  )
}

kernel <- function(shape, scale, angle_sd, habitat_beta = 0) {
  list(
    step = list(dist = "gamma", shape = shape, scale = scale),
    angle = list(dist = "wrapped_normal", mean = 0, sd = angle_sd),
    habitat_beta = habitat_beta
  )
}

lognormal_kernel <- function(meanlog, sdlog, angle_sd, habitat_beta = 0) {
  list(
    step = list(dist = "lognormal", meanlog = meanlog, sdlog = sdlog),
    angle = list(dist = "wrapped_normal", mean = 0, sd = angle_sd),
    habitat_beta = habitat_beta
  )
}

base_kernels <- function(habitat = c(0.7, -0.25)) {
  list(
    kernel(shape = 2.4, scale = 0.25, angle_sd = 1.55, habitat_beta = habitat[1]),
    kernel(shape = 3.0, scale = 0.95, angle_sd = 0.30, habitat_beta = habitat[2])
  )
}

three_state_kernels <- function() {
  list(
    kernel(shape = 2.5, scale = 0.22, angle_sd = 1.70, habitat_beta = 0.7),
    kernel(shape = 2.8, scale = 0.55, angle_sd = 0.75, habitat_beta = 0.15),
    kernel(shape = 3.2, scale = 1.10, angle_sd = 0.25, habitat_beta = -0.25)
  )
}

habitat_value <- function(x, y) {
  scale_x <- x / 8
  scale_y <- y / 8
  sin(scale_x) + 0.65 * cos(scale_y) - 0.03 * sqrt(x^2 + y^2)
}

habitat_function <- function(endpoints, state, kernel) {
  beta <- kernel$habitat_beta
  if (is.null(beta) || !is.finite(beta) || beta == 0) {
    return(rep(0, nrow(endpoints)))
  }
  beta * habitat_value(endpoints$x, endpoints$y)
}

make_transition_array <- function(n_steps, low = 0.04, high = 0.20) {
  n_transitions <- max(1L, n_steps - 1L)
  arr <- array(NA_real_, dim = c(2L, 2L, n_transitions))
  tod <- seq(0, 2 * pi, length.out = n_transitions)
  p12 <- low + (high - low) * (sin(tod) + 1) / 2
  p21 <- high - (high - low) * (sin(tod) + 1) / 2
  for (i in seq_len(n_transitions)) {
    arr[, , i] <- matrix(c(1 - p12[i], p12[i], p21[i], 1 - p21[i]), nrow = 2, byrow = TRUE)
  }
  arr
}

average_transition <- function(transition) {
  if (is.matrix(transition)) {
    return(transition)
  }
  out <- apply(transition, c(1, 2), mean)
  out / rowSums(out)
}

make_emission <- function(states, n_states, separation = 1.5) {
  log_emission <- matrix(0, nrow = length(states), ncol = n_states)
  clipped <- pmin(pmax(as.integer(states), 1L), n_states)
  log_emission[cbind(seq_along(clipped), clipped)] <- separation
  posterior <- exp(log_emission)
  posterior <- posterior / rowSums(posterior)
  list(log_emission = log_emission, posterior = posterior)
}

make_hmmssf_fit <- function(
  observed_track,
  viterbi_path,
  initial,
  transition,
  kernels,
  separation = 1.5,
  parameters = list()
) {
  emissions <- make_emission(viterbi_path, length(initial), separation = separation)
  list(
    initial = initial,
    transition = transition,
    kernels = kernels,
    observed_track = observed_track,
    viterbi_path = as.integer(viterbi_path),
    posterior = emissions$posterior,
    log_emission = emissions$log_emission,
    habitat_function = habitat_function,
    parameters = parameters
  )
}

simulate_track_from_state_path <- function(states, kernels, seed = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }
  states <- as.integer(states)
  n_steps <- length(states)
  xy <- matrix(NA_real_, nrow = n_steps, ncol = 2L)
  xy[1L, ] <- c(0, 0)
  previous_location <- c(-1, 0)

  if (n_steps >= 2L) {
    for (t in seq_len(n_steps - 1L)) {
      state <- states[t + 1L]
      xy[t + 1L, ] <- simulate_step_from_state(
        current_location = xy[t, ],
        previous_location = previous_location,
        state = state,
        kernel = kernels[[state]],
        habitat_function = habitat_function,
        n_available = 100,
        max_attempts = 1000
      )
      previous_location <- xy[t, ]
    }
  }

  data.frame(x = xy[, 1L], y = xy[, 2L])
}

transition_at_time <- function(transition, t) {
  if (is.matrix(transition)) {
    return(transition)
  }
  transition[, , min(t, dim(transition)[3L]), drop = FALSE][, , 1L]
}

simulate_states_from_transition <- function(initial, transition, n_steps, seed = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }
  states <- integer(n_steps)
  states[1L] <- sample.int(length(initial), size = 1L, prob = initial)
  if (n_steps >= 2L) {
    for (t in seq_len(n_steps - 1L)) {
      states[t + 1L] <- sample.int(length(initial), size = 1L, prob = transition_at_time(transition, t)[states[t], ])
    }
  }
  states
}

simulate_markov_observation <- function(initial, transition, kernels, n_steps, seed) {
  states <- simulate_states_from_transition(initial, transition, n_steps, seed = seed)
  track <- simulate_track_from_state_path(states, kernels, seed = seed + 1L)
  list(track = track, states = states)
}

safe_scenario_seed <- function(config, scenario, replicate_id) {
  scenario_index <- as.integer(sub("^S", "", scenario))
  config$base_seed + scenario_index * 100000L + as.integer(replicate_id) * 1000L
}
