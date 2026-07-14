# Summaries for the article simulation-study outputs.

summarise_simulation_results <- function(results, config) {
  records <- flatten_records(results)
  status <- summarise_status(records)
  diagnostics <- summarise_diagnostics(records)
  rejection <- summarise_rejection(diagnostics, config)
  calibration <- summarise_calibration(diagnostics)

  write.csv(status, file.path(config$results_dir, "simulation_status.csv"), row.names = FALSE)
  write.csv(diagnostics, file.path(config$results_dir, "simulation_diagnostics.csv"), row.names = FALSE)
  write.csv(rejection, file.path(config$results_dir, "simulation_rejection_summary.csv"), row.names = FALSE)
  write.csv(calibration, file.path(config$results_dir, "simulation_calibration_summary.csv"), row.names = FALSE)
  write_simulation_run_metadata(config)

  list(
    records = strip_simulation_records(records),
    status = status,
    diagnostics = diagnostics,
    rejection = rejection,
    calibration = calibration
  )
}

write_simulation_run_metadata <- function(config) {
  metadata <- data.frame(
    setting = c(
      "mode",
      "n_replicates",
      "n_sims",
      "n_steps",
      "n_workers",
      "epsilon",
      "alpha",
      "base_seed",
      "save_full_results"
    ),
    value = as.character(c(
      config$mode,
      config$n_replicates,
      config$n_sims,
      config$n_steps,
      config$n_workers,
      config$epsilon,
      config$alpha,
      config$base_seed,
      isTRUE(config$save_full_results)
    )),
    stringsAsFactors = FALSE
  )
  utils::write.csv(
    metadata,
    file.path(config$results_dir, "simulation_run_metadata.csv"),
    row.names = FALSE
  )
  invisible(metadata)
}

strip_simulation_records <- function(records) {
  lapply(records, function(record) {
    record$diagnosis <- strip_simulation_diagnosis(record$diagnosis)
    record
  })
}

strip_simulation_diagnosis <- function(diagnosis) {
  if (is.null(diagnosis)) {
    return(NULL)
  }
  if (is.data.frame(diagnosis)) {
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

summarise_status <- function(records) {
  catalog <- scenario_catalog()
  rows <- lapply(records, function(record) {
    info <- catalog[catalog$scenario == record$scenario, , drop = FALSE]
    data.frame(
      scenario = record$scenario,
      purpose = info$purpose,
      primary_target = info$primary_target,
      replicate = record$replicate,
      model_id = record$model_id,
      model_label = record$model_label,
      status = record$status,
      note = record$note,
      stringsAsFactors = FALSE
    )
  })
  status <- do.call(rbind, rows)
  status[order(status$scenario, status$replicate, status$model_id), , drop = FALSE]
}

summarise_diagnostics <- function(records) {
  rows <- list()
  for (record in records) {
    if (!identical(record$status, "success") || is.null(record$diagnosis)) {
      next
    }
    diag <- if (is.data.frame(record$diagnosis)) {
      record$diagnosis
    } else if (!is.null(record$diagnosis$diagnostics)) {
      record$diagnosis$diagnostics
    } else {
      NULL
    }
    if (is.null(diag) || nrow(diag) == 0L) {
      next
    }
    diag$scenario <- record$scenario
    diag$replicate <- record$replicate
    diag$model_id <- record$model_id
    diag$model_label <- record$model_label
    diag$status <- record$status
    diag$record_note <- record$note
    rows[[length(rows) + 1L]] <- diag
  }
  if (length(rows) == 0L) {
    return(data.frame())
  }
  diagnostics <- do.call(rbind, rows)
  diagnostics[order(diagnostics$scenario, diagnostics$replicate, diagnostics$model_id, diagnostics$diagnostic), , drop = FALSE]
}

summarise_rejection <- function(diagnostics, config) {
  if (nrow(diagnostics) == 0L || !"p_value" %in% names(diagnostics)) {
    return(data.frame())
  }
  diagnostics <- diagnostics[is.finite(diagnostics$p_value), , drop = FALSE]
  if (nrow(diagnostics) == 0L) {
    return(data.frame())
  }
  keys <- interaction(
    diagnostics$scenario,
    diagnostics$model_id,
    diagnostics$method,
    diagnostics$diagnostic,
    drop = TRUE
  )
  rows <- lapply(split(diagnostics, keys), function(x) {
    data.frame(
      scenario = x$scenario[1L],
      model_id = x$model_id[1L],
      model_label = x$model_label[1L],
      method = x$method[1L],
      diagnostic = x$diagnostic[1L],
      n_rows = nrow(x),
      rejection_frequency = mean(x$p_value < config$alpha, na.rm = TRUE),
      median_p_value = stats::median(x$p_value, na.rm = TRUE),
      minimum_p_value = min(x$p_value, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out[order(out$scenario, out$model_id, out$method, out$diagnostic), , drop = FALSE]
}

summarise_calibration <- function(diagnostics) {
  if (nrow(diagnostics) == 0L || !"p_value" %in% names(diagnostics)) {
    return(data.frame())
  }
  s0 <- diagnostics[
    diagnostics$scenario == "S0" &
      diagnostics$model_id == "correct_two_state" &
      is.finite(diagnostics$p_value),
    ,
    drop = FALSE
  ]
  if (nrow(s0) == 0L) {
    return(data.frame())
  }
  rows <- lapply(split(s0, s0$diagnostic), function(x) {
    data.frame(
      diagnostic = x$diagnostic[1L],
      n_rows = nrow(x),
      median_p_value = stats::median(x$p_value, na.rm = TRUE),
      minimum_p_value = min(x$p_value, na.rm = TRUE),
      maximum_p_value = max(x$p_value, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out[order(out$diagnostic), , drop = FALSE]
}
