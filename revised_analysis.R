#!/usr/bin/env Rscript

# Reproducible R implementation for the analyses added during major revision.
#
# Outputs:
#   analysis_results/table6_dependence_audit.csv
#   analysis_results/dependence_validation.csv
#   analysis_results/table7_metric_comparison.csv
#   analysis_results/table7_calibration_thresholds.csv
#   analysis_results/block_size_sensitivity.csv
#   analysis_results/block_size_sensitivity_scores.rds
#   analysis_results/table8_complexity.csv
#   analysis_results/table10_wall_clock_summary.csv
#   analysis_results/table10_wall_clock_raw.csv
#   analysis_results/table10_wall_clock_latex_rows.txt
#   analysis_results/benchmark_metadata.txt
#   analysis_results/table9_ae_validation.csv
#   analysis_results/*.rds               (per-replicate results)
#   analysis_results/latex_rows.txt
#   analysis_results/session_info.txt
#
#

options(stringsAsFactors = FALSE, scipen = 999)
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")

output_dir <- Sys.getenv("OUTPUT_DIR", unset = "analysis_results")
fast_mode <- identical(Sys.getenv("FAST_MODE", unset = "0"), "1")
benchmark_only <- identical(Sys.getenv("BENCHMARK_ONLY", unset = "0"), "1")
run_benchmark <- benchmark_only ||
  identical(Sys.getenv("RUN_BENCHMARK", unset = "0"), "1")
benchmark_reps <- suppressWarnings(as.integer(
  Sys.getenv("BENCHMARK_REPS", unset = "30")
))
benchmark_warmup <- suppressWarnings(as.integer(
  Sys.getenv("BENCHMARK_WARMUP", unset = "1")
))
if (is.na(benchmark_reps) || benchmark_reps < 1L) benchmark_reps <- 30L
if (is.na(benchmark_warmup) || benchmark_warmup < 0L) benchmark_warmup <- 1L
n_cores <- suppressWarnings(as.integer(Sys.getenv("N_CORES", unset = "1")))
if (is.na(n_cores) || n_cores < 1L) n_cores <- 1L
if (.Platform$OS.type == "windows" && n_cores > 1L) {
  warning("Base-R fork parallelism is unavailable on Windows; using one core.")
  n_cores <- 1L
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

alpha <- 0.05
M <- 128L
N <- 128L
F_levels <- 256L
block_side <- 64L
k_values <- c(1000L, 8000L)

if (fast_mode) {
  G_dependence <- 12L
  G_dependence_test <- 12L
  G_metric_calibration <- 12L
  G_metric_evaluation <- 12L
  ae_pairs_per_batch <- 100L
  warning("FAST_MODE is active. Its results must not be copied into the manuscript.")
} else {
  G_dependence <- 1000L
  G_dependence_test <- 1000L
  G_metric_calibration <- 2000L
  G_metric_evaluation <- 500L
  ae_pairs_per_batch <- 1180L
}

message("Output directory: ", output_dir)
message("FAST_MODE: ", fast_mode)
message("Worker processes: ", n_cores)

# -----------------------------------------------------------------------------
# General utilities
# -----------------------------------------------------------------------------

make_seeds <- function(master_seed, n) {
  set.seed(master_seed)
  sample.int(.Machine$integer.max, n, replace = FALSE)
}

parallel_lapply <- function(indices, FUN) {
  if (n_cores > 1L && .Platform$OS.type != "windows") {
    parallel::mclapply(
      indices,
      FUN,
      mc.cores = n_cores,
      mc.preschedule = TRUE,
      mc.set.seed = FALSE
    )
  } else {
    lapply(indices, FUN)
  }
}

generate_urig <- function(nrow, ncol, levels = 256L) {
  matrix(
    sample.int(levels, nrow * ncol, replace = TRUE) - 1L,
    nrow = nrow,
    ncol = ncol,
    byrow = TRUE
  )
}

entropy_from_counts <- function(counts) {
  positive <- counts[counts > 0]
  probabilities <- positive / sum(positive)
  -sum(probabilities * log2(probabilities))
}

shannon_entropy <- function(image, levels = 256L) {
  entropy_from_counts(tabulate(as.integer(image) + 1L, nbins = levels))
}

histogram_chisq <- function(image, levels = 256L) {
  counts <- tabulate(as.integer(image) + 1L, nbins = levels)
  expected <- length(image) / levels
  sum((counts - expected)^2 / expected)
}

horizontal_correlation <- function(image) {
  left <- as.vector(image[, seq_len(ncol(image) - 1L), drop = FALSE])
  right <- as.vector(image[, 2L:ncol(image), drop = FALSE])
  abs(stats::cor(left, right))
}

image_to_msb_bits <- function(image) {
  # Pixels are flattened in row-major order. Each byte is expanded MSB first.
  bytes <- as.integer(as.vector(t(image)))
  bit_matrix <- vapply(
    7L:0L,
    function(shift) bitwAnd(bitwShiftR(bytes, shift), 1L),
    integer(length(bytes))
  )
  as.integer(as.vector(t(bit_matrix)))
}

approximate_entropy_phi <- function(bits, pattern_length) {
  n <- length(bits)
  extended <- c(bits, bits[seq_len(pattern_length - 1L)])
  codes <- integer(n)
  for (offset in seq_len(pattern_length)) {
    codes <- bitwShiftL(codes, 1L) +
      extended[offset:(offset + n - 1L)]
  }
  counts <- tabulate(codes + 1L, nbins = 2L^pattern_length)
  probabilities <- counts[counts > 0] / n
  sum(probabilities * log(probabilities))
}

nist_approximate_entropy_pvalue <- function(image, m = 7L) {
  bits <- image_to_msb_bits(image)
  n <- length(bits)
  phi_m <- approximate_entropy_phi(bits, m)
  phi_m1 <- approximate_entropy_phi(bits, m + 1L)
  approximate_entropy <- phi_m - phi_m1
  chi_square <- 2 * n * (log(2) - approximate_entropy)
  stats::pgamma(chi_square / 2, shape = 2^(m - 1L), lower.tail = FALSE)
}

# -----------------------------------------------------------------------------
# Local entropy map and MLSE
# -----------------------------------------------------------------------------

integral_image <- function(binary_matrix) {
  vertical <- apply(binary_matrix, 2L, cumsum)
  horizontal <- t(apply(vertical, 1L, cumsum))
  padded <- matrix(
    0,
    nrow = nrow(binary_matrix) + 1L,
    ncol = ncol(binary_matrix) + 1L
  )
  padded[-1L, -1L] <- horizontal
  padded
}

all_window_sums <- function(binary_matrix, b) {
  nr <- nrow(binary_matrix) - b + 1L
  nc <- ncol(binary_matrix) - b + 1L
  prefix <- integral_image(binary_matrix)

  row_low <- seq_len(nr)
  row_high <- row_low + b
  col_low <- seq_len(nc)
  col_high <- col_low + b

  prefix[row_high, col_high, drop = FALSE] -
    prefix[row_low, col_high, drop = FALSE] -
    prefix[row_high, col_low, drop = FALSE] +
    prefix[row_low, col_low, drop = FALSE]
}

local_entropy_map <- function(image, b, levels = 256L) {
  if (b > nrow(image) || b > ncol(image)) {
    stop("Block side must not exceed either image dimension.")
  }

  nr <- nrow(image) - b + 1L
  nc <- ncol(image) - b + 1L
  block_pixels <- b^2
  entropy_map <- matrix(0, nrow = nr, ncol = nc)

  # Each pass obtains the count of one intensity level in every b x b window.
  # Only observed levels need to be processed because absent levels contribute 0.
  observed_levels <- sort(unique(as.integer(image)))
  for (level in observed_levels) {
    counts <- all_window_sums(image == level, b)
    nonzero <- counts > 0
    probabilities <- counts[nonzero] / block_pixels
    entropy_map[nonzero] <- entropy_map[nonzero] -
      probabilities * log2(probabilities)
  }
  entropy_map
}

mlse_from_map <- function(entropy_map, k) {
  sampled_indices <- sample.int(length(entropy_map), k, replace = TRUE)
  mean(entropy_map[sampled_indices])
}

brute_force_local_entropy_map <- function(image, b, levels) {
  nr <- nrow(image) - b + 1L
  nc <- ncol(image) - b + 1L
  result <- matrix(NA_real_, nrow = nr, ncol = nc)
  for (row in seq_len(nr)) {
    for (column in seq_len(nc)) {
      block <- image[
        row:(row + b - 1L),
        column:(column + b - 1L),
        drop = FALSE
      ]
      result[row, column] <- shannon_entropy(block, levels)
    }
  }
  result
}

run_self_checks <- function() {
  set.seed(1729L)
  small_image <- generate_urig(7L, 8L, levels = 4L)
  integral_result <- local_entropy_map(small_image, b = 3L, levels = 4L)
  brute_result <- brute_force_local_entropy_map(
    small_image,
    b = 3L,
    levels = 4L
  )
  stopifnot(max(abs(integral_result - brute_result)) < 1e-12)

  test_pvalue <- nist_approximate_entropy_pvalue(
    generate_urig(8L, 8L, levels = 256L),
    m = 2L
  )
  stopifnot(is.finite(test_pvalue), test_pvalue >= 0, test_pvalue <= 1)
  message("Internal checks passed: integral-window entropy and ApEn range.")
}

run_self_checks()

# -----------------------------------------------------------------------------
# Optional Table 10 wall-clock benchmark
# -----------------------------------------------------------------------------

direct_local_entropy_average <- function(image, b, k, levels = 256L) {
  if (b > nrow(image) || b > ncol(image)) {
    stop("Block side must not exceed either image dimension.")
  }

  # Coordinate sampling is intentionally inside the timed function. Thus the
  # benchmark measures block selection, extraction, histogram construction,
  # entropy evaluation, and averaging, but excludes image generation.
  start_rows <- sample.int(nrow(image) - b + 1L, k, replace = TRUE)
  start_columns <- sample.int(ncol(image) - b + 1L, k, replace = TRUE)
  entropies <- numeric(k)

  for (i in seq_len(k)) {
    rows <- start_rows[i]:(start_rows[i] + b - 1L)
    columns <- start_columns[i]:(start_columns[i] + b - 1L)
    block <- image[rows, columns, drop = FALSE]
    counts <- tabulate(as.integer(block) + 1L, nbins = levels)
    positive <- counts[counts > 0L]
    probabilities <- positive / length(block)
    entropies[i] <- -sum(probabilities * log2(probabilities))
  }

  mean(entropies)
}

run_wall_clock_benchmark <- function(repetitions = 30L, warmup = 1L) {
  benchmark_seed <- 20260923L
  configurations <- data.frame(
    configuration = c(
      "LSE (16x16, k=100)",
      "MLSE (64x64, k=1000)",
      "MLSE (64x64, k=8000)"
    ),
    b = c(16L, 64L, 64L),
    k = c(100L, 1000L, 8000L),
    # Fast configurations are repeated within each timed measurement so that
    # the aggregate duration exceeds the operating system's timer resolution.
    batch_runs = c(1000L, 10L, 1L),
    stringsAsFactors = FALSE
  )

  set.seed(benchmark_seed)
  benchmark_image <- generate_urig(M, N, F_levels)

  if (warmup > 0L) {
    message("Running wall-clock benchmark warm-up ...")
    for (warmup_index in seq_len(warmup)) {
      for (configuration_index in seq_len(nrow(configurations))) {
        set.seed(
          benchmark_seed + 10000L * warmup_index + configuration_index
        )
        direct_local_entropy_average(
          benchmark_image,
          b = configurations$b[configuration_index],
          k = configurations$k[configuration_index],
          levels = F_levels
        )
      }
    }
  }

  message(
    "Running ", repetitions,
    " measured wall-clock repetitions per configuration ..."
  )
  raw_results <- vector(
    "list",
    length = repetitions * nrow(configurations)
  )
  result_index <- 1L

  for (repetition in seq_len(repetitions)) {
    # Randomising the order reduces systematic bias from thermal or background
    # changes during a long benchmark session.
    set.seed(benchmark_seed + repetition)
    execution_order <- sample.int(nrow(configurations))

    for (configuration_index in execution_order) {
      set.seed(
        benchmark_seed + 100000L * repetition + configuration_index
      )
      invisible(gc(FALSE))
      number_in_batch <- configurations$batch_runs[configuration_index]
      entropy_values <- numeric(number_in_batch)
      total_elapsed <- unname(system.time({
        for (batch_index in seq_len(number_in_batch)) {
          entropy_values[batch_index] <- direct_local_entropy_average(
            benchmark_image,
            b = configurations$b[configuration_index],
            k = configurations$k[configuration_index],
            levels = F_levels
          )
        }
      })[["elapsed"]])
      elapsed_per_run <- total_elapsed / number_in_batch

      raw_results[[result_index]] <- data.frame(
        repetition = repetition,
        configuration = configurations$configuration[configuration_index],
        b = configurations$b[configuration_index],
        k = configurations$k[configuration_index],
        batch_runs = number_in_batch,
        total_elapsed_seconds = total_elapsed,
        elapsed_seconds = elapsed_per_run,
        entropy_checksum = mean(entropy_values),
        stringsAsFactors = FALSE
      )
      result_index <- result_index + 1L
    }
  }

  raw_results <- do.call(rbind, raw_results)
  summary_rows <- lapply(
    seq_len(nrow(configurations)),
    function(configuration_index) {
      selected <- raw_results[
        raw_results$configuration ==
          configurations$configuration[configuration_index],
        "elapsed_seconds"
      ]
      data.frame(
        configuration = configurations$configuration[configuration_index],
        b = configurations$b[configuration_index],
        k = configurations$k[configuration_index],
        batch_runs = configurations$batch_runs[configuration_index],
        repetitions = length(selected),
        median_seconds = stats::median(selected),
        iqr_seconds = stats::IQR(selected),
        minimum_seconds = min(selected),
        maximum_seconds = max(selected),
        stringsAsFactors = FALSE
      )
    }
  )
  benchmark_summary <- do.call(rbind, summary_rows)
  benchmark_summary$runtime_ratio <-
    benchmark_summary$median_seconds / benchmark_summary$median_seconds[1L]

  utils::write.csv(
    raw_results,
    file.path(output_dir, "table10_wall_clock_raw.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    benchmark_summary,
    file.path(output_dir, "table10_wall_clock_summary.csv"),
    row.names = FALSE
  )

  table10_latex_rows <- vapply(
    seq_len(nrow(benchmark_summary)),
    function(i) {
      sprintf(
        "%s & %d & %d & %d & %d & %.6f & %.6f & %.2f \\\\",
        benchmark_summary$configuration[i],
        benchmark_summary$b[i],
        benchmark_summary$k[i],
        benchmark_summary$batch_runs[i],
        benchmark_summary$repetitions[i],
        benchmark_summary$median_seconds[i],
        benchmark_summary$iqr_seconds[i],
        benchmark_summary$runtime_ratio[i]
      )
    },
    character(1)
  )
  writeLines(
    c("% Table 10: wall-clock benchmark", table10_latex_rows),
    file.path(output_dir, "table10_wall_clock_latex_rows.txt")
  )

  system_information <- Sys.info()
  benchmark_metadata <- c(
    paste("Benchmark time (UTC):", format(Sys.time(), tz = "UTC", usetz = TRUE)),
    paste("R version:", R.version.string),
    paste("Platform:", R.version$platform),
    paste("System:", system_information[["sysname"]]),
    paste("Release:", system_information[["release"]]),
    paste("Machine:", system_information[["machine"]]),
    paste("Logical cores detected:", parallel::detectCores(logical = TRUE)),
    paste("Benchmark repetitions:", repetitions),
    paste("Warm-up repetitions:", warmup),
    paste(
      "Timed batch sizes:",
      paste(configurations$configuration, configurations$batch_runs,
            sep = "=", collapse = "; ")
    ),
    paste("Image dimensions:", paste0(M, "x", N)),
    paste("Intensity levels:", F_levels),
    paste("Master seed:", benchmark_seed),
    paste(
      "Timing scope:",
      "coordinate sampling, block extraction, histogram construction,",
      "entropy evaluation, and averaging; image generation excluded"
    ),
    paste(
      "Implementation:",
      "single-threaded direct block-by-block base-R workload benchmark"
    )
  )
  writeLines(
    benchmark_metadata,
    file.path(output_dir, "benchmark_metadata.txt")
  )

  message("Wall-clock benchmark complete.")
  print(benchmark_summary, row.names = FALSE)
  invisible(benchmark_summary)
}

if (run_benchmark) {
  run_wall_clock_benchmark(
    repetitions = benchmark_reps,
    warmup = benchmark_warmup
  )
}

if (benchmark_only) {
  message("BENCHMARK_ONLY is active; skipping the simulation tables.")
  quit(save = "no", status = 0L)
}

# -----------------------------------------------------------------------------
# Table 6: dependence audit
# -----------------------------------------------------------------------------

message("Starting dependence audit (Table 6) ...")

dependence_seeds <- make_seeds(20260826L, G_dependence)

dependence_worker <- function(i) {
  set.seed(dependence_seeds[i])
  image <- generate_urig(M, N, F_levels)
  entropy_map <- local_entropy_map(image, block_side, F_levels)
  c(
    k1000 = mlse_from_map(entropy_map, k_values[1L]),
    k8000 = mlse_from_map(entropy_map, k_values[2L])
  )
}

dependence_list <- parallel_lapply(seq_len(G_dependence), dependence_worker)
dependence_scores <- do.call(rbind, dependence_list)
colnames(dependence_scores) <- paste0("k", k_values)
saveRDS(dependence_scores, file.path(output_dir, "table6_dependence_scores.rds"))

# Single-block reference values reported in the manuscript for 64 x 64 blocks.
mu_H <- 7.954589
sigma_H <- 0.004025

summarise_dependence <- function(scores, k) {
  nominal_sd <- sigma_H / sqrt(k)
  empirical_sd <- stats::sd(scores)
  variance_inflation <- (empirical_sd / nominal_sd)^2
  effective_k <- k / variance_inflation
  independence_cutoff <- mu_H + stats::qnorm(alpha) * nominal_sd
  calibrated_cutoff <- as.numeric(
    stats::quantile(scores, probs = alpha, type = 7, names = FALSE)
  )
  data.frame(
    k = k,
    nominal_sd = nominal_sd,
    empirical_sd = empirical_sd,
    variance_inflation = variance_inflation,
    effective_k = effective_k,
    independence_cutoff = independence_cutoff,
    independence_rejection_pct = 100 * mean(scores < independence_cutoff),
    calibrated_cutoff = calibrated_cutoff,
    stringsAsFactors = FALSE
  )
}

table6 <- do.call(
  rbind,
  lapply(seq_along(k_values), function(j) {
    summarise_dependence(dependence_scores[, j], k_values[j])
  })
)

utils::write.csv(
  table6,
  file.path(output_dir, "table6_dependence_audit.csv"),
  row.names = FALSE
)

# Independent null set to verify the calibrated cutoff instead of testing it on
# the same images used to estimate it. This supplementary result is recommended
# for the final paper even though it is not a column in the present Table 6.
message("Starting independent dependence-calibration validation ...")
dependence_test_seeds <- make_seeds(20260828L, G_dependence_test)

dependence_test_worker <- function(i) {
  set.seed(dependence_test_seeds[i])
  image <- generate_urig(M, N, F_levels)
  entropy_map <- local_entropy_map(image, block_side, F_levels)
  c(
    k1000 = mlse_from_map(entropy_map, k_values[1L]),
    k8000 = mlse_from_map(entropy_map, k_values[2L])
  )
}

dependence_test_list <- parallel_lapply(
  seq_len(G_dependence_test),
  dependence_test_worker
)
dependence_test_scores <- do.call(rbind, dependence_test_list)
saveRDS(
  dependence_test_scores,
  file.path(output_dir, "dependence_validation_scores.rds")
)

dependence_validation <- do.call(
  rbind,
  lapply(seq_along(k_values), function(j) {
    data.frame(
      k = k_values[j],
      calibration_images = G_dependence,
      independent_test_images = G_dependence_test,
      calibrated_cutoff = table6$calibrated_cutoff[j],
      calibrated_rejection_pct = 100 * mean(
        dependence_test_scores[, j] < table6$calibrated_cutoff[j]
      ),
      stringsAsFactors = FALSE
    )
  })
)

utils::write.csv(
  dependence_validation,
  file.path(output_dir, "dependence_validation.csv"),
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# Table 7: comparison with complementary randomness measures
# -----------------------------------------------------------------------------

apply_histogram_bias <- function(image, fraction = 0.005) {
  number_to_replace <- as.integer(round(fraction * length(image)))
  selected <- sample.int(length(image), number_to_replace, replace = FALSE)
  image[selected] <- 0L
  image
}

apply_local_order <- function(image, patch_side = 32L) {
  start_row <- as.integer(floor((nrow(image) - patch_side) / 2) + 1L)
  start_col <- as.integer(floor((ncol(image) - patch_side) / 2) + 1L)
  rows <- start_row:(start_row + patch_side - 1L)
  cols <- start_col:(start_col + patch_side - 1L)
  patch_values <- as.vector(t(image[rows, cols, drop = FALSE]))
  image[rows, cols] <- matrix(
    sort(patch_values),
    nrow = patch_side,
    ncol = patch_side,
    byrow = TRUE
  )
  image
}

compute_metric_vector <- function(seed, image_model) {
  set.seed(seed)
  image <- generate_urig(M, N, F_levels)

  if (identical(image_model, "histogram_bias")) {
    image <- apply_histogram_bias(image, fraction = 0.005)
  } else if (identical(image_model, "local_order")) {
    image <- apply_local_order(image, patch_side = 32L)
  } else if (!identical(image_model, "null")) {
    stop("Unknown image model: ", image_model)
  }

  entropy_map <- local_entropy_map(image, block_side, F_levels)
  c(
    global_entropy = shannon_entropy(image, F_levels),
    chi_square = histogram_chisq(image, F_levels),
    horizontal_correlation = horizontal_correlation(image),
    approximate_entropy_p = nist_approximate_entropy_pvalue(image, m = 7L),
    calibrated_mlse = mlse_from_map(entropy_map, k = 8000L)
  )
}

run_metric_group <- function(master_seed, n, image_model) {
  seeds <- make_seeds(master_seed, n)
  worker <- function(i) compute_metric_vector(seeds[i], image_model)
  do.call(rbind, parallel_lapply(seq_len(n), worker))
}

message("Starting cross-metric calibration and evaluation (Table 7) ...")

metric_calibration <- run_metric_group(
  master_seed = 20260827L,
  n = G_metric_calibration,
  image_model = "null"
)
metric_null_test <- run_metric_group(
  master_seed = 20260829L,
  n = G_metric_evaluation,
  image_model = "null"
)
metric_histogram_bias <- run_metric_group(
  master_seed = 20260830L,
  n = G_metric_evaluation,
  image_model = "histogram_bias"
)
metric_local_order <- run_metric_group(
  master_seed = 20260831L,
  n = G_metric_evaluation,
  image_model = "local_order"
)

saveRDS(
  list(
    calibration = metric_calibration,
    null_test = metric_null_test,
    histogram_bias = metric_histogram_bias,
    local_order = metric_local_order
  ),
  file.path(output_dir, "table7_metric_scores.rds")
)

metric_thresholds <- data.frame(
  metric = colnames(metric_calibration),
  tail = c("lower", "upper", "upper", "lower", "lower"),
  threshold = c(
    stats::quantile(metric_calibration[, "global_entropy"], alpha,
                    type = 7, names = FALSE),
    stats::quantile(metric_calibration[, "chi_square"], 1 - alpha,
                    type = 7, names = FALSE),
    stats::quantile(metric_calibration[, "horizontal_correlation"], 1 - alpha,
                    type = 7, names = FALSE),
    stats::quantile(metric_calibration[, "approximate_entropy_p"], alpha,
                    type = 7, names = FALSE),
    stats::quantile(metric_calibration[, "calibrated_mlse"], alpha,
                    type = 7, names = FALSE)
  ),
  stringsAsFactors = FALSE
)

utils::write.csv(
  metric_thresholds,
  file.path(output_dir, "table7_calibration_thresholds.csv"),
  row.names = FALSE
)

metric_rejections <- function(scores) {
  thresholds <- setNames(metric_thresholds$threshold, metric_thresholds$metric)
  100 * c(
    global_entropy = mean(scores[, "global_entropy"] <
                            thresholds["global_entropy"]),
    chi_square = mean(scores[, "chi_square"] > thresholds["chi_square"]),
    horizontal_correlation = mean(scores[, "horizontal_correlation"] >
                                    thresholds["horizontal_correlation"]),
    approximate_entropy = mean(scores[, "approximate_entropy_p"] <
                                 thresholds["approximate_entropy_p"]),
    calibrated_mlse = mean(scores[, "calibrated_mlse"] <
                             thresholds["calibrated_mlse"])
  )
}

table7 <- rbind(
  data.frame(image_model = "Independent URIG test set",
             t(metric_rejections(metric_null_test)), check.names = FALSE),
  data.frame(image_model = "0.5% histogram bias",
             t(metric_rejections(metric_histogram_bias)), check.names = FALSE),
  data.frame(image_model = "Histogram-preserving local order",
             t(metric_rejections(metric_local_order)), check.names = FALSE)
)
row.names(table7) <- NULL

utils::write.csv(
  table7,
  file.path(output_dir, "table7_metric_comparison.csv"),
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# Block-size sensitivity analysis
# -----------------------------------------------------------------------------

# Each (b, k) configuration receives its own lower-tail Monte Carlo cutoff.
# The independent null set estimates the false-positive rate, while the two
# alternatives estimate power.  FAST_MODE is intended only to check that this
# section runs end-to-end; use the full run for manuscript results.
message("Starting block-size sensitivity analysis ...")

sensitivity_block_sides <- c(16L, 32L, 44L, 48L, 64L)
sensitivity_calibration_n <- G_metric_calibration
sensitivity_evaluation_n <- G_metric_evaluation
sensitivity_runtime_reps <- if (fast_mode) 1L else 10L
sensitivity_block_samples_per_image <- 100L

run_sensitivity_group <- function(master_seed, n, b, image_model,
                                  retain_block_sample = FALSE) {
  seeds <- make_seeds(master_seed, n)
  worker <- function(i) {
    set.seed(seeds[i])
    image <- generate_urig(M, N, F_levels)

    if (identical(image_model, "histogram_bias")) {
      image <- apply_histogram_bias(image, fraction = 0.005)
    } else if (identical(image_model, "local_order")) {
      image <- apply_local_order(image, patch_side = 32L)
    } else if (!identical(image_model, "null")) {
      stop("Unknown sensitivity image model: ", image_model)
    }

    entropy_map <- local_entropy_map(image, b, F_levels)
    scores <- vapply(
      k_values,
      function(k) mlse_from_map(entropy_map, k),
      numeric(1)
    )

    block_sample <- if (retain_block_sample) {
      sample_size <- min(sensitivity_block_samples_per_image,
                         length(entropy_map))
      entropy_map[sample.int(length(entropy_map), sample_size)]
    } else {
      numeric(0)
    }

    list(scores = scores, block_sample = block_sample)
  }

  results <- parallel_lapply(seq_len(n), worker)
  score_matrix <- do.call(rbind, lapply(results, `[[`, "scores"))
  colnames(score_matrix) <- paste0("k", k_values)
  block_sample <- unlist(lapply(results, `[[`, "block_sample"),
                         use.names = FALSE)
  list(scores = score_matrix, block_sample = block_sample)
}

benchmark_sensitivity_runtime <- function(b, k, repetitions, seed) {
  # Time the implemented pipeline: local-entropy-map construction followed by
  # sampling/averaging k overlapping windows. Image generation is excluded.
  set.seed(seed)
  benchmark_image <- generate_urig(M, N, F_levels)
  elapsed <- numeric(repetitions)

  for (repetition in seq_len(repetitions)) {
    set.seed(seed + repetition)
    elapsed[repetition] <- unname(system.time({
      entropy_map <- local_entropy_map(benchmark_image, b, F_levels)
      invisible(mlse_from_map(entropy_map, k))
    })[["elapsed"]])
  }

  stats::median(elapsed)
}

sensitivity_rows <- vector("list", length(sensitivity_block_sides) *
                              length(k_values))
sensitivity_raw <- vector("list", length(sensitivity_block_sides))
row_index <- 1L

for (b_index in seq_along(sensitivity_block_sides)) {
  b <- sensitivity_block_sides[b_index]
  message("  Block side b = ", b, " ...")

  calibration <- run_sensitivity_group(
    master_seed = 20261001L + b,
    n = sensitivity_calibration_n,
    b = b,
    image_model = "null"
  )$scores
  null_validation <- run_sensitivity_group(
    master_seed = 20261101L + b,
    n = sensitivity_evaluation_n,
    b = b,
    image_model = "null",
    retain_block_sample = TRUE
  )
  histogram_bias <- run_sensitivity_group(
    master_seed = 20261201L + b,
    n = sensitivity_evaluation_n,
    b = b,
    image_model = "histogram_bias"
  )$scores
  local_order <- run_sensitivity_group(
    master_seed = 20261301L + b,
    n = sensitivity_evaluation_n,
    b = b,
    image_model = "local_order"
  )$scores

  single_block_variance <- stats::var(null_validation$block_sample)
  cutoffs <- vapply(
    seq_along(k_values),
    function(j) stats::quantile(
      calibration[, j], probs = alpha, type = 7, names = FALSE
    ),
    numeric(1)
  )

  for (j in seq_along(k_values)) {
    k <- k_values[j]
    null_scores <- null_validation$scores[, j]
    runtime_seed <- 20261401L + 100L * b + k
    sensitivity_rows[[row_index]] <- data.frame(
      block_side = b,
      block_size = paste0(b, "x", b),
      k = k,
      calibration_images = sensitivity_calibration_n,
      evaluation_images_per_model = sensitivity_evaluation_n,
      calibrated_cutoff = unname(cutoffs[j]),
      single_block_entropy_sd = sqrt(single_block_variance),
      effective_k = single_block_variance / stats::var(null_scores),
      null_rejection_pct = 100 * mean(null_scores < cutoffs[j]),
      histogram_bias_power_pct =
        100 * mean(histogram_bias[, j] < cutoffs[j]),
      local_order_power_pct =
        100 * mean(local_order[, j] < cutoffs[j]),
      runtime_median_seconds = benchmark_sensitivity_runtime(
        b = b,
        k = k,
        repetitions = sensitivity_runtime_reps,
        seed = runtime_seed
      ),
      runtime_repetitions = sensitivity_runtime_reps,
      stringsAsFactors = FALSE
    )
    row_index <- row_index + 1L
  }

  sensitivity_raw[[b_index]] <- list(
    block_side = b,
    calibration = calibration,
    null_validation = null_validation$scores,
    single_block_entropy_sample = null_validation$block_sample,
    histogram_bias = histogram_bias,
    local_order = local_order,
    calibrated_cutoffs = cutoffs
  )
}

block_size_sensitivity <- do.call(rbind, sensitivity_rows)
row.names(block_size_sensitivity) <- NULL
utils::write.csv(
  block_size_sensitivity,
  file.path(output_dir, "block_size_sensitivity.csv"),
  row.names = FALSE
)
saveRDS(
  sensitivity_raw,
  file.path(output_dir, "block_size_sensitivity_scores.rds")
)
message(
  "Block-size sensitivity results written to: ",
  file.path(output_dir, "block_size_sensitivity.csv")
)

# -----------------------------------------------------------------------------
# Table 8: deterministic computational-work proxy
# -----------------------------------------------------------------------------

message("Generating deterministic complexity table (Table 8) ...")

table8 <- data.frame(
  configuration = c("LSE (16x16)", "MLSE (64x64)", "MLSE (64x64)"),
  T_B = c(16L^2, 64L^2, 64L^2),
  k = c(100L, 1000L, 8000L),
  stringsAsFactors = FALSE
)
table8$pixel_visits <- table8$k * table8$T_B
table8$direct_proxy <- table8$k * (table8$T_B + F_levels)
table8$proxy_ratio <- table8$direct_proxy / table8$direct_proxy[1L]

utils::write.csv(
  table8,
  file.path(output_dir, "table8_complexity.csv"),
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# Table 9: AE null-size validation using the exact binomial reference
# -----------------------------------------------------------------------------

ae_two_sided_pvalue <- function(hamming_distance, total_bits) {
  distance_from_tail <- pmin(hamming_distance, total_bits - hamming_distance)
  pmin(1, 2 * stats::pbinom(distance_from_tail, total_bits, prob = 0.5))
}

simulate_ae_batch <- function(seed, image_side, number_of_pairs) {
  set.seed(seed)
  total_bits <- 8 * image_side^2
  hamming_distances <- stats::rbinom(
    number_of_pairs,
    size = total_bits,
    prob = 0.5
  )
  pvalues <- ae_two_sided_pvalue(hamming_distances, total_bits)
  100 * mean(pvalues < alpha)
}

message("Generating AE validation table (Table 9) ...")

ae_sizes <- c(128L, 512L, 1024L)
ae_master_seeds <- matrix(
  make_seeds(20260901L, length(ae_sizes) * 3L),
  nrow = length(ae_sizes),
  ncol = 3L,
  byrow = TRUE
)

table9 <- data.frame(image_size = paste0(ae_sizes, "x", ae_sizes))
for (batch in 1:3) {
  table9[[paste0("batch_", batch, "_rejection_pct")]] <- vapply(
    seq_along(ae_sizes),
    function(i) simulate_ae_batch(
      seed = ae_master_seeds[i, batch],
      image_side = ae_sizes[i],
      number_of_pairs = ae_pairs_per_batch
    ),
    numeric(1)
  )
}

utils::write.csv(
  table9,
  file.path(output_dir, "table9_ae_validation.csv"),
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# LaTeX-ready rows and run metadata
# -----------------------------------------------------------------------------

format_integer <- function(x) format(x, big.mark = ",", scientific = FALSE,
                                     trim = TRUE)

latex_lines <- c(
  "% Table 6: dependence audit",
  vapply(seq_len(nrow(table6)), function(i) {
    sprintf(
      "%s & %.6f & %.6f & %.2f & %.2f & %.1f\\%% & %.6f \\\\",
      format_integer(table6$k[i]),
      table6$nominal_sd[i],
      table6$empirical_sd[i],
      table6$variance_inflation[i],
      table6$effective_k[i],
      table6$independence_rejection_pct[i],
      table6$calibrated_cutoff[i]
    )
  }, character(1)),
  "",
  "% Independent validation of Table 6 cutoffs",
  vapply(seq_len(nrow(dependence_validation)), function(i) {
    sprintf(
      "%s & %.6f & %.1f\\%% \\\\",
      format_integer(dependence_validation$k[i]),
      dependence_validation$calibrated_cutoff[i],
      dependence_validation$calibrated_rejection_pct[i]
    )
  }, character(1)),
  "",
  "% Table 7: cross-metric rejection percentages",
  vapply(seq_len(nrow(table7)), function(i) {
    sprintf(
      "%s & %.1f & %.1f & %.1f & %.1f & %.1f \\\\",
      table7$image_model[i],
      table7$global_entropy[i],
      table7$chi_square[i],
      table7$horizontal_correlation[i],
      table7$approximate_entropy[i],
      table7$calibrated_mlse[i]
    )
  }, character(1)),
  "",
  "% Table 8: computational proxy",
  vapply(seq_len(nrow(table8)), function(i) {
    sprintf(
      "%s & %s & %s & %s & %s & %.0f \\\\",
      table8$configuration[i],
      format_integer(table8$T_B[i]),
      format_integer(table8$k[i]),
      format_integer(table8$pixel_visits[i]),
      format_integer(table8$direct_proxy[i]),
      table8$proxy_ratio[i]
    )
  }, character(1)),
  "",
  "% Table 9: AE rejection percentages",
  vapply(seq_len(nrow(table9)), function(i) {
    sprintf(
      "%s & %.3f\\%% & %.3f\\%% & %.3f\\%% \\\\",
      table9$image_size[i],
      table9$batch_1_rejection_pct[i],
      table9$batch_2_rejection_pct[i],
      table9$batch_3_rejection_pct[i]
    )
  }, character(1))
)

writeLines(latex_lines, file.path(output_dir, "latex_rows.txt"))

metadata <- c(
  paste("Run time (UTC):", format(Sys.time(), tz = "UTC", usetz = TRUE)),
  paste("FAST_MODE:", fast_mode),
  paste("N_CORES:", n_cores),
  paste("Dependence calibration images:", G_dependence),
  paste("Dependence independent test images:", G_dependence_test),
  paste("Metric calibration images:", G_metric_calibration),
  paste("Metric images per evaluation group:", G_metric_evaluation),
  paste(
    "Sensitivity block sides:",
    paste(sensitivity_block_sides, collapse = ",")
  ),
  paste("Sensitivity calibration images:", sensitivity_calibration_n),
  paste("Sensitivity evaluation images per model:",
        sensitivity_evaluation_n),
  paste("Sensitivity runtime repetitions:", sensitivity_runtime_reps),
  paste(
    "Sensitivity effective-k definition:",
    "single-block entropy variance divided by independent-null MLSE variance"
  ),
  paste(
    "Sensitivity runtime scope:",
    "entropy-map construction and sampling/averaging k windows; image generation excluded"
  ),
  paste("AE pairs per batch:", ae_pairs_per_batch),
  "Master seeds: dependence=20260826, dependence-test=20260828,",
  "metric-calibration=20260827, null-test=20260829,",
  "histogram-bias=20260830, local-order=20260831, AE=20260901"
)
writeLines(metadata, file.path(output_dir, "analysis_metadata.txt"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "session_info.txt"))

message("Analysis complete.")
message("Review the CSV and RDS files in: ", output_dir)
if (fast_mode) {
  message("Reminder: FAST_MODE outputs are code checks only, not manuscript results.")
}