if (!requireNamespace("spatstat.data", quietly = TRUE)) {
  exit_file("spatstat.data is required for these tests")
}

# Recorde baseline for optimising tesscovforest() (R/tessforest.R).
#
# What this file does:
#   1. Runs the fixed benchmark
#      tesscovforest(bei, bei.extra, Ntree = 20, minpts = 100, ...)
#      sequentially (set.seed + sequential lapply => reproducible) and
#      under a multisession backend with a fixed future.seed, timing both
#      with system.time().
#   2. Profiles the sequential benchmark with Rprof().
#   3. Records the reference imforest (RDS) and the Rprof summary (txt)
#      next to this file on first run.
#
# Acceptance criterion for all later optimisation phases: this test stays
# green, i.e. the recomputed imforest equals the recorded reference and the
# tinytest suite passes.
#
# Recorded artifacts (created on first run, shipped afterwards):
#   reference_tesscovforest_imforest.rds
#   reference_tesscovforest_profile.txt

# Artifacts are saved in inst/tinytest/test_optimisation_output. tinytest runs
# this file with the working directory set to the directory containing the
# test file (inst/tinytest), so this relative path resolves there. Create the
# directory if missing (git does not track empty directories).
out_dir <- file.path("test_optimisation_output")
dir.create(path = out_dir, showWarnings = FALSE, recursive = TRUE)

bench <- list(
  X = spatstat.data::bei,
  listcovariates = spforest::beisoilres,
  Ntree = 10,
  minpts = 200,
  mtry = 7,
  p = 0,
  score = "lcv",
  parallel = FALSE
)

# Overall performances (only run when the microbenchmark package is available;
# it is not in Suggests, so guard with requireNamespace)

microbench_file <- file.path(out_dir, "overalltime.rds")
if (requireNamespace("microbenchmark", quietly = TRUE)) {
  overalltime <- microbenchmark::microbenchmark(do.call(spforest, bench),
                                                times = 50)
  if (!file.exists(microbench_file)) {
    written <- tryCatch({
      saveRDS(overalltime, microbench_file)
      TRUE
    }, error = function(e) FALSE)
    if (written) {
      message("Recorded overall timings: ", normalizePath(microbench_file))
    } else {
      microbench_file <- file.path(tempdir(), basename(microbench_file))
      saveRDS(overalltime, microbench_file)
      message("Test directory not writable; overall timings saved to ", microbench_file)
    }
  }
}


# Sequential benchmark: reproducible via set.seed + sequential lapply ------
seed_sequential <- 598
set.seed(seed_sequential)
prof_raw <- tempfile(fileext = ".Rprof")
Rprof(prof_raw)
t_seq <- system.time(forest_seq <- do.call(tesscovforest, bench))
Rprof(NULL)
prof <- summaryRprof(prof_raw)

message(sprintf(
  "tesscovforest benchmark, sequential: Ntree = %d, elapsed = %.2f s",
  bench$Ntree, t_seq[["elapsed"]]
))

expect_true(inherits(forest_seq, "spforest"))
expect_length(forest_seq$trees, bench$Ntree)
expect_true(is.finite(t_seq[["elapsed"]]) && t_seq[["elapsed"]] >= 0)

# The sequential path is deterministic under a fixed seed
set.seed(seed_sequential)
forest_seq_again <- do.call(tesscovforest, bench)
expect_equal(forest_seq_again$imforest, forest_seq$imforest)


# Reference imforest: recorded on first run, compared on every run --------
## Test if an optimisation trigger a change from past results
ref_file <- file.path(out_dir, "reference_tesscovforest_imforest.rds")
if (!file.exists(ref_file)) {
  written <- tryCatch({
    saveRDS(forest_seq$imforest, ref_file)
    TRUE
  }, error = function(e) FALSE)
  if (written) {
    message("Recorded reference imforest: ", normalizePath(ref_file))
  } else {
    ref_file <- file.path(tempdir(), basename(ref_file))
    saveRDS(forest_seq$imforest, ref_file)
    message("Test directory not writable; reference imforest saved to ", ref_file)
  }
}
expect_equal(forest_seq$imforest, readRDS(ref_file))

# Record the Rprof baseline summary on first run --------------------------
prof_file <- file.path(out_dir, "reference_tesscovforest_profile.txt")
if (!file.exists(prof_file)) {
  written <- tryCatch({
    writeLines(capture.output(print(prof)), prof_file)
    TRUE
  }, error = function(e) FALSE)
  if (written) {
    message("Recorded Rprof baseline: ", normalizePath(prof_file))
  } else {
    message("Test directory not writable; Rprof baseline not persisted")
  }
}
expect_true(nrow(prof$by.self) > 0)

# Parallel benchmark: multisession backend, fixed future.seed ---------------
future::plan("multisession", workers = 2)
bench_par <- modifyList(bench, list(parallel = 4723L))
t_par1 <- system.time(forest_par1 <- do.call(tesscovforest, bench_par))
t_par2 <- system.time(forest_par2 <- do.call(tesscovforest, bench_par))
future::plan("sequential")

message(sprintf(
  "tesscovforest benchmark, multisession (2 workers): elapsed = %.2f s (run 1), %.2f s (run 2)",
  t_par1[["elapsed"]], t_par2[["elapsed"]]
))

expect_length(forest_par1$trees, bench$Ntree)
expect_equal(forest_par2$imforest, forest_par1$imforest) 

# Record R and C++ timings without asserting a hardware-dependent speedup.
if ("cpp" %in% names(formals(spforest::tesscovforest))) {
  n_rep <- 3L
  t_r_min <- min(replicate(n_rep, system.time(do.call(tesscovforest, bench))[["elapsed"]]))
  t_c_min <- min(replicate(n_rep, system.time(do.call(tesscovforest, modifyList(bench, list(cpp = TRUE))))[["elapsed"]]))
  message(sprintf(
    "tesscovforest benchmark, R vs cpp: min elapsed = %.2f s (R) vs %.2f s (cpp) over %d runs",
    t_r_min, t_c_min, n_rep
  ))
  expect_true(is.finite(t_c_min) && t_c_min >= 0 &&
    is.finite(t_r_min) && t_r_min >= 0)
} else {
  message("installed spforest has no cpp argument; skipping the R-vs-cpp speed test")
}
