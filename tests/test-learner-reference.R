library(SuperSurv)

# Small held-out sample. Include time zero, a point before the first failure,
# exact failure times, and a later grid containing times not asked for at fit.
set.seed(6084)
n <- 80L
x <- data.frame(a = rnorm(n + 6L, 0.6), b = runif(n + 6L), c = rnorm(n + 6L))
train <- x[seq_len(n), ]
test <- x[-seq_len(n), ]
time <- sample(seq_len(n)) / 20
event <- as.numeric(time > 0.1 & time != 0.2 & seq_len(n) %% 5 != 0)
first <- min(time[event == 1])
times <- c(0, first / 2, first, 1, 3)
grid <- sort(unique(c(times, 0.75, 1.5, 2.5, 4.5)))
args <- list(time = time, event = event, X = train, newdata = test,
             new.times = times, obsWeights = rep(1, n), id = NULL)

check_curve <- function(result, reference, tolerance = 1e-8) {
  initial <- reference[, match(times, grid), drop = FALSE]
  later <- predict(result$fit, test, new.times = grid)
  stopifnot(identical(dim(result$pred), dim(initial)),
            identical(dim(later), dim(reference)),
            max(abs(initial - result$pred)) < tolerance,
            max(abs(reference - later)) < tolerance)
}

expect_refit <- function(fit) {
  msg <- tryCatch({ predict(fit, test, new.times = grid); "" },
                  error = conditionMessage)
  stopifnot(grepl("Refit", msg, fixed = TRUE))
}

# Use native hazard ratios directly in the risk sets. This calculation must
# not call SuperSurv's calibration or prediction helpers.
breslow <- function(risk) {
  failure <- time[event == 1]
  increments <- vapply(failure, function(t) {
    1 / sum(risk[seq_len(n)][time >= t])
  }, numeric(1))
  baseline <- vapply(grid, function(t) sum(increments[failure <= t]), numeric(1))
  exp(-outer(risk[-seq_len(n)], baseline))
}

if (requireNamespace("xgboost", quietly = TRUE)) {
  result <- do.call(surv.xgboost, c(args, list(
    nrounds = 8, nthread = 1, min_child_weight = 1, subsample = 1
  )))
  risk <- as.numeric(predict(result$fit$object, newdata = as.matrix(x)))
  stopifnot(diff(range(risk)) > 1e-4)
  check_curve(result, breslow(risk), 1e-6)
  result$fit$score_scale <- NULL
  expect_refit(result$fit)
}

if (requireNamespace("survivalsvm", quietly = TRUE) &&
    requireNamespace("quadprog", quietly = TRUE)) {
  result <- do.call(surv.svm, args)
  score <- -as.numeric(predict(result$fit$object, newdata = test)$predicted)
  ref <- survival::survfit(result$fit$calibrator, newdata = data.frame(score))
  check_curve(result, t(summary(ref, times = grid, extend = TRUE)$surv))
  result$fit$centered <- NULL
  expect_refit(result$fit)
}

step_reference <- function(values, native_times) {
  vapply(grid, function(t) {
    j <- sum(native_times <= t)
    if (j == 0L) rep(1, nrow(test)) else values[, j]
  }, numeric(nrow(test)))
}

if (requireNamespace("ranger", quietly = TRUE)) {
  result <- do.call(surv.ranger, c(args, list(num.trees = 10, num.threads = 1L)))
  native <- predict(result$fit$object, data = test, num.threads = 1L)
  check_curve(result, step_reference(native$survival, native$unique.death.times))
}

if (requireNamespace("randomForestSRC", quietly = TRUE)) {
  result <- do.call(surv.rfsrc, c(args, list(ntree = 10, nodesize = 3)))
  native <- predict(result$fit$object, newdata = test, importance = "none")
  check_curve(result, step_reference(native$survival, result$fit$object$time.interest))
}

if (.Platform$OS.type == "unix" && requireNamespace("BART", quietly = TRUE) &&
    !is.na(parallel::detectCores())) {
  result <- do.call(surv.bart, c(args, list(ntree = 3, ndpost = 5, nskip = 5)))
  native <- result$fit$object
  curves <- matrix(native$surv.test.mean, nrow = nrow(test), byrow = TRUE)
  check_curve(result, step_reference(curves, native$times), 1e-6)
  reverse <- predict(result$fit, test[6:1, ], new.times = grid)
  stopifnot(max(abs(reverse - step_reference(curves[6:1, ], native$times))) < 1e-6)
}
