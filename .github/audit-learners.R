# Run from the project root against an installed release candidate.
# Rscript .github/audit-learners.R
# Set SUPERSURV_RUN_PYCOX_TESTS=true and run the same script in a fresh
# R process for the three neural learners (avoids mixing OpenMP runtimes).
library(SuperSurv)
options(rf.cores = 1L, mc.cores = 1L)
message("SuperSurv ", packageVersion("SuperSurv"), " on ", R.version.string)
learners <- grep("^surv[.]", getNamespaceExports("SuperSurv"), value = TRUE)
neural <- c("surv.deepsurv", "surv.deephit", "surv.coxtime")

if (identical(Sys.getenv("SUPERSURV_RUN_PYCOX_TESTS"), "true")) {
  stopifnot(requireNamespace("survivalmodels"), requireNamespace("reticulate"))
  source("tests/test-neural-wrappers.R", local = new.env())
  quit(status = 0L)
}

required <- c("xgboost", "survivalsvm", "quadprog", "randomForestSRC", "ranger",
              "BART", "grf", "flexsurv", "survPen", "mgcv", "aorsf", "glmnet",
              "gbm", "rpart", "mboost", "CoxBoost")
stopifnot(.Platform$OS.type == "unix", !is.na(parallel::detectCores()),
          all(vapply(required, requireNamespace, logical(1), quietly = TRUE)))
print(vapply(required, function(p) as.character(packageVersion(p)), character(1)))
source("tests/test-learner-reference.R", local = new.env())
source("tests/test-flexible-wrappers.R", local = new.env())
checked <- paste0("surv.", c("xgboost", "svm", "rfsrc", "ranger", "bart",
                             "flexsurvreg", "survPen"))

set.seed(6084)
n <- 150L
x <- data.frame(a = rnorm(n, 0.6), b = runif(n), c = rnorm(n))
failure <- rexp(n, exp(0.85 * x$a - 0.55 * x$b))
censor <- rexp(n, 0.5)
train <- seq_len(120L)
test <- x[-train, ]
time <- pmin(failure, censor)[train]
event <- as.numeric(failure <= censor)[train]
times <- c(0.08, 0.3, 0.8)
grid <- c(0, 0.04, times, 0.2, 0.45, 1.2)
grid <- sort(grid)
mat <- as.matrix(x)

# Compute risk sets on the native relative-risk scale, with no tied failures.
reference <- function(name, fit) {
  model <- fit$object
  if (name == "coxph") {
    ref <- survival::survfit(model, newdata = test)
    return(t(summary(ref, times = grid, extend = TRUE)$surv))
  }
  if (name == "km") {
    ref <- summary(model, times = grid, extend = TRUE)$surv
    return(matrix(ref, nrow(test), length(grid), byrow = TRUE))
  }
  if (inherits(fit, "surv.parametric")) {
    eta <- predict(model, test, type = "linear")
    return(sapply(grid, function(t) {
      1 - survival::psurvreg(rep(t, length(eta)), mean = eta, scale = model$scale,
                             distribution = model$dist)
    }))
  }
  if (name == "gam") {
    return(sapply(grid, function(t) {
      as.numeric(predict(model, transform(test, time = t), type = "response"))
    }))
  }
  if (name == "aorsf") {
    return(sapply(grid, function(t) {
      as.numeric(predict(model, new_data = test, pred_horizon = t, pred_type = "surv"))
    }))
  }
  if (name == "flexsurvspline") {
    curves <- summary(model, newdata = test, t = grid, type = "survival", ci = FALSE)
    return(do.call(rbind, lapply(curves, function(z) z$est)))
  }
  if (name == "grf") {
    native <- predict(model, newdata = as.matrix(test), num.threads = 1L)
    return(vapply(grid, function(t) {
      j <- sum(native$failure.times <= t)
      if (!j) rep(1, nrow(test)) else native$predictions[, j]
    }, numeric(nrow(test))))
  }
  risk <- as.numeric(switch(name,
    glmnet = predict(model, newx = mat, s = fit$stats$s_use, type = "response"),
    ridge = predict(model, newx = mat, s = "lambda.min", type = "response"),
    coxboost = exp(predict(model, newdata = mat, type = "lp")),
    rpart = predict(model, newdata = x),
    gbm = exp(predict(model, newdata = x, n.trees = fit$best.iter, type = "link")),
    mboost = exp(predict(model, newdata = mat, type = "link"))
  ))
  fail <- time[event == 1]
  stopifnot(length(risk) == n, !anyDuplicated(fail))
  increments <- vapply(fail, function(t) 1 / sum(risk[train][time >= t]), numeric(1))
  h <- vapply(grid, function(t) sum(increments[fail <= t]), numeric(1))
  exp(-outer(risk[-train], h))
}

cases <- list(
  glmnet = list(nfolds = 3), ridge = list(nfolds = 3), coxboost = list(stepno = 20),
  gbm = list(n.trees = 50, cv.folds = 0, shrinkage = 0.05),
  rpart = list(), mboost = list(mstop = 30), coxph = list(), km = list(),
  parametric = list(), weibull = list(), exponential = list(), lognormal = list(),
  loglogistic = list(), gam = list(), flexsurvspline = list(),
  aorsf = list(n_tree = 30L, leaf_min_events = 3L, n_thread = 1L),
  grf = list(num.trees = 50L, num.threads = 1L),
  grf = list(num.trees = 50L, num.threads = 1L, prediction.type = "Nelson-Aalen")
)
for (i in seq_along(cases)) {
  set.seed(777)
  name <- names(cases)[i]
  learner <- paste0("surv.", name)
  result <- do.call(learner, c(list(time, event, x[train, ], test, times,
                                    rep(1, length(train)), NULL), cases[[i]]))
  expected <- reference(name, result$fit)
  actual <- predict(result$fit, test, new.times = grid)
  initial <- expected[, match(times, grid), drop = FALSE]
  stopifnot(identical(dim(actual), dim(expected)),
            identical(dim(result$pred), dim(initial)))
  delta <- max(abs(result$pred - initial), abs(actual - expected))
  message(learner, " maximum difference = ", signif(delta, 4))
  stopifnot(delta < 1e-8)
  checked <- union(checked, learner)
}
stopifnot(setequal(c(checked, neural), learners))
message(length(checked), " non-neural entries passed. Run the neural audit separately.")
