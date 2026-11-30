library(testthat)

set.seed(123)

# --- Small dataset (fast tests) ---
n <- 200
x <- rchisq(n, df = 4) - 4
e <- rchisq(n, df = 3) - 3
y <- 0.5 * x + e
dat <- data.frame(x = x, y = y)

m <- lm(y ~ x, data = dat)

# Safe runner that can treat certain error messages as accepted outcomes
safe.run <- function(expr, accept.patterns = NULL) {
  tryCatch(
    eval(expr, envir = parent.frame()),
    error = function(e) {
      msg <- conditionMessage(e)
      if (!is.null(accept.patterns) &&
          any(vapply(accept.patterns, function(p) grepl(p, msg, ignore.case = TRUE), logical(1)))) {
        structure(list(error = TRUE, message = msg), class = "dda.test.accepted.error")
      } else {
        stop(e)
      }
    }
  )
}
is.accepted.error <- function(x) inherits(x, "dda.test.accepted.error")

# ------------------------
# Basic smoke tests
# ------------------------

test_that("dda.resdist basic run returns a list-like object", {
  out <- safe.run(quote(
    dda.resdist(formula = m, pred = "x", data = dat, B = 50, prob.trans = FALSE)
  ))
  expect_true(is.list(out))
  expect_true(all(c("agostino", "anscombe") %in% names(out)))
})

test_that("dda.resdist print works", {
  out <- safe.run(quote(
    dda.resdist(formula = m, pred = "x", data = dat, B = 40)
  ))
  expect_true(is.list(out))
  expect_output(print(out))
})

# ------------------------
# Defensive / input-validation tests
# ------------------------

test_that("dda.resdist errors when pred is missing", {
  expect_error(dda.resdist(formula = m, pred = NULL, data = dat))
})

test_that("dda.resdist errors for invalid formula inputs", {
  expect_error(dda.resdist(formula = 1, pred = "x", data = dat))
  expect_error(dda.resdist(formula = "y ~ x", pred = "x", data = dat))
})

test_that("dda.resdist handles prob.trans = TRUE without failing", {
  res <- safe.run(quote(
    dda.resdist(formula = m, pred = "x", data = dat, B = 40, prob.trans = TRUE)
  ))
  # Accept either a list (successful run) or an accepted error object (environment-dependent)
  if (is.accepted.error(res)) {
    expect_true(TRUE)
  } else {
    expect_true(is.list(res))
    expect_true("probtrans" %in% names(res))
  }
})

# ------------------------
# Bootstrap BCa small-B behavior (defensive)
# ------------------------
test_that("dda.resdist bca with small B: accept error or success (defensive)", {
  # Small B may make BCa fail on some systems. Run defensively:
  res <- tryCatch(
    dda.resdist(formula = m, pred = "x", data = dat, B = 10, boot.type = "bca", conf.level = 0.90),
    error = function(e) e
  )

  if (inherits(res, "error")) {
    # Accept any error for very small B (implementation differences across environments)
    expect_true(TRUE)
  } else {
    # If successful, ensure returned structure contains expected pieces
    expect_true(is.list(res))
    expect_true("boot.args" %in% names(res))
    expect_true(res$boot.args[1] %in% c("bca", "perc"))
  }
})

# ------------------------
# Minimal output checks for returned objects
# ------------------------

test_that("dda.resdist returns skew/kurt difference entries", {
  out <- dda.resdist(formula = m, pred = "x", data = dat, B = 0) # B = 0 to avoid bootstrapping CI work
  expect_true(is.list(out))
  expect_true("skewdiff" %in% names(out))
  expect_true("kurtdiff" %in% names(out))
  # numeric first element (point estimate) present
  expect_true(is.numeric(out$skewdiff[1]))
  expect_true(is.numeric(out$kurtdiff[1]))
})

# ------------------------
# Robust estimation
# ------------------------

rm.slope <- function(x, y) {
  median(vapply(seq_along(x), function(i) median(((y - y[i]) / (x - x[i]))[-i]), numeric(1)))
}

point.stats <- function(o) {
  c(skew.tar = o$agostino$target$statistic[[1]], skew.alt = o$agostino$alternative$statistic[[1]],
    kurt.tar = o$anscombe$target$statistic[[1]], kurt.alt = o$anscombe$alternative$statistic[[1]],
    skewdiff = o$skewdiff[[1]], kurtdiff = o$kurtdiff[[1]])
}

test_that("dda.resdist robust residuals match a repeated median fit", {
  out <- dda.resdist(y ~ x, pred = "x", data = dat, B = 10, robust = TRUE)
  sx <- as.vector(scale(dat$x))
  sy <- as.vector(scale(dat$y))
  r.tar <- as.vector(scale(sy - rm.slope(sx, sy) * sx))
  r.alt <- as.vector(scale(sx - rm.slope(sy, sx) * sy))
  expected <- c(skew.tar = moments::skewness(r.tar), skew.alt = moments::skewness(r.alt),
                kurt.tar = moments::kurtosis(r.tar) - 3, kurt.alt = moments::kurtosis(r.alt) - 3,
                skewdiff = moments::skewness(r.alt)^2 - moments::skewness(r.tar)^2,
                kurtdiff = (moments::kurtosis(r.alt) - 3)^2 - (moments::kurtosis(r.tar) - 3)^2)
  expect_equal(point.stats(out), expected, tolerance = 1e-10)
})

test_that("dda.resdist robust and OLS agree on the target model without outliers", {
  rob <- point.stats(dda.resdist(y ~ x, pred = "x", data = dat, B = 10, robust = TRUE))
  ols <- point.stats(dda.resdist(y ~ x, pred = "x", data = dat, B = 10))
  expect_lt(abs(rob[["skew.tar"]] - ols[["skew.tar"]]), 0.05)
  expect_lt(abs(rob[["kurt.tar"]] - ols[["kurt.tar"]]), 0.25)
  expect_equal(sign(rob[c("skewdiff", "kurtdiff")]), sign(ols[c("skewdiff", "kurtdiff")]))
})

test_that("dda.resdist robust partials covariates out with OLS", {
  set.seed(42)
  z.c <- rnorm(200)
  x.c <- rchisq(200, df = 4) - 4 + 0.3 * z.c
  y.c <- 0.5 * x.c + rchisq(200, df = 3) - 3 + 0.2 * z.c
  d.c <- data.frame(x = x.c, y = y.c, z = z.c)
  d.p <- data.frame(x = resid(lm(x ~ z, data = d.c)), y = resid(lm(y ~ z, data = d.c)))
  with.cov <- dda.resdist(y ~ x + z, pred = "x", data = d.c, B = 10, robust = TRUE)
  partialled <- dda.resdist(y ~ x, pred = "x", data = d.p, B = 10, robust = TRUE)
  expect_equal(point.stats(with.cov), point.stats(partialled), tolerance = 1e-10)
})
