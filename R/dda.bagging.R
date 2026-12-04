## OLD
## #' Separate independence tests (\code{dda.indep}: HSIC, dCor, robust
## #' Breusch-Pagan tests, ...
## NEW 0.2.0
## Edited in the roxygen block below: Breusch-Pagan decision rule without "robust".

#' @title Bootstrap Aggregated Direction Dependence Analysis (DDA)
#'
#' @description
#' \code{dda.bagging} performs bootstrap aggregation (bagging) on an existing
#' Direction Dependence Analysis (DDA) object to test the stability and
#' robustness of direction dependence decisions. \code{print} returns
#' aggregated test statistics of bootstrap aggregated DDA objects.
#'
#' @param dda.result An output object from any base DDA function
#'   (\code{dda.indep}, \code{dda.vardist}, or \code{dda.resdist}).
#' @param data A required data frame containing all variables used in the
#'   original DDA model (outcome, predictor, and any covariates).
#' @param iter Number of bootstrap samples (default: 100).
#' @param alpha Numeric. Significance level used for causal model selection
#'   (default: 0.05). Within each bootstrap sample the DDA call is run with
#'   \code{conf.level = 1 - alpha}. \code{ols.summary} uses this value;
#'   \code{summary} uses it unless its own \code{alpha} is given.
#' @param agg.stat Character. Specifies the method used for aggregating test
#'   statistics and model coefficients across bootstrap samples. Must be
#'   one of the following specifications \code{c("mean", "median",
#'   "trimmed", "winsorized", "midhinge", "tukey")}. When using \code{print},
#'   \code{agg.stat = NULL} (default) uses the method applied within
#'   \code{dda.bagging}.
#' @param trim.prob Numeric. Proportion of observations to be trimmed from
#'   each side of the sampling distribution when \code{agg.stat = "trimmed"}
#'   (default: 0.10).
#' @param win.prob Numeric. Proportion of observations to be winsorized from
#'   each side of the sampling distribution when
#'   \code{agg.stat = "winsorized"} (default: 0.10).
#' @param inner.B Optional positive integer. Number of resamples (\code{B})
#'   used by the DDA function within each bootstrap sample. \code{NULL}
#'   (default) keeps the \code{B} of the original DDA call.
#' @param parallelize A logical value indicating whether bootstrap samples
#'   are computed on multiple cores (default: \code{FALSE}).
#' @param cores A numeric value indicating the number of cores. Only used if
#'   \code{parallelize = TRUE}.
#' @param progress Logical. Whether to display a progress bar during
#'   resampling (default: \code{TRUE}). Only used if
#'   \code{parallelize = FALSE}.
#' @param save.file Character. Optional file path to save the resulting
#'   object (e.g., \code{"results.rds"}).
#'
#' @details
#' This function uses a fitted DDA output object (obtained from
#' \code{dda.indep}, \code{dda.vardist}, or \code{dda.resdist}) and performs
#' bootstrap aggregation of DDA test statistics. The function computes DDA
#' statistics across \code{iter} bootstrap samples and aggregates the results
#' to evaluate the stability and robustness of DDA model selection. In each
#' bootstrap sample the original DDA function is called with its original
#' arguments and the causally competing OLS models are fitted. Test
#' statistics and model coefficients are aggregated across bootstrap samples
#' using \code{agg.stat}. P-values of significance tests are always pooled
#' across bootstrap samples with the asymptotically exact harmonic mean
#' p-value using equal weights (Wilson, 2019); \code{agg.stat} does not
#' apply to p-values.
#'
#' Bootstrap samples in which the DDA call fails (e.g., when BCa intervals
#' cannot be computed) are dropped with a warning that reports the number of
#' failed samples and the last error message.
#'
#' Arguments of the original DDA call are evaluated once, in the environment
#' \code{dda.bagging} is called from. \code{inner.B} lowers the number of
#' resamples within each bootstrap sample to reduce run time; it sets the
#' bootstrap confidence intervals of difference statistics and, for
#' \code{dda.indep}, the number of dCor permutations. BCa intervals require
#' \code{inner.B} to exceed the sample size. With \code{parallelize = TRUE}
#' the bootstrap samples are distributed over \code{cores} worker processes
#' with the \code{parallel} package that comes with R; the workers load the
#' installed version of \code{dda}. Results are reproducible with
#' \code{set.seed} for a fixed number of cores. Parallel bagging of a
#' \code{dda.indep} call that itself uses \code{parallelize = TRUE} starts
#' cores within cores and is not recommended.
#'
#' Within each bootstrap sample every DDA test leads to a model selection
#' decision. The target model is \code{x -> y} and the alternative model is
#' \code{y -> x}; \code{p.yx} is the p-value obtained under the target model
#' and \code{p.xy} the p-value obtained under the alternative model.
#'
#' Separate normality tests (\code{dda.vardist}: outcome and predictor;
#' \code{dda.resdist}: target and alternative residuals):
#' \itemize{
#'   \item \code{p.yx > alpha} and \code{p.xy <= alpha}: target model
#'   \item \code{p.yx <= alpha} and \code{p.xy > alpha}: alternative model
#'   \item otherwise: undecided
#' }
#' For \code{dda.resdist} with \code{prob.trans = TRUE} the separate tests
#' follow the modified rules of Wiedermann and von Eye (2025, Section 4.1.3):
#' after the probability integral transformation the errors of the correct
#' model deviate from normality and the errors of the mis-specified model
#' are closer to normality, so the target and alternative residual p-values
#' swap roles (\code{p.yx <= alpha} and \code{p.xy > alpha}: target model).
#'
#' Separate independence tests (\code{dda.indep}: HSIC, dCor, Breusch-Pagan
#' tests, and non-linear correlation tests using the smallest of the three
#' p-values; a Bonferroni-corrected alpha (\code{alpha / 3}) is used for
#' non-linear correlation tests):
#' \itemize{
#'   \item \code{p.yx > alpha} and \code{p.xy <= alpha}: target model
#'   \item \code{p.yx <= alpha} and \code{p.xy > alpha}: alternative model
#'   \item \code{p.yx <= alpha} and \code{p.xy <= alpha}: confounding
#'   \item \code{p.yx > alpha} and \code{p.xy > alpha}: undecided
#' }
#'
#' Difference statistics (all three functions):
#' \itemize{
#'   \item bootstrap confidence interval above zero: target model
#'   \item bootstrap confidence interval below zero: alternative model
#'   \item bootstrap confidence interval containing zero: undecided
#' }
#' The intervals are computed with \code{conf.level = 1 - alpha}, which
#' replaces the \code{conf.level} of the original DDA call, so p-value and
#' interval decisions share one significance level. The asymptotic
#' skewness and kurtosis difference tests of \code{dda.resdist} combine the
#' p-value with the sign of the difference (\code{p <= alpha} and difference
#' \code{> 0}: target model; \code{p <= alpha} and difference \code{< 0}:
#' alternative model; otherwise undecided). All difference statistics are
#' signed so that values > 0 suggest the target model, so these rules hold
#' under both \code{prob.trans = FALSE} and \code{prob.trans = TRUE}. With \code{B = 0}
#' \code{dda.resdist} computes no bootstrap intervals; only the asymptotic
#' difference tests then lead to decisions.
#'
#' @return An object of class \code{dda.bagging} (with subclasses
#'   \code{dda.bagging.indep}, \code{dda.bagging.vardist}, or
#'   \code{dda.bagging.resdist}), which contains aggregated and raw results
#'   from tests matching the initial DDA function (\code{dda.indep},
#'   \code{dda.vardist}, or \code{dda.resdist}):
#'   \item{bagged.results}{The DDA results of the bootstrap samples.}
#'   \item{aggregated.stats}{A DDA object of the original class holding the
#'     aggregated test statistics and p-values.}
#'   \item{decisions}{A matrix of model selection decisions with one row per
#'     bootstrap sample and one column per test.}
#'   \item{decision.proportions}{A matrix of decision proportions with one
#'     row per DDA test.}
#'   \item{ols}{Coefficients, p-values, and R-squared values of the target
#'     and alternative OLS models in each bootstrap sample.}
#'   \item{n.valid.iterations}{Number of bootstrap samples with a DDA
#'     result.}
#'
#' @references
#' Wiedermann, W., & von Eye, A. (2025). \emph{Direction Dependence Analysis:
#' Foundations and Statistical Methods}. Cambridge, UK: Cambridge University
#' Press.
#'
#' Wilson, D. J. (2019). The harmonic mean p-value for combining dependent
#' tests. \emph{Proceedings of the National Academy of Sciences of the United
#' States of America, 116}(4), 1195-1200. \doi{10.1073/pnas.1814092116}
#'
#' @seealso \code{\link{dda.indep}}, \code{\link{dda.vardist}},
#'   \code{\link{dda.resdist}}, \code{\link{summary.dda.bagging}},
#'   \code{\link{ols.summary}}
#'
#' @examples
#' set.seed(123)
#' n <- 200
#' x <- rchisq(n, df = 4) - 4
#' e <- rnorm(n, sd = sqrt(6))
#' y <- 0.5 * x + e
#' d <- data.frame(x, y)
#'
#' ## --- Fit a base dda.indep model
#'
#' base.model <- dda.indep(y ~ x, pred = "x", data = d, B = 20, hetero = TRUE)
#'
#' ## --- Bootstrap aggregation of the base model
#'
#' bagged <- dda.bagging(base.model, data = d, iter = 5, progress = FALSE)
#' # Note: n, B, and iter are kept small to lower computation time.
#'
#' print(bagged)
#' summary(bagged, show = c("hsic", "dcor"))
#'
#' \dontrun{
#' ## --- More realistic settings with longer runtime
#'
#' base.model <- dda.indep(y ~ x, pred = "x", data = d, B = 2000,
#'   hetero = TRUE, nlfun = 2, diff = TRUE)
#'
#' bagged <- dda.bagging(base.model, data = d, iter = 100,
#'   agg.stat = "trimmed", trim.prob = 0.05)
#'
#' print(bagged)
#' print(bagged, agg.stat = "median")
#' summary(bagged, show = c("hsic", "dcor", "bp"))
#' ols.summary(bagged)
#' }
#'
#' @export
#' @rdname dda.bagging
dda.bagging <- function(dda.result,
                        data,
                        iter = 100,
                        alpha = 0.05,
                        agg.stat = c("mean", "median", "trimmed", "winsorized", "midhinge", "tukey"),
                        trim.prob = 0.10,
                        win.prob = 0.10,
                        inner.B = NULL,
                        parallelize = FALSE,
                        cores = 1,
                        progress = TRUE,
                        save.file = NULL
                        ){

  ### --- check input

  if (!inherits(dda.result, c("dda.indep", "dda.resdist", "dda.vardist")))
    stop("dda.result must be a dda.indep, dda.resdist, or dda.vardist object.")
  if (missing(data) || !is.data.frame(data)) stop("Please provide the data.frame used to fit dda.result.")
  agg.stat <- match.arg(agg.stat)
  if (!is.numeric(alpha) || length(alpha) != 1 || alpha <= 0 || alpha >= 1) {
    stop("alpha must be a single number between 0 and 1.") # 0.2.0
  }

  ### --- target and alternative model formulas

  y.name <- dda.result$var.names[1]  # tentative outcome
  x.name <- dda.result$var.names[2]  # tentative predictor

  formula.tar <- formula(dda.result$call.info$formula)
  formula.alt <- stats::update(formula.tar, paste(x.name, "~ . -", x.name, "+", y.name))

  ### --- original DDA call, evaluated again in every bootstrap sample

  boot.call <- dda.result$call.info$function.call
  boot.call$formula <- formula.tar
  boot.call$data <- quote(boot.data)

  # Optional: inner.B replaces the number of resamples B of the original DDA call
  if (!is.null(inner.B)) boot.call$B <- inner.B

  # all other arguments of the original call are evaluated once, where
  # dda.bagging is called from, so that the call also runs on worker processes
  for (a in setdiff(names(boot.call)[-1], c("formula", "data"))) {
    boot.call[[a]] <- eval(boot.call[[a]], parent.frame())
  }

  # 0.2.0 bootstrap intervals at the significance level of the decisions
  if (!is.null(boot.call$conf.level) && !isTRUE(all.equal(boot.call$conf.level, 1 - alpha))) {
    warning("conf.level of the original DDA call (", boot.call$conf.level,
            ") is replaced by 1 - alpha = ", 1 - alpha, " in the bootstrap samples.", call. = FALSE)
  }
  boot.call$conf.level <- 1 - alpha

  ### --- one bootstrap sample

  nobs <- nrow(data)

  boot.fit <- function(i){

    boot.data <- data[sample(1:nobs, nobs, replace = TRUE), ]

    # a bootstrap sample in which the DDA call fails is skipped
    fit <- try(eval(boot.call, list(boot.data = boot.data), environment()), silent = TRUE)
    if (inherits(fit, "try-error")) return(list(error = conditionMessage(attr(fit, "condition"))))

    # the stored call is not needed in the bootstrap results
    fit$call.info <- NULL

    s.tar <- summary(lm(formula.tar, data = boot.data))
    s.alt <- summary(lm(formula.alt, data = boot.data))

    list(fit = fit,
         tar.coef = s.tar$coefficients[, 1], tar.p = s.tar$coefficients[, 4],
         tar.r2 = c(r.squared = s.tar$r.squared, adj.r.squared = s.tar$adj.r.squared),
         alt.coef = s.alt$coefficients[, 1], alt.p = s.alt$coefficients[, 4],
         alt.r2 = c(r.squared = s.alt$r.squared, adj.r.squared = s.alt$adj.r.squared))
  }

  ### --- bootstrap loop

  if (isTRUE(parallelize)) {

    # Optional: bootstrap samples are spread over worker processes with the
    # parallel package that comes with R; one random number stream per worker
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterSetRNGStream(cl, sample.int(.Machine$integer.max, 1))
    boot.out <- parallel::parLapply(cl, 1:iter, boot.fit)

  } else {

    boot.out <- vector("list", iter)
    if (progress) pb <- txtProgressBar(min = 0, max = iter, style = 3)
    for (i in 1:iter) {
      boot.out[[i]] <- boot.fit(i)
      if (progress) setTxtProgressBar(pb, i)
    }
    if (progress) close(pb)
  }

  ### --- collect the bootstrap results

  results <- list()
  error.msg <- NULL
  ols.tar.coef <- ols.tar.p <- ols.tar.r2 <- NULL
  ols.alt.coef <- ols.alt.p <- ols.alt.r2 <- NULL

  for (i in 1:iter) {
    out <- boot.out[[i]]
    if (!is.null(out$error)) {
      error.msg <- out$error
      next
    }
    results[[length(results) + 1]] <- out$fit
    ols.tar.coef <- rbind(ols.tar.coef, out$tar.coef)
    ols.tar.p    <- rbind(ols.tar.p,    out$tar.p)
    ols.tar.r2   <- rbind(ols.tar.r2,   out$tar.r2)
    ols.alt.coef <- rbind(ols.alt.coef, out$alt.coef)
    ols.alt.p    <- rbind(ols.alt.p,    out$alt.p)
    ols.alt.r2   <- rbind(ols.alt.r2,   out$alt.r2)
  }

  n.valid <- length(results)
  if (n.valid == 0) stop(paste("The DDA call failed in every bootstrap sample:", error.msg))
  if (n.valid < iter) warning(paste(iter - n.valid, "of", iter, "bootstrap samples failed and were dropped. Last error:", error.msg), call. = FALSE)

  ### --- aggregated test statistics

  agg <- bag.aggregate(results, agg.stat, trim.prob, win.prob)

  ### --- model selection decisions and their proportions

  dec <- bag.decisions(results, alpha) # 0.2.0
  decisions <- dec$decisions
  props <- dec$decision.proportions

  ### --- output

  output <- list(bagged.results = results,
                 aggregated.stats = agg,
                 decisions = decisions,
                 decision.proportions = props,
                 ols = list(target = list(formula = formula.tar, coef = ols.tar.coef,
                                          p.value = ols.tar.p, r.squared = ols.tar.r2),
                            alternative = list(formula = formula.alt, coef = ols.alt.coef,
                                               p.value = ols.alt.p, r.squared = ols.alt.r2)),
                 n.valid.iterations = n.valid,
                 alpha = alpha,
                 agg.stat = agg.stat,
                 trim.prob = trim.prob,
                 win.prob = win.prob)

  type <- sub("dda.", "", class(dda.result)[1], fixed = TRUE)
  class(output) <- c(paste0("dda.bagging.", type), "dda.bagging")

  if (!is.null(save.file)) saveRDS(output, file = save.file)

  return(output)
}


#' @title Print Method for \code{dda.bagging} Objects
#'
#' @param x An object of class \code{dda.bagging} (\code{dda.bagging.indep},
#'   \code{dda.bagging.vardist}, or \code{dda.bagging.resdist}) when using
#'   \code{print}.
#' @param ... Additional arguments to be passed to the function.
#'
#' @export
#' @rdname dda.bagging
#' @method print dda.bagging

print.dda.bagging <- function(x, agg.stat = NULL, trim.prob = x$trim.prob, win.prob = x$win.prob, ...){
  # agg.stat recomputes the aggregated statistics from the stored bootstrap results
  object <- reaggregate.bagging(x, agg.stat, trim.prob, win.prob)

  cat("\n")
  cat("BOOTSTRAP AGGREGATED DDA", "\n")
  cat(paste("Number of bootstrap samples:", object$n.valid.iterations), "\n")
  cat(paste("Aggregation method:", object$agg.stat), "\n")
  cat("Test statistics are aggregated across bootstrap samples.", "\n")
  cat("P-values are pooled with the harmonic mean p-value.", "\n")

  print(object$aggregated.stats)

  invisible(x)
}


#' @title Re-aggregate a Bootstrap Aggregated DDA Object
#'
#' @description Recomputes the aggregated test statistics of a
#'   \code{dda.bagging} object with a different aggregation method. The
#'   bootstrap results are reused; no resampling is done. With
#'   \code{agg.stat = NULL} the object is returned unchanged.
#'
#' @keywords internal
#' @noRd

reaggregate.bagging <- function(object, agg.stat = NULL, trim.prob = object$trim.prob, win.prob = object$win.prob){

  if (is.null(agg.stat)) return(object)
  agg.stat <- match.arg(agg.stat, c("mean", "median", "trimmed", "winsorized", "midhinge", "tukey"))

  object$aggregated.stats <- bag.aggregate(object$bagged.results, agg.stat, trim.prob, win.prob)
  object$agg.stat  <- agg.stat
  object$trim.prob <- trim.prob
  object$win.prob  <- win.prob
  object
}


#' @title Aggregate DDA Results Across Bootstrap Samples
#'
#' @description Returns a DDA object of the same class as the bootstrap
#'   results in which every test statistic is aggregated with
#'   \code{agg.stat} and every p-value is pooled with \code{agg.p} across
#'   bootstrap samples. The object prints with the print method of the
#'   original DDA function.
#'
#' @keywords internal
#' @noRd
bag.aggregate <- function(results, agg.stat, trim.prob, win.prob){

  first <- results[[1]]

  # aggregate of one stored value; index is its position in a DDA object,
  # e.g. c("hsic.yx", "p.value") or list("breusch.pagan", 2, "p.value");
  # p gives the elements of the stored value that are p-values
  bag <- function(index, p = NULL){
    out <- first
    for (k in index) out <- out[[k]]
    values <- matrix(NA, nrow = length(results), ncol = length(out))
    for (i in 1:length(results)) {
      value <- results[[i]]
      for (k in index) value <- value[[k]]
      if (!is.null(value)) values[i, ] <- as.numeric(value)
    }
    for (j in 1:length(out)) {
      if (j %in% p) {
        out[j] <- agg.p(values[, j])
      } else {
        out[j] <- agg.value(values[, j], agg.stat, trim.prob, win.prob)
      }
    }
    out
  }

  agg <- list()

  if (inherits(first, "dda.vardist")) {

    for (test in c("agostino", "anscombe")) {
      for (m in c("predictor", "outcome")) {
        agg[[test]][[m]] <- list(statistic = bag(c(test, m, "statistic")),
                                 p.value = bag(c(test, m, "p.value"), p = 1))
      }
    }

    for (s in c("skewdiff", "kurtdiff", "cor12diff", "cor13diff", "RHS", "RCC", "Rtanh")) agg[[s]] <- bag(s)

    agg$boot.args <- first$boot.args
    agg$boot.warning <- sign(agg$anscombe$predictor$statistic[1]) != sign(agg$anscombe$outcome$statistic[1])
  }

  if (inherits(first, "dda.resdist")) {

    for (test in c("agostino", "anscombe")) {
      for (m in c("target", "alternative")) {
        agg[[test]][[m]] <- list(statistic = bag(c(test, m, "statistic")),
                                 p.value = bag(c(test, m, "p.value"), p = 1))
      }
    }

    # skewdiff and kurtdiff hold the difference, z, p and (with B > 0) the
    # lower and upper limits; the third element is the p-value
    agg$skewdiff <- bag("skewdiff", p = 3)
    agg$kurtdiff <- bag("kurtdiff", p = 3)

    if (!is.null(first$cor12diff)) {
      for (s in c("cor12diff", "cor13diff", "RHS3", "RCC", "RHS4")) agg[[s]] <- bag(s)
      agg$boot.args <- first$boot.args
      agg$boot.warning <- sign(agg$anscombe$alternative$statistic[1]) != sign(agg$anscombe$target$statistic[1])
    }

    agg$probtrans <- first$probtrans
  }

  if (inherits(first, "dda.indep")) {

    for (m in c("hsic.yx", "hsic.xy")) {
      agg[[m]] <- list(statistic = bag(c(m, "statistic")),
                       p.value = bag(c(m, "p.value"), p = 1))
    }
    agg$hsic.method <- first$hsic.method

    for (m in c("distance.cor.dcor.yx", "distance.cor.dcor.xy")) {
      agg[[m]] <- list(statistic = bag(c(m, "statistic")),
                       p.value = bag(c(m, "p.value"), p = 1))
    }

    if (!is.null(first$breusch.pagan)) {
      agg$breusch.pagan <- list()
      for (k in 1:4) {
        agg$breusch.pagan[[k]] <- list(statistic = bag(list("breusch.pagan", k, "statistic")),
                                       parameter = bag(list("breusch.pagan", k, "parameter")),
                                       p.value = bag(list("breusch.pagan", k, "p.value"), p = 1))
      }
    }

    if (!is.null(first$nlfun)) {
      for (m in c("nlcor.yx", "nlcor.xy")) {
        # fourth element of t1, t2 and t3 is the p-value
        agg[[m]] <- list(t1 = bag(c(m, "t1"), p = 4),
                         t2 = bag(c(m, "t2"), p = 4),
                         t3 = bag(c(m, "t3"), p = 4),
                         func = first[[m]]$func)
      }
      agg$nlfun <- first$nlfun
    }

    if (!is.null(first$out.diff)) {
      agg$out.diff <- bag("out.diff")
      agg$boot.args <- first$boot.args
      agg$boot.warning <- FALSE
    }
  }

  agg$var.names <- first$var.names
  class(agg) <- class(first)
  agg
}


#' @title Aggregate a Numeric Vector
#'
#' @description Summarizes the values of one statistic across bootstrap
#'   samples. Non-finite values are dropped.
#'
#' @keywords internal
#' @noRd
agg.value <- function(x, agg.stat, trim.prob, win.prob){

  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA)

  if (agg.stat == "mean")     return(mean(x))
  if (agg.stat == "median")   return(median(x))
  if (agg.stat == "trimmed")  return(mean(x, trim = trim.prob))
  if (agg.stat == "midhinge") return(mean(quantile(x, probs = c(0.25, 0.75), names = FALSE)))

  # winsorized mean: tails clamped at the win.prob quantiles
  if (agg.stat == "winsorized") {
    q <- quantile(x, probs = c(win.prob, 1 - win.prob), names = FALSE)
    x[x < q[1]] <- q[1]
    x[x > q[2]] <- q[2]
    return(mean(x))
  }

  # Tukey's trimean: (Q1 + 2 * Md + Q3) / 4
  if (agg.stat == "tukey") {
    q <- quantile(x, probs = c(0.25, 0.50, 0.75), names = FALSE)
    return((q[1] + 2 * q[2] + q[3]) / 4)
  }

  stop("Unknown agg.stat. Choose 'mean', 'median', 'trimmed', 'winsorized', 'midhinge', or 'tukey'.")
}


#' @title Pool p-values Across Bootstrap Samples
#'
#' @description Asymptotically exact harmonic mean p-value (Wilson, 2019)
#'   with equal weights for the p-values of one test across bootstrap
#'   samples. Non-finite values are dropped. A p-value of zero gives a
#'   pooled p-value of zero.
#'
#' @keywords internal
#' @noRd
agg.p <- function(p){

  p <- p[is.finite(p)]
  if (length(p) == 0) return(NA)
  if (any(p == 0)) return(0)

  unname(harmonicmeanp::p.hmp(p, L = length(p), multilevel = FALSE))
}


#' @title Model Selection Decisions Across Bootstrap Samples
#'
#' @description Applies \code{dda.decisions} to every bootstrap sample and
#'   computes the proportion of each decision per test. Used by
#'   \code{dda.bagging} and by \code{summary} when \code{alpha} is changed.
#'
#' @param results A list of DDA results, one per bootstrap sample.
#' @param alpha Numeric. Significance level.
#'
#' @return A list with the matrix of decisions and the matrix of decision
#'   proportions.
#'
#' @keywords internal
#' @noRd
bag.decisions <- function(results, alpha){

  tests <- names(dda.decisions(results[[1]], alpha))
  decisions <- matrix(NA, nrow = length(results), ncol = length(tests), dimnames = list(NULL, tests))
  for (i in seq_along(results)) decisions[i, ] <- dda.decisions(results[[i]], alpha)[tests]

  if (inherits(results[[1]], "dda.indep")) {
    levs <- c("Target", "Alternative", "Confounding", "Undecided")
  } else {
    levs <- c("Target", "Alternative", "Undecided")
  }

  props <- matrix(NA, nrow = ncol(decisions), ncol = length(levs),
                  dimnames = list(colnames(decisions), levs))
  for (test in colnames(decisions)) {
    dec <- decisions[, test]
    dec <- dec[!is.na(dec)]
    for (lev in levs) props[test, lev] <- mean(dec == lev)
  }

  list(decisions = decisions, decision.proportions = props)
}


#' @title Model Selection Decisions for a DDA Object
#'
#' @description Translates the tests stored in a \code{dda.indep},
#'   \code{dda.resdist}, or \code{dda.vardist} object into model selection
#'   decisions (\code{"Target"}, \code{"Alternative"}, \code{"Confounding"},
#'   or \code{"Undecided"}). The rules are listed in the details of
#'   \code{dda.bagging}.
#'
#' @param dda.result An output object from \code{dda.indep},
#'   \code{dda.resdist}, or \code{dda.vardist}.
#' @param alpha Numeric. Significance level (default: 0.05).
#'
#' @return A named character vector with one decision per test.
#'
#' @keywords internal
#' @noRd
dda.decisions <- function(dda.result, alpha = 0.05){

  # separate tests: p.yx from the target model, p.xy from the alternative model;
  # both significant is confounding for dda.indep and undecided otherwise
  decide.p <- function(p.yx, p.xy, alpha){
    if (is.na(p.yx) || is.na(p.xy)) return(NA)
    if (p.yx >  alpha & p.xy <= alpha) return("Target")
    if (p.yx <= alpha & p.xy >  alpha) return("Alternative")
    if (p.yx <= alpha & p.xy <= alpha & inherits(dda.result, "dda.indep")) return("Confounding")
    return("Undecided")
  }

  # separate residual tests of dda.resdist; under prob.trans = TRUE the
  # target and alternative p-values swap roles
  decide.p.resdist <- function(p.yx, p.xy, prob.trans, alpha){
    if (is.na(p.yx) || is.na(p.xy)) return(NA)
    if (isTRUE(prob.trans)) {
      if (p.yx <= alpha & p.xy >  alpha) return("Target")
      if (p.yx >  alpha & p.xy <= alpha) return("Alternative")
    } else if (isFALSE(prob.trans)) {
      if (p.yx >  alpha & p.xy <= alpha) return("Target")
      if (p.yx <= alpha & p.xy >  alpha) return("Alternative")
    } else stop("The prob.trans setting of the dda.resdist object is missing.")
    return("Undecided")
  }

  # asymptotic difference tests: significance from p, direction from the difference
  decide.test <- function(diff, p, alpha){
    if (is.na(diff) || is.na(p)) return(NA)
    if (p <= alpha & diff > 0) return("Target")
    if (p <= alpha & diff < 0) return("Alternative")
    return("Undecided")
  }

  # difference statistics: bootstrap CI with elements named lower and upper
  decide.ci <- function(ci){
    lower <- ci["lower"]
    upper <- ci["upper"]
    if (is.na(lower) || is.na(upper)) return(NA)
    if (lower > 0 & upper > 0) return("Target")
    if (lower < 0 & upper < 0) return("Alternative")
    return("Undecided")
  }

  obj <- dda.result
  dec <- c()

  if (inherits(obj, "dda.vardist")) {

    dec["agostino"] <- decide.p(obj$agostino$outcome$p.value, obj$agostino$predictor$p.value, alpha)
    dec["anscombe"] <- decide.p(obj$anscombe$outcome$p.value, obj$anscombe$predictor$p.value, alpha)

    for (s in c("skewdiff", "kurtdiff", "cor12diff", "RHS", "cor13diff", "RCC", "Rtanh")) dec[s] <- decide.ci(obj[[s]])

  } else if (inherits(obj, "dda.resdist")) {

    dec["agostino"] <- decide.p.resdist(obj$agostino$target$p.value, obj$agostino$alternative$p.value, obj$probtrans, alpha)
    dec["anscombe"] <- decide.p.resdist(obj$anscombe$target$p.value, obj$anscombe$alternative$p.value, obj$probtrans, alpha)

    dec["skewdiff.test"] <- decide.test(obj$skewdiff[1], obj$skewdiff["p.value"], alpha)
    dec["kurtdiff.test"] <- decide.test(obj$kurtdiff[1], obj$kurtdiff["p.value"], alpha)

    for (s in c("skewdiff", "kurtdiff", "cor12diff", "RHS3", "cor13diff", "RHS4", "RCC")) {
      if ("lower" %in% names(obj[[s]])) dec[s] <- decide.ci(obj[[s]])
    }

  } else if (inherits(obj, "dda.indep")) {

    dec["hsic"] <- decide.p(obj$hsic.yx$p.value, obj$hsic.xy$p.value, alpha)
    dec["dcor"] <- decide.p(obj$distance.cor.dcor.yx$p.value, obj$distance.cor.dcor.xy$p.value, alpha)

    ## OLD
    ## # robust Breusch-Pagan tests are elements 2 (target) and 4 (alternative)
    ## if (!is.null(obj$breusch.pagan)) {
    ##   dec["bp"] <- decide.p(obj$breusch.pagan[[2]]$p.value, obj$breusch.pagan[[4]]$p.value, alpha)
    ## }
    ## NEW 0.2.0
    # Breusch-Pagan tests are elements 1 (target) and 3 (alternative)
    if (!is.null(obj$breusch.pagan)) {
      dec["bp"] <- decide.p(obj$breusch.pagan[[1]]$p.value, obj$breusch.pagan[[3]]$p.value, alpha)
    }

    # smallest p-value of the three non-linear correlation tests, Bonferroni corrected
    if (!is.null(obj$nlcor.yx)) {
      p.yx <- min(obj$nlcor.yx$t1[4], obj$nlcor.yx$t2[4], obj$nlcor.yx$t3[4])
      p.xy <- min(obj$nlcor.xy$t1[4], obj$nlcor.xy$t2[4], obj$nlcor.xy$t3[4])
      dec["nlcor"] <- decide.p(p.yx, p.xy, alpha / 3)
    }

    if (!is.null(obj$out.diff)) {
      dec["hsic.diff"] <- decide.ci(obj$out.diff["HSIC", ])
      dec["dcor.diff"] <- decide.ci(obj$out.diff["dCor", ])
      dec["mi.diff"]   <- decide.ci(obj$out.diff["MI", ])
    }

  } else stop("dda.result must be a dda.indep, dda.resdist, or dda.vardist object.")

  dec
}
