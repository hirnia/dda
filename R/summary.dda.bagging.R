#' @title Summary Method for Bootstrap Aggregated DDA Objects
#'
#' @description \code{summary} returns the proportion of model selection
#' decisions (i.e., target model, alternative model, presence of hidden
#' confounding, or undecided) across the bootstrap samples for bootstrap
#' aggregated Direction Dependence Analysis (DDA) objects.
#'
#' @param object An object of class \code{dda.bagging}
#'   (\code{dda.bagging.indep}, \code{dda.bagging.vardist}, or
#'   \code{dda.bagging.resdist}) obtained from \code{dda.bagging}.
#' @param show Character vector specifying the DDA statistics used to perform
#'   model selection. The function accepts
#'   \code{c("hsic", "dcor", "mi", "bp", "nlcor")} for independence
#'   properties and \code{c("skew", "kurt", "coskew", "cokurt")} for variable
#'   and residual distributions. If \code{NULL} (default), the function prints
#'   all DDA statistics available in the input object.
#' @param digits Integer. Number of decimal places used for rounding the
#'   proportions (default: 2).
#' @param alpha Numeric. Significance level used for decisions based on
#'   p-values. If \code{NULL} (default), the \code{alpha} of
#'   \code{\link{dda.bagging}} is used.
#' @param ... Additional arguments to be passed to the function.
#'
#' @details Decisions based on p-values use \code{alpha}, which the header of
#'   the output reports. When \code{alpha} differs from the value used in
#'   \code{dda.bagging}, the decisions are recomputed from the stored results
#'   of the bootstrap samples; no resampling is repeated. Decisions based on
#'   bootstrap confidence intervals use the \code{1 - alpha} intervals
#'   computed in \code{dda.bagging}; \code{alpha} in \code{summary} does not
#'   change them, which would require running \code{dda.bagging} again with
#'   the new \code{alpha}. Confounding is a possible
#'   decision only for the separate independence tests of \code{dda.indep}.
#'   The decision rules are listed in the details of \code{\link{dda.bagging}}.
#'
#' @return Invisibly returns the table of decision proportions.
#'
#' @examples
#' set.seed(123)
#' n <- 200
#' x <- rchisq(n, df = 4) - 4
#' e <- rnorm(n, sd = sqrt(6))
#' y <- 0.5 * x + e
#' d <- data.frame(x, y)
#'
#' base.model <- dda.vardist(y ~ x, pred = "x", data = d, B = 10)
#' bagged <- dda.bagging(base.model, data = d, iter = 10, progress = FALSE)
#'
#' ## proportion of model selection decisions across bootstrap samples
#' summary(bagged, show = c("skew", "kurt", "coskew", "cokurt"))
#'
#' ## third moment statistics only
#' summary(bagged, show = c("skew", "coskew"))
#'
#' ## decisions of the separate tests at alpha = 0.10
#' summary(bagged, show = c("skew", "kurt"), alpha = 0.10)
#'
#' @export
#' @rdname summary.dda.bagging
#' @method summary dda.bagging
summary.dda.bagging <- function(object, show = NULL, digits = 2, alpha = NULL, ...){

  ## OLD
  ## props <- object$decision.proportions
  ## NEW 0.2.0
  alpha.source <- "set in summary"
  if (is.null(alpha)) {
    alpha <- object$alpha
    alpha.source <- "set in dda.bagging"
  }
  if (!is.numeric(alpha) || length(alpha) != 1 || alpha <= 0 || alpha >= 1) {
    stop("alpha must be a single number between 0 and 1.")
  }
  if (isTRUE(all.equal(alpha, object$alpha))) {
    props <- object$decision.proportions
  } else {
    props <- bag.decisions(object$bagged.results, alpha)$decision.proportions
  }
  varnames <- object$aggregated.stats$var.names

  groups <- list(hsic   = c("hsic", "hsic.diff"),
                 dcor   = c("dcor", "dcor.diff"),
                 mi     = "mi.diff",
                 bp     = "bp",
                 nlcor  = "nlcor",
                 skew   = c("agostino", "skewdiff.test", "skewdiff"),
                 kurt   = c("anscombe", "kurtdiff.test", "kurtdiff"),
                 coskew = c("cor12diff", "RHS", "RHS3"),
                 cokurt = c("cor13diff", "RCC", "RHS4", "Rtanh"))

  labels <- c(hsic      = "HSIC",
              dcor      = "dCor",
              ## OLD
              ## bp        = "Robust BP-test",
              ## NEW 0.2.0
              bp        = "BP-test",
              nlcor     = "Non-linear Correlation",
              hsic.diff = "HSIC Difference",
              dcor.diff = "dCor Difference",
              mi.diff   = "MI Difference",
              agostino  = "Separate D'Agostino Tests",
              anscombe  = "Separate Anscombe-Glynn Tests",
              skewdiff.test = "Skewness Difference Test",
              kurtdiff.test = "Kurtosis Difference Test",
              skewdiff  = "Skewness Difference",
              kurtdiff  = "Kurtosis Difference",
              cor12diff = "Co-Skewness Difference",
              cor13diff = "Co-Kurtosis Difference",
              RHS       = "Hyvarinen-Smith (Co-Skewness) Difference",
              RHS3      = "Hyvarinen-Smith (Co-Skewness) Difference",
              RHS4      = "Hyvarinen-Smith (Co-Kurtosis) Difference",
              RCC       = "Chen-Chan (Co-Kurtosis) Difference",
              Rtanh     = "Hyvarinen-Smith (tanh) Difference")

  if (!is.null(show)) {
    keep <- c()
    for (s in show) {
      if (!s %in% names(groups)) stop(paste("Unknown statistic in show:", s))
      keep <- c(keep, groups[[s]])
    }
    props <- props[rownames(props) %in% keep, , drop = FALSE]
  }

  if (nrow(props) == 0) stop("None of the requested statistics are available in this object.")

  out <- props
  for (r in 1:nrow(out)) out[r, ] <- round_preserve_sum(props[r, ], digits)
  rownames(out) <- labels[rownames(props)]

  if (inherits(object, "dda.bagging.indep"))   type <- "Independence Properties"
  if (inherits(object, "dda.bagging.resdist")) type <- "Residual Distributions"
  if (inherits(object, "dda.bagging.vardist")) type <- "Variable Distributions"

  cat("\n")
  cat(paste("BOOTSTRAP AGGREGATED DDA:", type), "\n")
  cat(paste("Number of bootstrap samples:", object$n.valid.iterations), "\n")
  cat(paste("Proportion of model selection decisions (alpha = ", alpha, ", ", alpha.source, "):", sep = ""), "\n", "\n")

  print.default(format(out, nsmall = digits), print.gap = 2L, quote = FALSE)

  cat("---")
  cat("\n")
  cat(paste("Note: Target is", varnames[2], "->", varnames[1], sep = " "))
  cat("\n")
  cat(paste("      Alternative is", varnames[1], "->", varnames[2], sep = " "))
  cat("\n")
  if (!isTRUE(all.equal(alpha, object$alpha))) { # 0.2.0
    cat(paste0("      Bootstrap interval decisions use the ", 100 * (1 - object$alpha),
               "% intervals of dda.bagging."), "\n")
  }

  invisible(props)
}


#' @title Round Proportions so They Sum to One
#'
#' @description Rounds a vector of proportions down to \code{digits}
#'   decimals and adds the missing units to the entries with the largest
#'   remainders (largest remainder method).
#'
#' @keywords internal
#' @noRd
round_preserve_sum <- function(x, digits){

  if (any(is.na(x))) return(round(x, digits))

  scaled  <- x * 10^digits
  rounded <- floor(scaled)
  short   <- round(sum(scaled) - sum(rounded))

  add <- order(scaled - rounded, decreasing = TRUE)[seq_len(short)]
  rounded[add] <- rounded[add] + 1

  rounded / 10^digits
}
