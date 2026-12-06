# befa-reliability.R
# Omega reliability coefficients from the posterior draws
# Author: Ricardo Rey-Sáez
# Last modified: 06-12-2026

# Public functions

#' Bayesian Reliability Estimation (McDonald's Omega)
#'
#' Computes McDonald's omega for the total score and for the subscale of each
#' factor at every posterior draw, so the coefficients come with their full
#' posterior distribution.
#'
#' @param object A `befa` object returned by [befa()].
#' @param probs Numeric vector of length 2 with the quantiles of the credible
#'   intervals (default `c(0.025, 0.975)`).
#'
#' @details
#' Unlike Cronbach's \eqn{\alpha}, which assumes equal loadings, omega follows
#' the congeneric structure of the factor model. The coefficients use the
#' standardized solution (\eqn{\mathbf{\Lambda}} and \eqn{\mathbf{\Psi}} of
#' standardized items, with orthogonal factors), so they describe sums of the
#' standardized items in every data model.
#'
#' * Omega total, the share of the variance of the total score due to all the
#'   factors:
#'   \deqn{\omega_t = \frac{\sum_m (\sum_j \lambda_{jm})^2}
#'   {\sum_m (\sum_j \lambda_{jm})^2 + \sum_j \psi_j}}
#' * Omega of factor m, the reliability of its subscale as a measure of that
#'   factor (Flora, 2020). The subscale \eqn{S_m} holds the items whose
#'   largest loading (in absolute value, posterior mean) is on factor m, as
#'   [summary.befa()] groups them. The numerator is the variance that factor
#'   m gives to the sum of those items, and the denominator the variance of
#'   that sum, cross-loadings included:
#'   \deqn{\omega_m = \frac{(\sum_{j \in S_m} \lambda_{jm})^2}
#'   {\sum_k (\sum_{j \in S_m} \lambda_{jk})^2 + \sum_{j \in S_m} \psi_j}}
#'   A factor on which no item loads mostly has no subscale; its omega is
#'   `NA`.
#'
#' @return A list of class `befa_reliability` with:
#' * `$omega_draws`: A `draws_array` with `omega_total` and `omega_F1`, ...,
#'   `omega_FM`.
#' * `$summary`: Their posterior summaries from [posterior::summarise_draws()].
#' * `$total`: The posterior mean, SD and credible interval of omega total.
#' * `$subscales`: The same for each factor, one row per factor.
#' * `$subscale_items`: The items of the subscale of each factor.
#'
#' @references
#' Flora, D. B. (2020). Your coefficient alpha is probably wrong, but which
#' coefficient omega is right? A tutorial on using R to obtain better
#' reliability estimates. *Advances in Methods and Practices in Psychological
#' Science, 3*(4), 484--501. \doi{10.1177/2515245920951747}
#'
#' McDonald, R. P. (1999). *Test Theory: A Unified Treatment*. Lawrence Erlbaum
#' Associates.
#'
#' @examples
#' \dontrun{
#' fit <- befa(HS_data, n_factors = 3, seed = 17)
#' befa_reliability(fit)$subscales
#' }
#'
#' @export
befa_reliability <- function(object, probs = c(0.025, 0.975)) {
  if (inherits(object, "befa_list")) {
    return(lapply(object, befa_reliability, probs = probs))
  }
  .check_befa_object(object)
  if (!is.null(object$reliability)) return(object$reliability)
  if (!is.numeric(probs) || length(probs) != 2L || any(probs <= 0 | probs >= 1)) {
    .befa_stop("`probs` must hold two probabilities between 0 and 1.")
  }

  std <- .metric_draws(object, "std")
  J <- object$stan_data$J
  M <- object$n_factors
  lambda <- .stacked_draws(std, "Lambda_std")
  psi <- .stacked_draws(std, "Psi_std")

  # Omega total: the sum of all the items
  sums <- .loading_sums(lambda, J, M, seq_len(J))
  common <- .common_variance(object, sums)
  total <- common / (common + rowSums(psi))

  # Omega of each factor: the sum of the items of its subscale
  items <- .subscale_items(lambda, J, M)
  factors <- vapply(seq_len(M), function(m) {
    if (!length(items[[m]])) return(rep(NA_real_, nrow(lambda)))
    sums <- .loading_sums(lambda, J, M, items[[m]])
    error <- rowSums(psi[, items[[m]], drop = FALSE])
    sums[, m]^2 / (.common_variance(object, sums) + error)
  }, numeric(nrow(lambda)))
  omega <- cbind(total, matrix(factors, ncol = M))
  colnames(omega) <- c("omega_total", paste0("omega_F", seq_len(M)))

  dims <- dim(object$draws)
  draws <- .as_chains(omega, dims[1L], dims[2L])
  describe <- function(x) {
    if (anyNA(x)) {
      return(data.frame(Estimate = NA_real_, SD = NA_real_, Lower = NA_real_,
                        Upper = NA_real_))
    }
    q <- stats::quantile(x, probs, names = FALSE)
    data.frame(Estimate = mean(x), SD = stats::sd(x), Lower = q[1L],
               Upper = q[2L])
  }
  subscales <- do.call(rbind, lapply(seq_len(M), function(m) {
    describe(omega[, m + 1L])
  }))
  rownames(subscales) <- paste0("F", seq_len(M))
  item_names <- object$data$item_names
  if (is.null(item_names)) item_names <- .item_labels(NULL, J)
  structure(list(
    omega_draws = draws, summary = posterior::summarise_draws(draws),
    total = as.list(describe(omega[, 1L])), subscales = subscales,
    subscale_items = stats::setNames(lapply(items, function(i) item_names[i]),
                                     rownames(subscales)),
    probs = probs
  ), class = "befa_reliability")
}

# Internal functions

# This function returns the subscale of each factor: the items whose largest
# absolute loading (posterior mean of the standardized loadings, one row per
# draw, column-major) is on that factor, as the summary groups them.
.subscale_items <- function(lambda, J, M) {
  L <- matrix(colMeans(lambda), J, M)
  main <- apply(abs(L), 1L, which.max)
  lapply(seq_len(M), function(m) which(main == m))
}

# This function returns, draw by draw, the sum of the loadings of `items` on
# each factor (one row per draw, one column per factor).
.loading_sums <- function(lambda, J, M, items) {
  sums <- vapply(seq_len(M), function(m) {
    rowSums(lambda[, (m - 1L) * J + items, drop = FALSE])
  }, numeric(nrow(lambda)))
  matrix(sums, ncol = M)
}

# This function returns, draw by draw, the variance that the factors of a fit
# give to a sum of items whose loadings add up to `sums` (one row per draw,
# one column per factor): the sum of their squares, since the factors are
# orthogonal.
.common_variance <- function(object, sums) rowSums(sums^2)
