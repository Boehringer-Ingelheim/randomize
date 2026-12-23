# R6 Class R6crd ---------------------------------------------------------------

#' @title
#' An R6 Class for the Completely Randomized Design
#'
#' @description
#' Represents the randomization method Completely Randomized Design.
#'
#' @details
#' This procedure generates a random sample from the multinomial distribution
#' with parameters \eqn{N} and \eqn{p = (a_1, a_2, \ldots, a_K) / \sum_{i} a_i}.
#'
#' @family randomization procedures
#'
#' @include rand.R
#'
#' @references
#' Ryeznik Y. & Sverdlov O. (2018). A comparative study of restricted
#' randomization procedures for multiarm trials with equal or unequal treatment
#'  allocation ratios. \emph{Statistics in Medicine},
#' \strong{37}(21), 3056–3077.
#' https://doi.org/10.1002/sim.7817


R6crd <- R6::R6Class( #nolint: object_name_linter.
    "R6crd"
  , inherit = R6rand
  , portable = FALSE
  , cloneable = FALSE
  , private = list(

        method = function() {

            N <- private$N
            K <- private$K
            ratio <- private$ratio

            if (is.integer(ratio)) {
                ratio <- ratio %/% gcd(ratio)
            }

            sumRatio <- sum(ratio)
            p <- ratio / sumRatio

            sample(1L:K, size = N, prob = p, replace = TRUE)

        }

    )
  , public = list(

        #' @description
        #' Creates a new instance of this R6 class.
        #'
        #' @param N the total sample size for the trial
        #' @param K number of treatment groups
        #' @param ratio integer vector containing the allocation ratio factors
        #' @param groups character vector containing the labels for the
        #' different treatments
        #'
        #' @return A new \code{R6crd} object

        initialize = function(N, K, ratio, groups) {

            super$initialize(N, K, ratio, groups)

            if (!all(ratio > 0)) {
                rlang::abort(boundMsg("ratio", ratio, 0L))
            } else {
                private$ratio <<- ratio
            }

            private$design <- "CRD"

        }

    )
)


#' @title
#' Completely Randomized Design
#'
#' @description
#' Wrapper function for \code{R6crd$new}.
#'
#' @inheritParams overview
#' @param ratio integer vector containing the allocation ratio factors
#'
#' @return
#' R6 object of class \code{R6crd}.
#'
#' @export

crd <- function(
    N
  , K = 2L
  , ratio = rep(1L, K)
  , groups = LETTERS[1L:K]
) {
    R6crd$new(N, K, ratio, groups)
}
