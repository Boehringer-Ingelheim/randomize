# R6 Class R6mwud --------------------------------------------------------------

#' @title
#' An R6 Class for the Mass Weighted Urn Design
#'
#' @description
#' Represents the randomization method Mass Weighted Urn Design.
#'
#' @details
#' Let \eqn{I = \{1,2, \ldots,K\}} denote the treatment set for the number of
#' treatments \eqn{K \in \mathbb{N}}. Moreover, let \eqn{a_i \in \mathbb{Q}}
#' denote the user-specified allocation ratio factor for treatment
#' \eqn{i \in I}. The actual allocation ratio factor is denoted by
#' \eqn{w_i = \alpha \cdot a_i} where \eqn{\alpha} is the total mass of the urn.
#' The set of treatments with positive actual allocation ratio is
#' \eqn{J = \{i \in I: w_i > 0\}}.
#'
#' The procedure is as follows. 1. Draw a random number \eqn{X \in J}
#' with probability distribution \eqn{\{w_i/\sum_J{w_j}: i \in J\}}. 2.
#' Append \eqn{X} to the randomization sequence. 3. The actual allocation ratio
#' factors are updated: \eqn{w_i = w_i + a_i} for \eqn{i \in I} and
#' \eqn{w_X = w_X - \sum_I{a_j}}.
#'
#' The procedure is stopped when the desired sequence length is reached.
#'
#' @family randomization procedures
#'
#' @include rand.R
#'
#' @references
#' Zhao, W. (2015). Mass weighted urn design - A new randomization algorithm for
#' unequal allocations. \emph{Contemporary clinical trials}, \strong{43},
#' 209-216.
#' https://doi.org/10.1016/j.cct.2015.06.008

R6mwud <- R6::R6Class( #nolint: object_name_linter.
    "R6mwud"
  , inherit = R6rand
  , portable = FALSE
  , cloneable = FALSE
  , private = list(

        method = function() {

            N <- private$N
            K <- private$K
            alpha <- private$params[["alpha"]]
            ratio <- private$ratio

            if (is.integer(ratio)) {
                ratio <- ratio %/% gcd(ratio)
            }

            sumRatio <- sum(ratio)

            .seq <- integer(0L)
            .len <- 0L

            mass <- alpha * ratio

            while (.len < N) {

                i <- which(mass > 0L)
                L <- length(i)

                if (L > 1L) {
                    k <- sample(
                        i
                      , 1L
                      , replace = FALSE
                      , prob = mass[i] / sum(mass[i])
                    )
                } else {
                    k <- i
                }

                .seq <- c(.seq, k)
                .len <- .len + 1L

                mass <- mass + ratio
                mass[k] <- mass[k] - sumRatio

            }

            .seq
        }

    )
  , public = list(

        #' @description
        #' Creates a new instance of this R6 class.
        #'
        #' @param N the total sample size for the trial
        #' @param K number of treatment groups
        #' @param ratio numeric vector containing the allocation ratio factors
        #' @param groups character vector containing the labels for the
        #' different treatments
        #' @param alpha the total mass of the urn
        #'
        #' @return A new \code{R6mwud} object


        initialize = function(N, K, ratio, groups, alpha) {

            super$initialize(N, K, ratio, groups)

            if (length(alpha) != 1L) {
                rlang::abort(lenMsg("alpha", alpha, 1L))
            } else if (alpha < 1L) {
                rlang::abort(boundMsg("alpha", alpha, 1L, FALSE))
            } else {
                private$params <<- list(alpha = alpha)
            }

            if (!all(ratio > 0)) {
                rlang::abort(boundMsg("ratio", ratio, 0L))
            } else {
                private$ratio <<- ratio
            }

            private$design <- paste("MWUD(", alpha, ")", sep = "")

        }

    )
)


#' @title
#' Mass Weighted Urn Design
#'
#' @description
#' Wrapper function for \code{R6mwud$new}.
#'
#' @inheritParams overview
#' @param ratio numeric vector containing the allocation ratio factors
#'
#' @return
#' R6 object of class \code{R6mwud}.
#'
#' @export

mwud <- function(
    N
  , alpha
  , K = 2L
  , ratio = rep(1L, K)
  , groups = LETTERS[1L:K]
) {
    R6mwud$new(N, K, ratio, groups, alpha)
}
