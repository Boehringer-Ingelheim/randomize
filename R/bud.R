# R6 Class R6bud ---------------------------------------------------------------

#' @title
#' An R6 Class for the Block Urn Design
#'
#' @description
#' Represents the randomization method Block Urn Design.
#'
#' @details
#' Let \eqn{I = \{1,2, \ldots,K\}} denote the treatment set for the number of
#' treatments \eqn{K \in \mathbb{N}} and let \eqn{a_i \in \mathbb{N}} denote the
#' user-specified allocation ratio factor for treatment \eqn{i \in I}. The sum
#' of the corresponding allocation ratio factors, \eqn{\sum_I{a_i}}, is the
#' minimal number of assignments that satisfies exact balance.
#' \eqn{\lambda \cdot (a_1, a_2, \ldots, a_K)} is the target allocation.
#' Moreover, let \eqn{(n_1, n_2, \ldots, n_K)} denote the current allocation
#' distribution.
#'
#' The procedure is as follows. 1. Draw a random number \eqn{X \in I}
#' with probability distribution \eqn{\{(\lambda \cdot a_j - n_j) /
#' (\lambda \cdot \sum_I{a_i} - \sum_I{n_i}): j \in I\}}.
#' 2. Append \eqn{X} to the randomization sequence and increase
#' \eqn{n_X} by one. 3. When \eqn{n_i \geq a_i} for all \eqn{i \in I},
#' \eqn{(a_1, a_2, \ldots, a_K)} is subtracted from
#' \eqn{(n_1, n_2, \ldots, n_K)}.
#'
#' @family randomization procedures
#'
#' @include rand.R
#'
#' @references
#' Zhao, W. & Weng, Y. (2011). Block urn design - A new randomization algorithm
#' for sequential trials with two or more treatments and balanced or unbalanced
#' allocation. \emph{Contemporary Clinical Trials}, \strong{32}(6), 953-961.
#' https://doi.org/10.1016/j.cct.2011.08.004

R6bud <- R6::R6Class( #nolint: object_name_linter.
    "R6bud"
  , inherit = R6rand
  , portable = FALSE
  , cloneable = FALSE
  , private = list(

        method = function() {

            N <- private$N
            K <- private$K
            lambda <- private$params[["lambda"]]
            ratio <- private$ratio

            n <- integer(K)
            minAssignments <- sum(ratio)
            targetAllocation <- lambda * ratio
            blockSize <- lambda * minAssignments

            i <- 0L
            b <- 0L
            .len <- 0L
            .seq <- integer(0L)
            .bc  <- integer(0L)

            while (.len < N) {

                p <- (targetAllocation - n) / (blockSize - i)
                k <- sample(1L:K, 1L, replace = FALSE, prob = p)

                i <- i + 1L
                b <- b + 1L
                .len <- .len + 1L
                .seq <- c(.seq, k)
                n[k] <- n[k] + 1L

                if (all(n >= ratio)) {
                    i <- i - minAssignments
                    n <- n - ratio
                    .bc  <- c(.bc, b)
                    b <- 0L
                }
            }

            if (b != 0L) .bc <- c(.bc, b)

            .seq

        }

      , gcdMsg = function(i, x) {
            paste(
                "The greatest common divisor of "
              , i
              , " is "
              , x
              , ". "
              , "Must be one."
              , sep = ""
            )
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
        #' @param lambda number of minimal balanced sets per block
        #'
        #' @return A new \code{R6bud} object

        initialize = function(N, K, ratio, groups, lambda) {

            super$initialize(N, K, ratio, groups)

            if (length(lambda) != 1L) {
                rlang::abort(lenMsg("lambda", lambda, 1L))
            } else if (as.integer(lambda) != lambda) {
                rlang::abort(intMsg("lambda", lambda))
            } else if (!(lambda > 0L)) {
                rlang::abort(boundMsg("lambda", lambda, 0L))
            } else {
                private$params <<- list(lambda = as.integer(lambda))
            }

            if (any(as.integer(ratio) != ratio)) {
                rlang::abort(intMsg("ratio", ratio))
            } else if (any(ratio < 1L)) {
                rlang::abort(boundMsg("ratio", ratio, 1L, FALSE))
            } else {
                private$ratio <<- as.integer(ratio)
            }

            gcdRatio <- gcd(ratio)

            if (gcdRatio != 1L) {
               rlang::abort(gcdMsg("ratio", gcdRatio))
            }

            private$design <- paste("BUD(", lambda, ")", sep = "")

        }

    )
)


#' @title
#' Block Urn Design
#'
#' @description
#' Wrapper function for \code{R6bud$new}.
#'
#' @inheritParams overview
#' @param ratio integer vector containing the allocation ratio factors
#'
#' @return
#' R6 object of class \code{R6bud}.
#'
#' @export

bud <- function(
    N
  , lambda = 4L * K
  , K = 2L
  , ratio = rep(1L, K)
  , groups = LETTERS[1L:K]
) {
    R6bud$new(N, K, ratio, groups, lambda)
}
