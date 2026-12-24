# R6 Class R6bsd ---------------------------------------------------------------

#' @title
#' An R6 Class for the Big Stick Design
#'
#' @description
#' Represents the randomization method Big Stick Design.
#'
#' @details
#' Let \eqn{a_i = 1} denote the allocation ratio factor for treatment
#' \eqn{i = 1,2} and let \eqn{c \in \mathbb{N}} denote the maximum tolerated
#' imbalance. Moreover, let \eqn{N_t \in \mathbb{N}_0 \times
#' \mathbb{N}_0} denote the allocation after \eqn{t = 1,2, \ldots, T} draws,
#' \eqn{T \in \mathbb{N}}.
#'
#' The randomization procedure is as follows. Let \eqn{Y} denote the current
#' treatment sequence. 1. Calculate the imbalance \eqn{\Delta = N_{t,1} -
#' N_{t,2}}. 2. If \eqn{|\Delta| < c} draw \eqn{X \in \{1,2\}} with
#' probability \eqn{\mathbb{P}(X = 1) = \mathbb{P}(X = 2) = 1/2} and attach
#' \eqn{X} to \eqn{Y}. Otherwise, attach \eqn{X=1} or \eqn{X=2} to \eqn{Y} when
#' \eqn{\Delta = -c} or \eqn{\Delta = c}, respectively.
#'
#' @family randomization procedures
#'
#' @include rand.R
#'
#' @references
#' Soares, J. F. & Wu, C. F. J. (1983). Some Restricted randomization rules in
#' sequential designs. \emph{Communications in Statistics - Theory and Methods},
#' \strong{12}(17), 2017-2034.
#' https://doi.org/10.1080/03610928308828586

R6bsd <- R6::R6Class( #nolint: object_name_linter.
    "R6bsd"
  , inherit = R6rand
  , portable = FALSE
  , cloneable = FALSE
  , private = list(

        method = function() {

            N <- private$N
            K <- private$K
            mti <- private$params[["mti"]]
            ratio <- private$ratio

            sumRatio <- as.integer(K)
            .mti <- mti * sumRatio

            n <- integer(K)
            .seq <- integer(0L)
            .len <- 0L
            .imb <- numeric(K)

            while (.len < N) {

                .tot <- sum(abs(.imb))

                if (.tot >= .mti) {
                    i <- which(.imb < 0L)
                } else {
                    i <- sample(
                        seq_along(.imb)
                      , 1L
                      , replace = FALSE
                      , prob = rep(1 / 2L, 2L)
                    )
                }

                n[i] <- n[i] + 1L
                .seq <- c(.seq, i)
                .len <- .len + 1L
                .imb <- n * sumRatio - sum(n) * ratio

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
        #' @param ratio integer vector containing the allocation ratio factors
        #' @param groups character vector containing the labels for the
        #' different treatments
        #' @param mti maximum tolerated imbalance in patient numbers during the
        #' trial
        #'
        #' @return A new \code{R6bsd} object

        initialize = function(N, K, ratio, groups, mti) {

            super$initialize(N, K, ratio, groups)

            if (length(mti) != 1L) {
                rlang::abort(lenMsg("mti", mti, 1L))
            } else if (as.integer(mti) != mti) {
                rlang::abort(intMsg("mti", mti))
            } else if (!(mti > 0L)) {
                rlang::abort(boundMsg("mti", mti, 0L))
            } else {
                private$params <<- list(mti = as.integer(mti))
            }

            if (any(as.integer(ratio) != ratio)) {
                rlang::abort(intMsg("ratio", ratio))
            } else if (any(ratio < 1L)) {
                rlang::abort(boundMsg("ratio", ratio, 1L, FALSE))
            } else {
                private$ratio <<- as.integer(ratio)
            }

            private$design <- paste("BSD(", mti, ")", sep = "")

        }

    )
)


#' @title
#' Big Stick Design
#'
#' @description
#' Wrapper function for \code{R6bsd$new}.
#'
#' @inheritParams overview
#'
#' @return
#' R6 object of class \code{R6bsd}.
#'
#' @export

bsd <- function(
    N
  , mti
  , groups = LETTERS[1L:2L]
) {
    R6bsd$new(N, 2L, rep(1L, 2L), groups, mti)
}
