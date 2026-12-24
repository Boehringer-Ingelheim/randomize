# R6 Class R6bcdwit ------------------------------------------------------------


#' @title
#' An R6 Class for the Biased Coin Design with Imbalance Tolerance
#'
#' @description
#' Represents the randomization method Biased Coin Design with Imbalance
#' Tolerance.
#'
#' @details
#' Let \eqn{I = \{1,2\}} denote the treatment set. Moreover, let \eqn{a_i = 0.5}
#' denote the allocation ratio factor for treatment \eqn{i \in I}.
#' \eqn{p \in ]0.5,1.0[} denotes the success probability of the biased coin and
#' \eqn{b \in \mathbb{N}} denotes the maximum tolerated imbalance.
#'
#' Let \eqn{(N_1, N_2)} denote the current allocation distribution. 1. Calculate
#' the imbalance \eqn{\Delta_i = N_i \cdot \sum_{j \in I} a_j - a_i \cdot
#' \sum_{j \in I} N_j} for each \eqn{i \in I}. 2. If \eqn{-b < \Delta_i < 0}
#' assign \eqn{p} to \eqn{w_i}; if \eqn{0 < \Delta_i < b} assign \eqn{1-p} to
#' \eqn{w_i}; if \eqn{\Delta_i = -b} assign \eqn{1} to \eqn{w_i}; if
#' \eqn{\Delta_i = b} assign \eqn{0} to \eqn{w_i}; otherwise assign
#' \eqn{a_i \,/\, \sum_{j \in I} a_j} to \eqn{w_i}. 3. Draw a
#' random \eqn{X \in I} with probability distribution \eqn{\{w_i: i \in I\}}.
#'
#' @family randomization procedures
#'
#' @include rand.R
#'
#' @references
#' Yung-Pin, C. (1999). Biased coin design with imbalance tolerance.
#' \emph{Communications in Statistics. Stochastic Models}, \strong{15}(5),
#' 953–975.
#' https://doi.org/10.1080/15326349908807570

R6bcdwit <- R6::R6Class( #nolint: object_name_linter.
    "R6bcdwit"
  , inherit = R6rand
  , portable = FALSE
  , cloneable = FALSE
  , private = list(

        method = function() {

            N <- private$N
            K <- private$K
            p <- private$params[["p"]]
            mti <- private$params[["mti"]]
            ratio <- private$ratio

            sumRatio <- sum(ratio)

            n <- integer(K)
            .seq <- integer(0L)
            .len <- 0L

            while (.len < N) {

                imb <- n * sumRatio - sum(n) * ratio

                i <- which(imb < 0L & -mti < imb)
                j <- which(0L < imb & imb < mti)
                k <- which(!(-mti < imb))
                l <- which(!(imb < mti))

                if (length(i) > 0L) {
                    a[i] <- p
                    a[j] <- 1L - p
                } else if (length(k) > 0L) {
                    a[k] <- 1L
                    a[l] <- 0L
                } else {
                    a <- ratio / sumRatio
                }

                k <- sample(K, 1L, replace = FALSE, prob = a)
                n[k] <- n[k] + 1L

                .seq <- c(.seq, k)
                .len <- .len + 1L

            }

            .seq
        }

      , probMsg = function(i, x, ll, ul) {
            paste(
                if (length(x) > 1L) "All entries of "
              , i
              , " must be in "
              , "]"
              , sprintf("%.2f", ll)
              , ","
              , sprintf("%.2f", ul)
              , "["
              , "."
              , sep = ""
            )
        }

    )
  , public = list(

        #' @description
        #' Creates a new instance of this R6 class.
        #'
        #' @param N the total sample size for the trial
        #' @param groups character vector containing the labels for the
        #' different treatments
        #' @param p success probability of the biased coin
        #' @param mti maximum tolerated imbalance in patient numbers during the
        #' trial
        #'
        #' @return A new \code{R6bcdwit} object

        initialize = function(N, groups, p, mti) {

            K <- 2L
            ratio <- c(1L, 1L)

            super$initialize(N, K, ratio, groups)

            if (length(mti) != 1L) {
                rlang::abort(lenMsg("mti", mti, 1L))
            } else if (mti == Inf) {
                # see below
            } else if (as.integer(mti) != mti) {
                rlang::abort(intMsg("mti", mti))
            } else if (!(mti > 0L)) {
                rlang::abort(boundMsg("mti", mti, 0L))
            } else {
                mti <- as.integer(mti)
            }

            if (length(p) != 1L) {
                rlang::abort(lenMsg("p", p, 1L))
            } else if (!(p > 0.5 && p < 1)) {
                rlang::abort(probMsg("p", p, 0.5, 1))
            } else {
                # see below
            }

            prec <- nchar(as.character(as.expression(p))) - 2L

            private$params <<- list(mti = mti, p = p)
            private$design <- paste(
                "BCDWIT("
              , mti
              , ",", sprintf(paste("%.", prec, "f", sep = ""), p)
              , ")"
              , sep = ""
            )

        }

    )
)


#' @title
#' Biased Coin Design with Imbalance Tolerance
#'
#' @description
#' Wrapper function for \code{R6bcdwit$new}.
#'
#' @inheritParams overview
#'
#' @return
#' R6 object of class \code{R6bcdwit}.
#'
#' @export

bcdwit <- function(
    N
  , p
  , mti
  , groups = LETTERS[1L:2L]
) {
    R6bcdwit$new(N, groups, p, mti)
}
