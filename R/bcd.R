# R6 Class R6bcd ---------------------------------------------------------------


#' @title
#' An R6 Class for the Biased Coin Design
#'
#' @description
#' Represents the randomization method Biased Coin Design.
#'
#' @details
#' Let \eqn{I = \{1,2\}} denote the treatment set. Moreover, let \eqn{a_i = 0.5}
#' denote the allocation ratio factor for treatment \eqn{i \in I}.
#' \eqn{p \in ]0.5,1.0[} denotes the success probability of the biased coin.
#'
#' Let \eqn{(N_1, N_2)} denote the current allocation distribution. 1. Calculate
#' the imbalance \eqn{\Delta_i = N_i \cdot \sum_{j \in I} a_j - a_i \cdot
#' \sum_{j \in I} N_j} for each \eqn{i \in I}. 2. If \eqn{\Delta_i < 0} assign
#' \eqn{p} to \eqn{w_i}; if \eqn{\Delta_i > 0} assign \eqn{1-p} to \eqn{w_i};
#' otherwise assign \eqn{a_i \,/\, \sum_{j \in I} a_j} to \eqn{w_i}. 3. Draw a
#' random \eqn{X \in I} with probability distribution \eqn{\{w_i: i \in I\}}.
#'
#' @family randomization procedures
#'
#' @include bcdwit.R
#'
#' @references
#' Efron, B. (1971). Forcing a sequential experiment to be balanced.
#' \emph{Biometrika}, \strong{58}(3), 403-417.
#' https://doi.org/10.1093/biomet/58.3.403

R6bcd <- R6::R6Class( #nolint: object_name_linter.
    "R6bcd"
  , inherit = R6bcdwit
  , portable = FALSE
  , cloneable = FALSE
  , public = list(

        #' @description
        #' Creates a new instance of this R6 class.
        #'
        #' @param N the total sample size for the trial
        #' @param groups character vector containing the labels for the
        #' different treatments
        #' @param p success probability of the biased coin
        #'
        #' @return A new \code{R6bcd} object

        initialize = function(N, groups, p) {

            super$initialize(N, groups, p, Inf)
            private$design <- paste("BCD(", sprintf("%.2f", p), ")", sep = "")

        }

    )
)



#' @title
#' Biased Coin Design
#'
#' @description
#' Wrapper function for \code{R6bcd$new}.
#'
#' @inheritParams overview
#'
#' @return
#' R6 object of class \code{R6bcd}.
#'
#' @export

bcd <- function(
    N
  , p
  , groups = LETTERS[1L:2L]
) {
    R6bcd$new(N, groups, p)
}
