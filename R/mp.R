# R6 Class R6mp ----------------------------------------------------------------

#' @title
#' An R6 Class for the Maximal Procedure
#'
#' @description
#' Represents the randomization method Maximal Procedure.
#'
#' @details
#' Let \eqn{a_i \in \mathbb{N}} denote the allocation ratio factor for treatment
#' \eqn{i = 1,2} and let \eqn{c \in \mathbb{N}} denote the maximum tolerated
#' imbalance. Moreover, let \eqn{N_t \in \mathbb{N}_0 \times
#' \mathbb{N}_0} denote the allocation after \eqn{t = 1,2, \ldots, T} draws
#' where \eqn{T} must be a multiple of \eqn{a_1 + a_2}. Note, that \eqn{N_T} is
#' the target allocation after \eqn{T} draws.
#'
#' First, the graph, i.e. the set of all possible treatment sequences is
#' generated. Let \eqn{V_t} and \eqn{E_t} denote the current set of vertices and
#' the current set of edges, respectively, for \eqn{t = 0, 1, 2, \ldots, T}.
#' \eqn{V_0} contains \eqn{n = (0, 0) \in \mathbb{N}_0 \times \mathbb{N}_0}
#' only. The following is processed for each \eqn{t = 0, 1, \ldots, T-1}, \eqn{n
#'  \in V_t} and \eqn{i = 1,2}. 1. Assign \eqn{n} to \eqn{m} and increase the
#' \eqn{i}-th position of \eqn{m} by one,
#' i.e. \eqn{m_i = m_i + 1} and skip the next steps when \eqn{m_i > N_{T,i}}.
#' 2. Calculate the imbalance \eqn{\Delta = |m_1 a_2 - m_2 a_1|}. 3. If
#' \eqn{\Delta \leq c \cdot \max\{a_1, a_2\}}, \eqn{m} is added to \eqn{V_{t+1}}
#' and \eqn{(n,m)} is added to \eqn{E_{t+1}} when not already present.
#'
#' Second, weights are assigned to the graph. That is a function \eqn{w: V
#' \rightarrow \mathbb{N}} is built whose domain \eqn{V} is the union of the
#' vertices \eqn{V_t}, \eqn{t =0,1,2, \ldots, T}. One is assigned to \eqn{w(n)}
#' for \eqn{n \in V_T}. Then for \eqn{t = 0, 1, 2, \ldots, T-1} and
#' \eqn{(n, m) \in E_{T-t}}, \eqn{w(n) = w(n) + w(m)} is successively
#' calculated.
#'
#' The randomization procedure is as follows. Let \eqn{Y} denote the current
#' treatment sequence. 1. For the current allocation distribution
#' \eqn{N_t \in V_t} the set \eqn{S=\{m \in V_{t+1}: (N_t,m) \in E_{t+1}\}} is
#' built. 2. Draw \eqn{N_{t+1} \in S} with probability distribution \eqn{(w(n)
#'  \,/\, \sum_{m \in S} w(m) : n \in S)}. 3. Attach \eqn{X = 1} to \eqn{Y}
#' when \eqn{N_{t+1,1} - N_{t,1}} equals one and \eqn{X = 2} otherwise.
#'
#' @family randomization procedures
#'
#' @include rand.R
#'
#' @references
#' Berger, V. W., Ivanova, A. & Knoll, M. D. (2003). Minimizing
#' predictability while retaining balance through the use of less restrictive
#' randomization procedures. \emph{Statistics in Medicine}, \strong{22}(19),
#' 3017-3028.
#' https://doi.org/10.1002/sim.1538
#'
#' Salama, I., Ivanova, A. & Qaqish, B. (2008). Efficient generation of
#' constrained block allocation sequences. \emph{Statistics in Medicine},
#' \strong{27}(9), 1421-1428.
#' https://doi.org/10.1002/sim.3014

R6mp <- R6::R6Class( #nolint: object_name_linter.
    "R6mp"
  , inherit = R6bsd
  , portable = FALSE
  , cloneable = FALSE
  , private = list(

        root = emptyenv()
      , upperlimits = integer(0L)

      , initgraph = function(N, K, ratio, mti, root) {

            ul <- mti * max(ratio)

            nodes <- list(root)
            names(nodes) <- paste(rep(0L, K), collapse = "-")
            M <- as.integer((N %/% sum(ratio)) * ratio)

            for (i in 1L:N) {

                tmp <- list()

                lapply(
                    nodes
                  , function(x) {

                        for (j in 1L:K) {

                            n <- x$n
                            n[j] <- n[j] + 1L
                            if (n[j] > M[j]) next

                            id <- paste(n, collapse = "-")
                            k <- paste(x$n, collapse = "-")

                            if (!is.null(tmp[[id]])) {

                                x$ahead[[id]] <- tmp[[id]]
                                tmp[[id]]$back[[k]] <<- x

                            } else {

                                imb <- abs(
                                    n[1L] * ratio[2L] - n[2L] * ratio[1L]
                                )

                                if (all(imb <= ul)) {

                                    tmp[[id]] <<- rlang::env(
                                        n = n
                                      , w = bit64::as.integer64(0L)
                                      , ahead = list()
                                      , back = list(x)
                                    )
                                    names(tmp[[id]]$back) <<- k

                                    x$ahead[[id]] <- tmp[[id]]

                                }  else {
                                    # max imbalanace exceeded
                                }
                            }
                        }
                    }
                )

                nodes <- tmp
            }

            lapply(
                nodes
              , function(x) {
                    x$w <- bit64::as.integer64(1L)
                }
            )

            for (i in N:1L) {

                tmp <- list()
                w <- bit64::integer64(0L)

                lapply(
                    nodes
                  , function(x) {
                        lapply(
                            names(x$back)
                          , function(j) {
                                x$back[[j]]$w <- x$back[[j]]$w + x$w
                                w[j] <<- x$back[[j]]$w
                                if (is.null(tmp[[j]])) {
                                    tmp[[j]] <<- x$back[[j]]
                                }
                            }
                        )
                    }
                )

                w <- w %/% gcd(w)

                lapply(
                    names(tmp)
                  , function(j) {
                        tmp[[j]]$w <- w[j]
                    }
                )

                nodes <- tmp

            }

            NULL

        }

      , method = function() {

            N <- private$N

            node <- private$root
            .seq <- integer(0L)
            .len <- 0L

            while (.len < N) {

                w <- sapply(
                    node$ahead
                  , function(x) x$w
                )

                n <- node$n

                node <- sample(
                    node$ahead, 1L
                  , replace = FALSE
                  , prob = w / sum(w)
                )[[1L]]

                .seq <- c(.seq, which(node$n - n == 1L))
                .len <- .len + 1L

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
        #' @param mti maximum tolerated imbalance in patient numbers during the
        #' trial
        #'
        #' @return A new \code{R6mp} object

        initialize = function(N, K, ratio, groups, mti) {

            super$initialize(N, K, ratio, groups, mti)

            if (private$N %% sum(private$ratio) != 0L) {
                rlang::abort("N is not a multiple of sum(ratio).")
            }

            private$design <- paste("MP(", mti, ")", sep = "")

            private$root <- rlang::env(
                n = rep(0L, K)
              , w = bit64::as.integer64(0L)
              , ahead = list()
              , back = list()
            )

            initgraph(N, K, ratio, mti, private$root)

        }

    )
)


#' @title
#' Maximal Procedure
#'
#' @description
#' Wrapper function for \code{R6mp$new}.
#'
#' @inheritParams overview
#' @param ratio numeric vector containing the allocation ratio factors
#'
#' @return
#' R6 object of class \code{R6mp}.
#'
#' @export

mp <- function(
    N
  , mti
  , ratio = rep(1L, 2L)
  , groups = LETTERS[1L:2L]
) {
    R6mp$new(N, 2L, ratio, groups, mti)
}
