# R6 Class R6rand --------------------------------------------------------------

#' @title
#' An abstract R6 Class for the representation of randomization methods
#'
#' @description
#' Randomization methods are represented by objects that inherit from class
#' \code{R6rand}. The representation can be used to generate randomization
#' sequences. In order to generate a representation of a randomization methods,
#' call one of the following functions.
#'
#' @section Supported randomization procedures:
#' \itemize{
#'   \item (randomized) Permuted Block Randomization
#'   (\code{\link{rpbd}})
#'   \item Big Stick Design
#'   (\code{\link{bsd}})
#'   \item Block Urn Design
#'   (\code{\link{bud}})
#'   \item Mass Weighted Urn Design
#'   (\code{\link{mwud}})
#'   \item Maximal Procedure
#'   (\code{\link{mp}})
#'   \item Biased Coin Design with Imbalance Tolerance
#'   (\code{\link{bcdwit}})
#'   \item Biased Coin Design
#'   (\code{\link{bcd}})
#'   \item Completely Randomized Design
#'   (\code{\link{crd}})
#' }
#'
#' @export

R6rand <- R6::R6Class( #nolint: object_name_linter.
    "R6rand"
  , portable = FALSE
  , cloneable = FALSE
  , private = list(

        N = integer(0L)
      , K = integer(0L)
      , ratio = numeric(0L)
      , groups = character(0L)
      , params = list()

      , design = character(0L)
      , method = function() {
        }

      , intMsg = function(i, x) {
            if (length(x) > 1L) {
                paste(
                    "All entries of"
                  , i
                  , "must be integers."
                )
            } else {
                paste(
                    i
                  , "must be an integer."
                )
            }
        }
      , lenMsg = function(i, x, b) {
            paste(
                "Length of "
              , i
              , " is "
              , length(x)
              , "."
              , " Should have length "
              , b
              , "."
              , sep = ""
            )
        }
      , boundMsg = function(i, x, b, strict = TRUE) {
            paste(
                if (length(x) > 1L) "All entries of "
              , i
              , " must be greater than "
              , if (!strict) "or equal " else NULL
              , b
              , "."
              , sep = ""
            )
        }
      , dupMsg = function() {
            "Duplicated group names selected, must be unique."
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
        #'
        #' @return A new \code{R6rand} object

        initialize = function(N, K, ratio, groups) {

            if (length(N) != 1L) {
                rlang::abort(lenMsg("N", N, 1L))
            } else if (as.integer(N) != N) {
                rlang::abort(intMsg("N", N))
            } else if (!(N > 1L)) {
                rlang::abort(boundMsg("N", N, 1L))
            } else {
                private$N <<- as.integer(N)
            }

            if (length(K) != 1L) {
                rlang::abort(lenMsg("K", K, 1L))
            } else if (as.integer(K) != K) {
                rlang::abort(intMsg("K", K))
            } else if (!(K > 1L)) {
                rlang::abort(boundMsg("K", K, 1L))
            } else {
                private$K <<- as.integer(K)
            }

            if (length(ratio) != K) {
                rlang::abort(lenMsg("ratio", ratio, K))
            } else {
                private$ratio <<- ratio
            }

            if (length(groups) != K) {
                rlang::abort(lenMsg("groups", groups, K))
            } else if (any(duplicated(groups))) {
                rlang::abort(dupMsg())
            } else {
                private$groups <<- groups
            }
        }

        #' @description
        #' Displays the randomization method settings.

      , show = function() {

            cat(
                "\n"
              , "randomize Object of class "
              , paste("\"", class(self)[1L], "\"", sep = "")
              , "\n\n"
              , "design = "
              , private$design
              , "\n"
              , sep = ""
            )

            lapply(
                names(private$params)
              , function(x) {
                    cat(x, "=", private$params[[x]], "\n")
                }
            )

            cat("N", "=", private$N, "\n")

            if (private$K != 2L) {
                cat("K", "=", private$K, "\n")
            }

            if (!all(private$ratio == rep(1L, private$K))) {
                cat("ratio", "=", private$ratio, "\n")
            }

            cat("groups", "=", private$groups, "\n")
            cat("\n")

        }

        #' @description
        #' Creates a new \code{R6seq} object.
        #'
        #' @param r the number of random sequences to be generated at random
        #'
        #' @return A new \code{R6seq} object

      , genSeq = function(r = 1L) {

            r <- max(as.integer(r), 1L)
            M <- t(sapply(
                seq_len(r)
             ,  function(x) private$method()
            ))

            R6seq$new(
                design = private$design
              , N = private$N
              , K = private$K
              , ratio = private$ratio
              , groups = private$groups
              , M = M
              , params = private$params
            )
        }

    )
)


# R6 Class R6seq ---------------------------------------------------------------

#' @title
#' An abstract R6 Class for the representation of randomization sequences
#'
#' @description
#' This set of classes provides functionality of storing randomization
#' sequences of different randomization methods along with the parameters
#' representing the design.
#'
#' @export

R6seq <- R6::R6Class( #nolint: object_name_linter.
    "R6seq"
  , portable = FALSE
  , cloneable = FALSE
  , private = list(

        design = character(0L)
      , N = integer(0L)
      , K = integer(0L)
      , ratio = numeric(0L)
      , groups = character(0L)
      , M = "matrix"
      , params = list()

    )
  , public = list(

        #' @description
        #' Creates a new instance of this R6 class.
        #'
        #' @param design specifies the used randomization method
        #' @param N the total sample size for the trial
        #' @param K number of treatment groups
        #' @param ratio numeric vector containing the allocation ratio factors
        #' @param groups character vector containing the labels for the
        #' different treatments
        #' @param M matrix containing randomization sequences in its rows
        #' @param params list of parameters characterizing the method
        #'
        #' @return A new \code{R6seq} object

        initialize = function(design, N, K, ratio, groups, M, params) {

            private$design <<- design
            private$N <<- as.integer(N)
            private$K <<- as.integer(K)
            private$ratio <<- ratio
            private$groups <<- groups
            private$M <<- M
            private$params <<- params

        }

        #' @description
        #' Displays the randomization sequences.

      , show = function() {

            seqs <- self$getRandList()
            N <- private$N

            rows <- nrow(seqs)
            rlim <- min(rows, 3L)
            cols <- if (length(N) == 1L) rep(N, rlim) else N[seq_len(rlim)]
            clim <- min(max(cols), 10L)

            seqs <- cbind(
                seqs[
                    seq_len(rlim)
                  , seq_len(clim)
                  , drop = FALSE
                ]
              , sapply(
                    cols
                  , function(x) if (x > 10L) "..." else ""
                )
            )

            cat(
                "\n"
              , "randomize Object of class "
              , paste("\"", class(self)[1L], "\"", sep = "")
              , "\n\n"
              , "design = "
              , private$design
              , "\n"
              , sep = ""
            )

            lapply(
                names(private$params)
              , function(x) {
                    cat(x, "=", private$params[[x]], "\n")
                }
            )

            cat(
                "N", "="
              , private$N[seq_len(min(5L, length(private$N)))]
              , if (length(private$N) > 5L) "..." else NULL
              , "\n"
            )

            if (private$K != 2L) {
                cat("K", "=", private$K, "\n")
            }

            if (!all(private$ratio == rep(1L, private$K))) {
                cat("ratio", "=", private$ratio, "\n")
            }

            cat("groups", "=", private$groups, "\n")

            cat(
                "\n"
              , if (rows < 4L) {
                    "The sequences M:"
                } else {
                    paste("The first 3 of", rows, "sequences of M:")
                }
              , "\n"
              , sep = ""
            )


            utils::write.table(
                format(seqs, justify = "left")
              , row.names = TRUE
              , col.names = FALSE
              , quote = FALSE
            )

            if (rows > 3L) cat("...", "\n")

        }

        #' @description
        #' Returns the randomization sequences coded in its groups.
        #'
        #' @return A matrix with all randomization sequences in its rows

      , getRandList = function() {

            seqs <- private$M
            seqs[is.na(seqs)] <- ""
            lapply(
                seq_along(private$groups)
              , function(i) {
                    seqs[private$M == i] <<- private$groups[i]
                }
            )
            seqs

        }
    )
)


#' @title
#' Print \code{R6rand} object
#'
#' @description
#' Overwrites the \code{print.R6} function for class \code{R6rand} instances
#'
#' @param x R6 object of class \code{R6rand}
#' @param ... further arguments passed to (currently not used)
#'
#' @export

print.R6rand <- function(x, ...) {
    x$show()
}


#' @title
#' Print \code{R6seq} object
#'
#' @description
#' Overwrites the \code{print.R6} function for class \code{R6seq} instances
#' \code{R6seq}.
#'
#' @param x R6 object of class \code{R6seq}
#' @param ... further arguments passed to (currently not used)
#'
#' @export

print.R6seq <- function(x, ...) {
    x$show()
}


lcm <- function(x) {
    if (length(x) <= 1L) {
        as.integer(x)
    } else {
        l <- lcm(x[-1L])
        as.integer((l * x[1L]) %/% gcd(c(l, x[1L])))
    }
}


gcd <- function(x) {
    if (length(x) <= 1L) {
        x
    } else if (length(x) == 2L) {
        if (x[2L] == 0L) {
            x[1L]
        } else {
            gcd(c(x[2L], x[1L] %% x[2L]))
        }
    } else {
        gcd(c(x[1L], gcd(x[-1L])))
    }
}
