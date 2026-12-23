# R6 Class R6rpbd --------------------------------------------------------------

#' @title
#' An R6 Class for the Randomized Permuted Block Design
#'
#' @description
#' Represents the randomization method Randomized Permuted Block Design.
#'
#' @details
#' First, the block sequence is randomly selected from the block lengths.
#' Afterwards, the patients are assigned according to the ratio and the block
#' length to the corresponding treatment groups. This procedure is repeated
#' until \eqn{N} patients are assigned.
#'
#' @family randomization procedures
#'
#' @include rand.R
#'
#' @references
#' Rosenberger, W. F. & Lachin, J. M. (2015). Randomization in Clinical Trials:
#' Theory and Practice. \emph{John Wiley & Sons}.

R6rpbd <- R6::R6Class( #nolint: object_name_linter.
    "R6rpbd"
  , inherit = R6rand
  , portable = FALSE
  , cloneable = FALSE
  , private = list(

        blockPerm = function(rb, ratio) {

            rb <- sort(rb)
            .freq <- lapply(
                rb
              , function(k) as.integer((k * ratio) %/% sum(ratio))
            )
            names(.freq) <- as.character(rb)
            l <- length(ratio) - 1L

            # binomial coefficients
            # i.e. mul(n, k1, k2, ...) = bin(n, k1) * bin(n-k1, k2) * ...
            # 3:4:2:3:5 -> list(c(3, 14), ...,  c(3, 5)
            # number of permutations
            # e.g. list(c(3, 14), c(4, 10), c(2, 8), c(3, 5))
            # becomes .len = c(680, 1001, 45, 56)

            m <- 0L
            .bin <- lapply(.freq, function(f) {
                s <- rev(cumsum(rev(f[-1L])))
                i <- 0L
                .len <- c()
                .tot <- 1L
                .ret <- lapply(f[-length(f)], function(n) {
                    i <<- i + 1L
                    a <- n + s[i]
                    b <- choose(a, s[i])
                    m <<- m + a * b
                    .len <<- c(.len, b)
                    .tot <<- .tot * b
                    c(n, s[i])
                })

                # memory > 504504000 = 4 bytes * 126126000
                # => only srs is possible for each block
                # 4500000000000000 is the sample bound

                if (m > 126126000L || .tot > 4500000000000000) {
                    attr(.ret, "srs") <- TRUE
                } else {
                    attr(.ret, "srs") <- FALSE
                }
                attr(.ret, "len") <- .len
                attr(.ret, "freq") <- f
                attr(.ret, "tot") <- .tot

                .ret
            })

            # return the permutations for each binomial coefficient

            list(
                "perm" = lapply(.bin, function(k) {
                    if (attr(k, "srs")) {
                        list()
                    } else {
                        i <- 0L
                        lapply(k, function(n) {
                            i <<- i + 1L
                            arrangements::permutations(
                                x       = if (i == l) c(i, i + 1L) else c(i, 0L)
                              , freq    = n[1L:2L]
                              , replace = FALSE
                            )
                        })
                    }
                })
              , "tot" = lapply(.bin, function(k) {
                    if (attr(k, "srs")) {
                        attr(k, "freq")
                    } else {
                        attr(k, "tot")
                    }
                })
              , "ways" = lapply(.bin, function(k) {
                    if (attr(k, "srs")) {
                        list()
                    } else {
                        .mul <- 1L
                        # for .len[1] return .len[2]*.len[3]* ...
                        # for .len[2] return .len[3]*.len[4]* ...
                        # e.g. c(2522520, 2520, 56, 1)
                        rev(sapply(rev(attr(k, "len")), function(l) {
                            n <- .mul
                            .mul <<- .mul * l
                            n
                        }))
                    }
                })
            )
        }

      , blockSeq = function(k, p) {

            k <- as.character(k)

            if (length(p$ways[[k]]) > 0L) {
                s <- sample(p$tot[[k]], 1L) - 1L

                i <- 0L
                .ret <- c()

                lapply(p$ways[[k]], function(w) {
                    l <- s
                    i <<- i + 1L
                    s <<- l %% w

                    .perm <- p$perm[[k]][[i]][1L + l %/% w, ]

                    if (i == 1L) {
                        .ret <<- .perm
                    } else {
                        .ret[which(.ret == 0L)] <<- .perm
                    }
                })
                .ret
            } else {
                sample(rep(seq_along(p$tot[[k]]), times = p$tot[[k]]))
            }
        }

      , method = function() {

            N <- private$N
            K <- private$K
            rb <- private$params[["rb"]]
            ratio <- private$ratio

            # get all permutations
            .perms <- private$blockPerm(rb, ratio)

            if (length(rb) == 1L) {
                .bc  <- rep(rb, N %/% rb + (N %% rb > 0L))
                .seq <- unlist(lapply(
                    .bc
                  , function(k) private$blockSeq(k, .perms)
                ))
                .len <- length(.seq)
            } else {
                .bc  <- numeric(0L)
                .seq <- numeric(0L)

                .len <- 0L

                repeat {
                    k <- sample(rb, 1L)
                    .len <- .len + k

                    .bc  <- c(.bc, k)
                    .seq <- c(.seq, private$blockSeq(k, .perms))

                    if (.len >= N) break
                }
            }
            list(bc = .bc, seq = .seq, len = .len)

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
        #' @param rb block lengths of the blocks that can be selected
        #' equiprobable at random
        #'
        #' @return A new \code{R6rpbd} object

        initialize = function(N, K, ratio, groups, rb) {

            super$initialize(N, K, ratio, groups)

            if (any(as.integer(rb) != rb)) {
                rlang::abort(intMsg("rb", rb))
            } else if (!all(rb > 0L)) {
                rlang::abort(boundMsg("rb", rb, 0L))
            } else {
                private$params <<- list(rb = as.integer(rb))
            }

            if (any(as.integer(ratio) != ratio)) {
                rlang::abort(intMsg("ratio", ratio))
            } else if (any(ratio < 1L)) {
                rlang::abort(boundMsg("ratio", ratio, 1L, FALSE))
            } else {
                private$ratio <<- as.integer(ratio)
            }

            if (any(rb %% sum(private$ratio) != 0L)) {
                rlang::abort(
                    "One of the block lengths is not a multiple of sum(ratio)."
                )
            }

            private$design <- paste(
                "RPBR("
              , paste(rb, collapse = ",")
              , ")"
              , sep = ""
            )

        }

        #' @description
        #' Creates a new \code{R6block} object.
        #'
        #' @param r the number of random sequences to be generated at random
        #'
        #' @return A new \code{R6block} object

      , genSeq = function(r = 1L) {

            r <- max(as.integer(r), 1L)
            l <- lapply(
                seq_len(r)
             ,  function(x) private$method()
            )

            n <- sapply(l, function(x) x[["len"]])

            M <- do.call(
                rbind
              , lapply(l, function(x) x[["seq"]][1L:max(n)])
            )

            R6block$new(
                design = private$design
              , N = n
              , K = private$K
              , ratio = private$ratio
              , groups = private$groups
              , M = M
              , params = private$params
              , B = lapply(l, function(x) x[["bc"]])
            )
        }
    )
)


# R6 Class R6block -------------------------------------------------------------

#' @title
#' An R6 Class for the representation of randomization and block sequences
#'
#' @description
#' This set of classes provides functionality of storing randomization
#' sequences of different randomization methods along with the parameters
#' representing the design and the corresponding block sequences.
#'
#' @export

R6block <- R6::R6Class( #nolint: object_name_linter.
    "R6block"
  , inherit = R6seq
  , portable = FALSE
  , cloneable = FALSE
  , private = list(
        B = list()
    )

  , public = list(

        #' @description
        #' Creates a new instance of this R6 class.
        #'
        #' @param design specifies the used randomization method
        #' @param N the total sample size for the trial
        #' @param K number of treatment groups
        #' @param ratio integer vector containing the allocation ratio factors
        #' @param groups character vector containing the labels for the
        #' different treatments
        #' @param M matrix containing randomization sequences in its rows
        #' @param params list of parameters characterizing the method
        #' @param B list of block sequences
        #'
        #' @return A new \code{R6seq} object

        initialize = function(design, N, K, ratio, groups, M, params, B) {

            super$initialize(design, N, K, ratio, groups, M, params)
            private$B <<- B

        }

        #' @description
        #' Displays the randomization sequences and the block sequences.

      , show = function() {

            super$show()

            seqs <- private$B
            rows <- length(seqs)
            rlim <- min(rows, 3L)
            seqs <- seqs[seq_len(rlim)]
            cols <- sapply(seqs, length)
            clim <- min(max(cols), 10L)

            seqs <- do.call(
                rbind
              , lapply(
                    seq_len(rlim)
                  , function(i) {
                        x <- as.character(seqs[[i]])
                        length(x) <- clim
                        if (cols[i] > 10L) {
                            c(x, "...")
                        } else {
                            x[is.na(x)] <- ""
                            c(x, "")
                        }
                    }
                )
            )

            cat(
                "\n"
              , if (rows < 4L) {
                    "The block sequences B:"
                } else {
                    paste("The first 3 of", rows, "block sequences of B:")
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

            if (rows > 3L) cat("...")


            cat("\n\n")

        }

        #' @description
        #' Returns the block sequences.
        #'
        #' @return A list with all block sequences

      , getBlocks = function() {

            private$B

        }

    )
)


#' @title
#' Randomized Permuted Block Design
#'
#' @description
#' Wrapper function for \code{R6rpbd$new}.
#'
#' @inheritParams overview
#' @param ratio integer vector containing the allocation ratio factors
#'
#' @return
#' R6 object of class \code{R6rpbd}.
#'
#' @export

rpbd <- function(
    N
  , rb
  , K = 2L
  , ratio = rep(1L, K)
  , groups = LETTERS[1L:K]
) {
    R6rpbd$new(N, K, ratio, groups, rb)
}
