testthat::test_that(
    "RPBD sequence object"
  , {
        set.seed(-1L)
        s <- rpbd(N = 4L, rb = 4L)$genSeq()
        p <- s$.__enclos_env__$private

        testthat::expect_equal(
            list(p$design, p$N, p$K, p$ratio, p$groups, p$params$rb, p$B[[1L]], as.vector(p$M), as.vector(s$getRandList()))
          , list("RPBR(4)", 4L, 2L, c(1L, 1L), c("A", "B"), 4L, 4L, c(2L, 2L, 1L, 1L), c("B", "B", "A", "A"))
        )
    }
)

testthat::test_that(
    "RPBD blocks sequence"
  , {
        testthat::expect_equal(
            rpbd(N = 4L, rb = 4L)$genSeq()$getBlocks()
          , list(4L)
        )
    }
)

testthat::test_that(
    "BSD sequence object"
  , {
        set.seed(-1L)
        s <- bsd(N = 4L, mti = 1L)$genSeq()
        p <- s$.__enclos_env__$private

        testthat::expect_equal(
            list(p$design, p$N, p$K, p$ratio, p$groups, p$params$mti, as.vector(p$M), as.vector(s$getRandList()))
          , list("BSD(1)", 4L, 2L, c(1L, 1L), c("A", "B"), 1L, c(2L, 1L, 2L, 1L), c("B", "A", "B", "A"))
        )
    }
)

testthat::test_that(
    "BUD sequence object"
  , {
        set.seed(-1L)
        s <- bud(N = 4L, lambda = 2L)$genSeq()
        p <- s$.__enclos_env__$private

        testthat::expect_equal(
            list(p$design, p$N, p$K, p$ratio, p$groups, p$params$lambda, as.vector(p$M), as.vector(s$getRandList()))
          , list("BUD(2)", 4L, 2L, c(1L, 1L), c("A", "B"), 2L, c(2L, 1L, 1L, 2L), c("B", "A", "A", "B"))
        )
    }
)

testthat::test_that(
    "MWUD sequence object"
  , {
        set.seed(-1L)
        s <- mwud(N = 4L, alpha = 2L)$genSeq()
        p <- s$.__enclos_env__$private

        testthat::expect_equal(
            list(p$design, p$N, p$K, p$ratio, p$groups, p$params$alpha, as.vector(p$M), as.vector(s$getRandList()))
          , list("MWUD(2)", 4L, 2L, c(1L, 1L), c("A", "B"), 2L, c(2L, 1L, 1L, 2L), c("B", "A", "A", "B"))
        )
    }
)

testthat::test_that(
    "MP sequence object"
  , {
        set.seed(-1L)
        s <- mp(N = 4L, mti = 2L)$genSeq()
        p <- s$.__enclos_env__$private

        testthat::expect_equal(
            list(p$design, p$N, p$K, p$ratio, p$groups, p$params$mti, as.vector(p$M), as.vector(s$getRandList()))
          , list("MP(2)", 4L, 2L, c(1L, 1L), c("A", "B"), 2L, c(2L, 1L, 1L, 2L), c("B", "A", "A", "B"))
        )
    }
)

testthat::test_that(
    "BCDWIT sequence object"
  , {
        set.seed(-1L)
        s <- bcdwit(N = 4L, mti = 1L, p = 0.75)$genSeq()
        p <- s$.__enclos_env__$private

        testthat::expect_equal(
            list(p$design, p$N, p$K, p$ratio, p$groups, p$params$mti, p$params$p, as.vector(p$M), as.vector(s$getRandList()))
          , list("BCDWIT(1,0.75)", 4L, 2L, c(1L, 1L), c("A", "B"), 1L, 0.75, c(2L, 1L, 1L, 2L), c("B", "A", "A", "B"))
        )
    }
)

testthat::test_that(
    "BCD sequence object"
  , {
        set.seed(-1L)
        s <- bcd(N = 4L, p = 0.75)$genSeq()
        p <- s$.__enclos_env__$private

        testthat::expect_equal(
            list(p$design, p$N, p$K, p$ratio, p$groups, p$params$p, as.vector(p$M), as.vector(s$getRandList()))
          , list("BCD(0.75)", 4L, 2L, c(1L, 1L), c("A", "B"), 0.75, c(2L, 1L, 1L, 2L), c("B", "A", "A", "B"))
        )
    }
)

testthat::test_that(
    "CRD sequence object"
  , {
        set.seed(-1L)
        s <- crd(N = 4L)$genSeq()
        p <- s$.__enclos_env__$private

        testthat::expect_equal(
            list(p$design, p$N, p$K, p$ratio, p$groups, as.vector(p$M), as.vector(s$getRandList()))
          , list("CRD", 4L, 2L, c(1L, 1L), c("A", "B"), c(2L, 2L, 1L, 2L), c("B", "B", "A", "B"))
        )
    }
)

testthat::test_that(
    "RPBD N: > 1"
  , {
        testthat::expect_error(
            rpbd(N = 0L)
          , "N must be greater than 1\\."
        )
    }
)

testthat::test_that(
    "RPBD N: length 1"
  , {
        testthat::expect_error(
            rpbd(N = c(10L, 10L))
          , "Length of N is 2\\. Should have length 1\\."
        )
    }
)

testthat::test_that(
    "RPBD N: integer"
  , {
        testthat::expect_error(
            rpbd(N = pi)
          , "N must be an integer\\."
        )
    }
)

testthat::test_that(
    "MP N: integers * sum(ratio)"
  , {
        testthat::expect_error(
            mp(N = 3L, mti = 2L)
          , "N is not a multiple of sum\\(ratio\\)\\."
        )
    }
)

testthat::test_that(
    "BUD K: length 1"
  , {
        testthat::expect_error(
            bud(N = 10L, K = c(0L, 0L))
          , "Length of K is 2\\. Should have length 1\\."
        )
    }
)

testthat::test_that(
    "BUD K: > 1"
  , {
        testthat::expect_error(
            bud(N = 10L, K = 0L)
          , "K must be greater than 1\\."
        )
    }
)

testthat::test_that(
    "BUD K: integer"
  , {
        testthat::expect_error(
            bud(N = 10L, K = pi)
          , "K must be an integer\\."
        )
    }
)

testthat::test_that(
    "MP groups: length 2"
  , {
        testthat::expect_error(
            mp(N = 10L, groups = "A")
          , "Length of groups is 1\\. Should have length 2\\."
        )
    }
)

testthat::test_that(
    "MP groups: unqiue"
  , {
        testthat::expect_error(
            mp(N = 10L, groups = c("A", "A"))
          , "Duplicated group names selected, must be unique\\."
        )
    }
)

testthat::test_that(
    "MP ratio: length 2"
  , {
        testthat::expect_error(
            mp(N = 10L, ratio = 1L)
          , "Length of ratio is 1\\. Should have length 2\\."
        )
    }
)

testthat::test_that(
    "RPBD ratio: > 1"
  , {
        testthat::expect_error(
            rpbd(N = 10L, rb = 4L, ratio = c(0L, 1L))
          , "All entries of ratio must be greater than or equal 1\\."
        )
    }
)

testthat::test_that(
    "MWUD ratio: > 0"
  , {
        testthat::expect_error(
            mwud(N = 10L, alpha = 2L, ratio = c(0L, 1L))
          , "All entries of ratio must be greater than 0\\."
        )
    }
)

testthat::test_that(
    "CRD ratio: > 0"
  , {
        testthat::expect_error(
            crd(N = 10L, ratio = c(0L, 1L))
          , "All entries of ratio must be greater than 0\\."
        )
    }
)

testthat::test_that(
    "BUD ratio: coprime"
  , {
        testthat::expect_error(
            bud(N = 10L, ratio = c(2L, 4L))
          , "The greatest common divisor of ratio is 2\\. Must be one\\."
        )
    }
)

testthat::test_that(
    "BUD ratio: integers"
  , {
        testthat::expect_error(
            bud(N = 10L, ratio = c(pi, 1))
          , "All entries of ratio must be integers\\."
        )
    }
)

testthat::test_that(
    "RPBD rb: > 0"
  , {
        testthat::expect_error(
            rpbd(N = 10L, rb = c(0L, 1L))
          , "All entries of rb must be greater than 0\\."
        )
    }
)

testthat::test_that(
    "RPBD rb: integers"
  , {
        testthat::expect_error(
            rpbd(N = 10L, rb = c(pi, 1))
          , "All entries of rb must be integers\\."
        )
    }
)

testthat::test_that(
    "RPBD rb: integers * sum(ratio)"
  , {
        testthat::expect_error(
            rpbd(N = 10L, rb = c(3L, 4L))
          , "One of the block lengths is not a multiple of sum\\(ratio\\)\\."
        )
    }
)

testthat::test_that(
    "BUD lambda: length 1"
  , {
        testthat::expect_error(
            bud(N = 10L, lambda = c(1L, 2L))
          , "Length of lambda is 2\\. Should have length 1\\."
        )
    }
)

testthat::test_that(
    "BUD lambda: integer"
  , {
        testthat::expect_error(
            bud(N = 10L, lambda = pi)
          , "lambda must be an integer\\."
        )
    }
)

testthat::test_that(
    "BUD lambda: > 0"
  , {
        testthat::expect_error(
            bud(N = 10L, lambda = 0L)
          , "lambda must be greater than 0\\."
        )
    }
)

testthat::test_that(
    "BSD mti: length 1"
  , {
        testthat::expect_error(
            bsd(N = 10L, mti = c(1L, 2L))
          , "Length of mti is 2\\. Should have length 1\\."
        )
    }
)

testthat::test_that(
    "BSD mti: > 0"
  , {
        testthat::expect_error(
            bsd(N = 10L, mti = 0L)
          , "mti must be greater than 0\\."
        )
    }
)

testthat::test_that(
    "BSD mti: integer"
  , {
        testthat::expect_error(
            bsd(N = 10L, mti = pi)
          , "mti must be an integer\\."
        )
    }
)

testthat::test_that(
    "MWUD alpha: length 1"
  , {
        testthat::expect_error(
            mwud(N = 10L, alpha = c(1L, 2L))
          , "Length of alpha is 2\\. Should have length 1\\."
        )
    }
)

testthat::test_that(
    "MWUD alpha: >= 1"
  , {
        testthat::expect_error(
            mwud(N = 10L, alpha = 0L)
          , "alpha must be greater than or equal 1\\."
        )
    }
)

testthat::test_that(
    "BCD p: length 1"
  , {
        testthat::expect_error(
            bcd(N = 10L, p = c(0.6, 0.9))
          , "Length of p is 2\\. Should have length 1\\."
        )
    }
)

testthat::test_that(
    "BCD p: in ]0.50,1.00]"
  , {
        testthat::expect_error(
            bcd(N = 10L, p = 0.5)
          , "p must be in \\]0.50,1.00\\[\\."
        )
    }
)

testthat::test_that(
    "BCDWIT p: in ]0.50,1.00]"
  , {
        testthat::expect_error(
            bcdwit(N = 10L, mti = 2L, p = 0.5)
          , "p must be in \\]0.50,1.00\\[\\."
        )
    }
)
