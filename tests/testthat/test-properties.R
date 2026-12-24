# # # # # # # # # # # # # # # # # # # # # #
# Check Randomization Properties          #
# # # # # # # # # # # # # # # # # # # # # #

testthat::test_that(
    "Correct Length"
  , {

        nMax <- 150
        blockNr <- 4
        blockMax <- 25
        N <- 150
        N_mp <- 48

        for (i in 1:length(nMax)) {

            mti <- sample(N / 2, 1)
            mti_MP <- sample(2:4, 1)
            lambda <- 3
            alpha <- 3
            p <- 0.67

            # # # # # # # # # # # # # # # # # # #
            # Test for K = 2, equal allocation

            blocks <- sample(seq(2, blockMax, 2), blockNr)

            # PBR
            pbrSeq <- rpbd(N = N, rb = blocks[1])
            testthat::expect_gte(
                ncol(pbrSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # RPBR
            rpbrSeq <- rpbd(rb = blocks, N = N)
            testthat::expect_gte(
                ncol(rpbrSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # BSD
            bsdSeq <- bsd(N = N, mti = mti)
            testthat::expect_equal(
                ncol(bsdSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # BUD
            budSeq <- bud(N = N, lambda = lambda, K = 2)
            testthat::expect_equal(
                ncol(budSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # MWUD
            mwudSeq <- mwud(N = N, alpha = alpha, K = 2)
            testthat::expect_equal(
                ncol(mwudSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # MP - choose smaller sample size due to computational constraints
            mpSeq <- mp(N = N_mp, mti = mti_MP)
            testthat::expect_equal(
                ncol(mpSeq$genSeq(r = 1L)$getRandList())
              , N_mp
            )

            # BCDWIT
            bcdwitSeq <- bcdwit(N = N, mti = mti, p = p)
            testthat::expect_equal(
                ncol(bcdwitSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # CRD
            crdSeq <- crd(N = N)
            testthat::expect_equal(
                ncol(crdSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # BCD
            bcdSeq <- bcd(N = N, p = p)
            testthat::expect_equal(
                ncol(bcdSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # # # # # # # # # # # # # # # # # # #
            # Test for K = 3, equal allocation

            blocks <- sample(seq(3, blockMax, 3), blockNr)

            # PBR
            pbrSeq <- rpbd(N = N, rb = blocks[1], K = 3)
            testthat::expect_gte(
                ncol(pbrSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # RPBR
            rpbrSeq <- rpbd(rb = blocks, N = N, K = 3)
            testthat::expect_gte(
                ncol(rpbrSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # BUD
            budSeq <- bud(N = N, lambda = lambda, K = 3)
            testthat::expect_equal(
                ncol(budSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # MWUD
            mwudSeq <- mwud(N = N, alpha = alpha, K = 3)
            testthat::expect_equal(
                ncol(mwudSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # CRD
            crdSeq <- crd(N = N, K = 3)
            testthat::expect_equal(
                ncol(crdSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # # # # # # # # # # # # # # # # # # #
            # Test for K = 2 and unequal ratio

            blocks <- sample(seq(3, blockMax, 3), blockNr) # Sample blocks

            ratio <- c(2, 1)

            # PBR
            pbrSeq <- rpbd(N = N, rb = blocks[1], K = 2, ratio = ratio)
            testthat::expect_gte(
                ncol(pbrSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # RPBR
            rpbrSeq <- rpbd(rb = blocks, N = N, K = 2, ratio = ratio)
            testthat::expect_gte(
                ncol(rpbrSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # BUD
            budSeq <- bud(N = N, lambda = lambda, K = 2, ratio = ratio)
            testthat::expect_equal(
                ncol(budSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # MWUD
            mwudSeq <- mwud(N = N, alpha = alpha, K = 2, ratio = ratio)
            testthat::expect_equal(
                ncol(mwudSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # MP - choose smaller sample size due to computational constraints
            mpSeq <- mp(N = N_mp, mti = mti_MP, ratio = ratio)
            testthat::expect_equal(
                ncol(mpSeq$genSeq(r = 1L)$getRandList())
              , N_mp
            )

            # CRD
            crdSeq <- crd(N = N, K = 2, ratio = ratio)
            testthat::expect_equal(
                ncol(crdSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # # # # # # # # # # # # # # # # # # #
            # Test for K = 3 and unequal ratio

            blocks <- sample(seq(4, blockMax, 4), blockNr) # Sample blocks

            ratio <- c(2, 1, 1)

            # PBR
            pbrSeq <- rpbd(N = N, rb = blocks[1], K = 3, ratio = ratio)
            testthat::expect_gte(
                ncol(pbrSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # RPBR
            rpbrSeq <- rpbd(rb = blocks, N = N, K = 3, ratio = ratio)
            testthat::expect_gte(
                ncol(rpbrSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # BUD
            budSeq <- bud(N = N, lambda = lambda, K = 3, ratio = ratio)
            testthat::expect_equal(
                ncol(budSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # MWUD
            mwudSeq <- mwud(N = N, alpha = alpha, K = 3, ratio = ratio)
            testthat::expect_equal(
                ncol(mwudSeq$genSeq(r = 1L)$getRandList())
              , N
            )

            # CRD
            crdSeq <- crd(N = N, K = 3, ratio = ratio)
            testthat::expect_equal(
                ncol(crdSeq$genSeq(r = 1L)$getRandList())
              , N
            )
        }
    }
)


testthat::test_that(
    "RPBD: Balance within blocks, K = 2"
  , {

        blockNr <- 4
        blockMax <- 25
        N <- 150

        # # # # # # # # #
        # WITHOUT RATIO (i.e. ratio of 1:1)
        # # # # # # # # #

        blocks <- sample(seq(2, blockMax, 2), blockNr)

        # # # # # # # # # # # # # # # # # # # # # # # # # # #
        # Permuted Block Randomization WITHOUT ratio, K = 2

        pbrSeq <- rpbd(N = N, rb = blocks[1])$genSeq()
        nrBlocks <- length(pbrSeq$getBlocks()[[1]])

        j <- 1
        for (i in 1:nrBlocks) {
            iBlockLength <- pbrSeq$getBlocks()[[1]][i]
            M <- pbrSeq$.__enclos_env__$private$M
            testthat::expect_equal(
                sum(M[j:(j + iBlockLength - 1)])
              , 1.5 * iBlockLength
            )
            j <- j + iBlockLength
        }

        # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
        # Randomized Permuted Block Randomization WITHOUT ratio, K = 2

        rpbrSeq <- rpbd(N = N, rb = blocks)$genSeq()
        nrBlocks <- length(rpbrSeq$getBlocks()[[1]])

        j <- 1
        for (i in 1:nrBlocks) {
            iBlockLength <- rpbrSeq$getBlocks()[[1]][i]
            M <- rpbrSeq$.__enclos_env__$private$M
            testthat::expect_equal(
                sum(M[j:(j + iBlockLength - 1)])
              , 1.5 * iBlockLength
            )
            j <- j + iBlockLength
        }

        # # # # # # # # #
        # WITH RATIO
        # # # # # # # # #

        possibleRatios <- list(c(1, 3), c(2, 4), c(5, 3))
        ratio <- unlist(sample(possibleRatios, 1))

        allBlocks <- unlist(lapply(1:8, function(x) {
            sum(ratio) * x
        }))
        blocks <- sample(allBlocks, blockNr)

        # # # # # # # # # # # # # # # # # # # # # # # # #
        # Permuted Block Randomization WITH ratio, K = 2

        # Test for ratio = c(1,3), c(2,4), c(3,5)

        pbrSeq <- rpbd(N = N, rb = blocks[1], ratio = ratio)$genSeq()
        nrBlocks <- length(pbrSeq$getBlocks()[[1]])

        j <- 1
        for (i in 1:nrBlocks) {
            iBlockLength <- pbrSeq$getBlocks()[[1]][i]
            factor <- iBlockLength / sum(ratio)
            expectedSum <- ratio[1] * factor + ratio[2] * factor * 2
            M <- pbrSeq$.__enclos_env__$private$M
            testthat::expect_equal(
                sum(M[j:(j + iBlockLength - 1)])
              , expectedSum
            )
            j <- j + iBlockLength
        }

        # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
        # Randomized Permuted Block Randomization WITH ratio, K = 2

        rpbrSeq <- rpbd(N = N, rb = blocks, ratio = ratio)$genSeq()
        nrBlocks <- length(rpbrSeq$getBlocks()[[1]])

        j <- 1
        for (i in 1:nrBlocks) {
            iBlockLength <- rpbrSeq$getBlocks()[[1]][i]
            factor <- iBlockLength / sum(ratio)
            expectedSum <- ratio[1] * factor + ratio[2] * factor * 2
            M <- rpbrSeq$.__enclos_env__$private$M
            testthat::expect_equal(
                sum(M[j:(j + iBlockLength - 1)])
              , expectedSum
            )
            j <- j + iBlockLength
        }
    }
)


testthat::test_that(
    "RPBD: Balance within blocks, K = 3"
 , {

        N <- 150
        blockNr <- 4
        blockMax <- 25

        # # # # # # # # #
        # WITHOUT RATIO (i.e. ratio of 1:1:1)
        # # # # # # # # #

        blocks <- sample(seq(3, blockMax, 3), blockNr)

        # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
        # Permuted Block Randomization WITHOUT ratio, K = 3

        pbrSeq <- rpbd(N = N, rb = blocks[1], K = 3)$genSeq()
        nrBlocks <- length(pbrSeq$getBlocks()[[1]])

        j <- 1
        for (i in 1:nrBlocks) {
            iBlockLength <- pbrSeq$getBlocks()[[1]][i]
            M <- pbrSeq$.__enclos_env__$private$M
            # Note: test for == 3 is not necessary,
            # since it follows from the other tests
            testthat::expect_equal(
                sum(M[j:(j + iBlockLength - 1)] == 1)
              , iBlockLength / 3
            )
            testthat::expect_equal(
                sum(M[j:(j + iBlockLength - 1)] == 2) * 2
              , iBlockLength / 3 * 2
            )
            j <- j + iBlockLength
        }

        # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
        # Randomized Permuted Block Randomization WITHOUT ratio, K = 3

        rpbrSeq <- rpbd(N = N, rb = blocks, K = 3)$genSeq()
        nrBlocks <- length(rpbrSeq$getBlocks()[[1]])

        j <- 1
        for (i in 1:nrBlocks) {
            iBlockLength <- rpbrSeq$getBlocks()[[1]][i]
            M <- rpbrSeq$.__enclos_env__$private$M
            testthat::expect_equal(
                sum(M[j:(j + iBlockLength - 1)] == 1)
              , iBlockLength / 3
            )
            testthat::expect_equal(
                sum(M[j:(j + iBlockLength - 1)] == 2) * 2
              , iBlockLength / 3 * 2
            )
            j <- j + iBlockLength
        }

        # # # # # # # # #
        # WITH RATIO
        # # # # # # # # #

        possibleRatios <- list(c(1, 2, 3), c(5, 3, 1), c(7, 1, 4))
        ratio <- unlist(sample(possibleRatios, 1))

        allBlocks <- unlist(lapply(1:6, function(x) {
            sum(ratio) * x
        }))
        blocks <- sample(allBlocks, blockNr)

        # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
        # Permuted Block Randomization WITH ratio, K = 3

        pbrSeq <- rpbd(N = N, rb = blocks[1], K = 3, ratio = ratio)$genSeq()
        nrBlocks <- length(pbrSeq$getBlocks()[[1]])

        j <- 1
        for (i in 1:nrBlocks) {
            iBlockLength <- pbrSeq$getBlocks()[[1]][i]
            M <- pbrSeq$.__enclos_env__$private$M
            factor <- iBlockLength / sum(ratio)
            testthat::expect_equal(
                sum(M[j:(j + iBlockLength - 1)] == 1)
              , ratio[1] * factor
            )
            testthat::expect_equal(
                sum(M[j:(j + iBlockLength - 1)] == 2) * 2
              , ratio[2] * factor * 2
            )
            j <- j + iBlockLength
        }

        # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
        # Randomized Permuted Block Randomization WITH ratio, K = 3

        rpbrSeq <- rpbd(N = N, rb = blocks, K = 3, ratio = ratio)$genSeq()
        nrBlocks <- length(rpbrSeq$getBlocks()[[1]])

        j <- 1
        for (i in 1:nrBlocks) {
            iBlockLength <- rpbrSeq$getBlocks()[[1]][i]
            M <- rpbrSeq$.__enclos_env__$private$M
            factor <- iBlockLength / sum(ratio)
            testthat::expect_equal(
                sum(M[j:(j + iBlockLength - 1)] == 1)
              , ratio[1] * factor
            )
            testthat::expect_equal(
                sum(M[j:(j + iBlockLength - 1)] == 2) * 2
              , ratio[2] * factor * 2
            )
            j <- j + iBlockLength
        }
    }
)


testthat::test_that(
    "RPBD: possible block permutations appear with (approx.) equal probability"
  , {

        # # # # # # # # # # # # # # # # # # #
        # Assess PBD with 1:1 allocation

        rb <- c(4, 6) # investigate block lengths of 4, 6
        N <- rb # Just investigate one block
        permutations <- choose(rb, rb / 2) # calculate number of permutations
        K <- 2 # set number of treatment groups
        ratio <- c(1, 1) # set allocation ratio
        groups <- c("A", "B") # set group names
        r <- 20000 # set number of simulations
        tolerance <- 0.01 # set tolerance

        # expected result is probability for a given block is constantly
        # 1/#Permutations
        expectedResults <- lapply(permutations, function(x) rep(1 / x, x))

        list <- NULL # create empty list

        for (i in 1:2) {
            # create tables with chosen permutations that give proportion
            # of how often this block was picked
            list[[i]] <- table(apply(
                rpbd(rb[i], N[i], K, ratio, groups)$genSeq(r)$getRandList()
              , MARGIN = 1
              , function(row) {
                    paste(row, collapse = "")
                }
            )) / r

            # check if all possible permutations were picked at least once
            testthat::expect_equal(length(list[[i]]), permutations[i])

            # check whether maximal deviation from expected probability of
            # selecting a block is smaller than tolerance
            testthat::expect_true(
                max(
                    abs(
                        as.numeric(list[[i]]) - expectedResults[[i]]
                    )
                )
                < tolerance
            )
        }


        # # # # # # # # # # # # # # # # # # #
        # Assess PBD with 2:1 and 3:1 allocation

        rb <- c(6, 8) # investigate block lengths of 6, 8
        N <- rb # Just investigate one block
         # calculate number of permutations
        permutations <- c(choose(rb[1], rb[1] / 3), choose(rb[2], rb[2] / 4))
        K <- 2 # set number of treatment groups
        ratio <- list(c(2, 1), c(3, 1)) # set allocation ratios
        groups <- c("A", "B") # set group names
        r <- 20000 # set number of simulated lists
        tolerance <- 0.01 # set tolerance

        # expected result is probability for a given block is constantly
        # 1/#Permutations
        expectedResults <- lapply(permutations, function(x) rep(1 / x, x))

        list <- NULL # create empty list

        # create tables with chosen permutations that give proportion
        # of how often this block was picked
        for (i in 1:2) {
            list[[i]] <- table(apply(
                rpbd(rb[i], N[i], K, ratio[[i]], groups)$genSeq(r)$getRandList()
              , MARGIN = 1
              , function(row) {
                    paste(row, collapse = "")
                }
            )) / r

            # check if all possible permutations were picked at least once
            testthat::expect_equal(length(list[[i]]), permutations[i])

            # check whether maximal deviation from expected probability
            # of selecting a block is smaller than tolerance
            testthat::expect_true(
                max(
                    abs(
                        as.numeric(list[[i]]) - expectedResults[[i]]
                    )
                ) < tolerance
            )
        }
    }
)


testthat::test_that(
    "RPBD: block lengths appear with (approx.) equal probability"
  , {

        # # # # # # # # # # # # # # # # # # #
        # Assess RPBD with 1:1 allocation

        # pick three block lengths at random
        rb <- sample(seq(2, 8, 2), 3, repl = FALSE)
        N <- 10000 #  Investigate one long list
        K <- 2 # set number of groups
        ratio <- c(1, 1) # set allocation ratio
        groups <- c("A", "B") # set group names
        r <- 1 # only investigate one list
        tolerance <- 0.04 # set tolerance
        expectedResults <- rep(1 / 3, 3)


        # create vector with the sampled block lengths
        blocks <- unlist(
            rpbd(
                N = N,
                rb = rb,
                K = K,
                ratio = ratio,
                groups = c("A", "B")
            )$genSeq(
                r = 1
            )$getBlocks()
        )

        # check whether block lengths were sampled with equal probability

        testthat::expect_true(
            all(
                abs(
                    as.numeric(table(blocks) / length(blocks)) - expectedResults
                ) < 0.03
            )
        )
    }
)


testthat::test_that(
    "check allocation ratio preserving property"
  , {

        # # # # # # # # # # # # # # # # # # #
        # Assess RPBD with 2:1 allocation

        # pick three block lengths at random
        rb <- sample(seq(3, 12, 3), 3, repl = FALSE)
        N <- 10 #  Investigate ARP property for 10 patients
        K <- 2 # set number of groups
        ratio <- c(2, 1) # set allocation ratio
        groups <- c("A", "B") # set group names
        r <- 10000 # set number of simulated lists
        tolerance <- 0.015 # set tolerance
        expectedResults <- rep(1 / 3, N)

        # create vector with allocation probabilities for treatment B
        allocationProbabilityB <-
        apply(
            rpbd(
                N = N,
                rb = rb,
                K = K,
                ratio = ratio,
                groups = groups
            )$genSeq(
                r = r
            )$getRandList()[, 1:N]
          , MARGIN = 2
          , FUN = function(x) {
                sum(x == "B") / length(x)
            }
        )
        # check whether maximal deviation from unconditional allocation
        # probability is below tolerance
        testthat::expect_true(
            max(
                abs(
                    allocationProbabilityB - expectedResults
                )
            ) < tolerance
        )


        # # # # # # # # # # # # # # # # # # #
        # Assess PBD with 3:1 allocation

        # pick one block lengths at random
        rb <- sample(seq(4, 12, 4), 1, repl = FALSE)
        N <- 12 #  Investigate ARP property for 12 patients
        K <- 2 # set number of groups
        ratio <- c(3, 1) # set allocation ratio
        groups <- c("A", "B") # set group names
        r <- 10000 # set number of simulated lists
        tolerance <- 0.015 # set tolerance
        expectedResults <- rep(1 / 4, N)


        # create vector with allocation probabilities for treatment B
        allocationProbabilityB <- apply(
            rpbd(
                N = N,
                rb = rb,
                K = K,
                ratio = ratio,
                groups = groups
            )$genSeq(
                r = r
            )$getRandList()[, 1:N]
          , MARGIN = 2
          , FUN = function(x) {
                sum(x == "B") / length(x)
            }
        )
        # check whether maximal deviation from unconditional allocation
        # probability is below tolerance
        testthat::expect_true(
            max(
                abs(
                    allocationProbabilityB - expectedResults
                )
            ) < tolerance
        )


        # # # # # # # # # # # # # # # # # # #
        # Assess Big Stick Design

        N <- 10 #  Investigate ARP property for 10 patients
        groups <- c("A", "B") # set group names
        r <- 10000 # set number of simulated lists
        mti <- sample(2:5, 1)
        tolerance <- 0.015 # set tolerance
        expectedResults <- rep(1 / 2, N)

        # create vector with allocation probabilities for treatment B
        allocationProbabilityB <- apply(
            bsd(
                N = N,
                mti = mti,
                groups = groups
            )$genSeq(
                r = r
            )$getRandList()
          , MARGIN = 2
          , FUN = function(x) {
                sum(x == "B") / length(x)
            }
        )
        # check whether maximal deviation from unconditional allocation
        # probability is below tolerance
        testthat::expect_true(
            max(
                abs(
                    allocationProbabilityB - expectedResults
                )
            ) < tolerance
        )


        # # # # # # # # # # # # # # # # # # #
        # Assess BUD with 3:1 allocation

        lambda <- sample(1:3, 1) # pick one lambda at random
        N <- 12 #  Investigate ARP property for 12 patients
        K <- 2 # set number of groups
        ratio <- c(3, 1) # set allocation ratio
        groups <- c("A", "B") # set group names
        r <- 50000 # set number of simulated lists
        tolerance <- 0.03 # set tolerance
        expectedResults <- rep(1 / 4, N)

        # create vector with allocation probabilities for treatment B
        allocationProbabilityB <- apply(
            bud(
                N = N,
                lambda = lambda,
                K = K,
                ratio = ratio,
                groups = groups
            )$genSeq(
                r = r
            )$getRandList()
          , MARGIN = 2
          , FUN = function(x) {
                sum(x == "B") / length(x)
            }
        )
        # check whether maximal deviation from unconditional allocation
        # probability is below tolerance
        testthat::expect_true(
            max(
                abs(
                    allocationProbabilityB - expectedResults
                )
            ) < tolerance
        )


        # # # # # # # # # # # # # # # # # # #
        # Assess MWUD with 3:1 allocation
        # note that ARP property is only maintained if alpha >=3

        alpha <- sample(3:5, 1) # pick one alpha at random
        N <- 12 #  Investigate ARP property for 12 patients
        K <- 2 # set number of groups
        ratio <- c(3, 1) # set allocation ratio
        groups <- c("A", "B") # set group names
        r <- 10000 # set number of simulated lists
        tolerance <- 0.015 # set tolerance
        expectedResults <- rep(1 / 4, N)

        # create vector with allocation probabilities for treatment B
        allocationProbabilityB <- apply(
            mwud(
                N = N,
                alpha = alpha,
                K = K,
                ratio = ratio,
                groups = groups
            )$genSeq(
                 r = r
            )$getRandList()
          , MARGIN = 2
          , FUN = function(x) {
                sum(x == "B") / length(x)
            }
        )
        # check whether maximal deviation from unconditional allocation
        # probability is below tolerance
        testthat::expect_true(
            max(
                abs(
                    allocationProbabilityB - expectedResults
                )
            ) < tolerance
        )


        # # # # # # # # # # # # # # # # # # #
        # Assess Biased Coin Design

        N <- 10 #  Investigate ARP property for 10 patients
        groups <- c("A", "B") # set group names
        # sample parameter for biased coin
        p <- round(runif(1, min = 0.5, max = 1), 2)
        r <- 10000 # set number of simulated lists
        tolerance <- 0.015 # set tolerance
        expectedResults <- rep(1 / 2, N)

        bcdSeq <- bcd(N = N, p = p)$genSeq(r = r)$getRandList()
        # recode treatment arm names to 0 and 1

        allocationProbabilityB <- colSums(bcdSeq == "B") / r

        # check whether maximal deviation from unconditional allocation
        # probability is below tolerance
        testthat::expect_true(
            max(
                abs(
                    allocationProbabilityB - expectedResults
                )
            ) < tolerance
        )


        # # # # # # # # # # # # # # # # # # #
        # Assess Biased Coin Design with Imbalance Tolerance

        N <- 10 #  Investigate ARP property for 10 patients
        groups <- c("A", "B") # set group names
        # sample parameter for biased coin
        p <- round(runif(1, min = 0.5, max = 1), 2)
        mti <- sample(2:5, 1) # sample mti
        r <- 10000 # set number of simulated lists
        tolerance <- 0.015 # set tolerance
        expectedResults <- rep(1 / 2, N)

        bcdwitSeq <- bcdwit(N = N, mti = mti, p = p)$genSeq(r = r)$getRandList()
        # recode treatment arm names to 0 and 1

        allocationProbabilityB <- colSums(bcdwitSeq == "B") / r

        # check whether maximal deviation from unconditional allocation
        # probability is below tolerance
        testthat::expect_true(
            max(
                abs(
                    allocationProbabilityB - expectedResults
                )
            ) < tolerance
        )


        # # # # # # # # # # # # # # # # # # #
        # Assess Maximal Procedure (ARP property only kept for equal allocation)

        N <- 10 #  Investigate ARP property for 10 patients
        groups <- c("A", "B") # set group names
        mti <- sample(2:4, 1) # sample mti
        r <- 10000 # set number of simulated lists
        tolerance <- 0.015 # set tolerance
        expectedResults <- rep(1 / 2, N)

        mpSeq <- mp(N = N, mti = mti)$genSeq(r = r)$getRandList()
        # recode treatment arm names to 0 and 1

        allocationProbabilityB <- colSums(mpSeq == "B") / r

        # check whether maximal deviation from unconditional allocation
        # probability is below tolerance
        testthat::expect_true(
            max(
                abs(
                    allocationProbabilityB - expectedResults
                )
            ) < tolerance
        )


        # # # # # # # # # # # # # # # # # # #
        # Assess Completely Randomized Design

        N <- 10 #  Investigate ARP property for 10 patients
        groups <- c("A", "B") # set group names
        ratio <- sample(c(2, sqrt(2), sqrt(5), 3), 2, repl = F)
        r <- 10000 # set number of simulated lists
        tolerance <- 0.015 # set tolerance
        expectedResults <- rep(ratio[2] / sum(ratio), N)

        crdSeq <- crd(N = N, ratio = ratio)$genSeq(r = r)$getRandList()
        # recode treatment arm names to 0 and 1

        allocationProbabilityB <- colSums(crdSeq == "B") / r

        # check whether maximal deviation from unconditional allocation
        # probability is below tolerance
        testthat::expect_true(
            max(
                abs(
                    allocationProbabilityB - expectedResults
                )
            ) < tolerance
        )
    }
)


testthat::test_that(
    "BSD MP BUD MWUD BCDWIT: imbalance restrictions are kept"
  , {

        N <- 150
        mti <- sample(2:5, 1)
        nr <- 10
        lambda <- sample(2:5, 1)
        alpha <- sample(2:5, 1)
        ratio <- c(1, 1)
        p <- round(runif(1, min = 0.51, max = 0.99), 2)

        # BSD
        bsdSeq <- bsd(N = N, mti = mti)$genSeq(nr)
        M <- bsdSeq$.__enclos_env__$private$M
        randomWalk <- t(apply(M, 1, function(x) {
            cumsum(c(2 * (x - 1) - 1))
        }))

        testthat::expect_true(all(abs(randomWalk) <= mti))


        # BUD, K = 2 and equal allocation
        budSeq <- bud(N = N, lambda = lambda, ratio = ratio, K = 2)$genSeq(nr)
        M <- budSeq$.__enclos_env__$private$M
        randomWalk <- t(apply(M, 1, function(x) {
            cumsum(c(2 * (x - 1) - 1))
        }))

        testthat::expect_true(all(abs(randomWalk) <= (sum(ratio) * lambda) / 2))


        # MWUD, K = 2 and equal allocation
        mwudSeq <- mwud(N = N, alpha = alpha, ratio = ratio, K = 2)$genSeq(nr)
        M <- mwudSeq$.__enclos_env__$private$M
        randomWalk <- t(apply(M, 1, function(x) {
            cumsum(c(2 * (x - 1) - 1))
        }))

        testthat::expect_true(all(abs(randomWalk) <= (sum(ratio) * alpha) / 2))


        # Assess whether final balance is kept at the end of the MP sequence
        # Imbalance restrictions during the sequence are already covered by
        # tests under
        # MP: Only eligible sequences which satisfy imbalance restrictions
        # are generated and they appear with (approx.) equal probability

        N_mp <- 12
        mti <- 2

        mpSeq <- mp(N = N_mp, mti = mti)$genSeq(r = nr)$getRandList()
        # recode treatment arm names to 0 and 1
        mpSeq_recode <- mpSeq == "A"
        testthat::expect_true(all(rowSums(mpSeq_recode) == N_mp / 2))

        # # MP, K = 2 and unequal allocation
        mpSeq <- mp(
            N = N_mp
          , mti = mti
          , ratio = c(1, 2)
        )$genSeq(r = nr)$getRandList()
        # recode treatment arm names to 0 and 1
        mpSeq_recode <- mpSeq == "A"
        testthat::expect_true(all(rowSums(mpSeq_recode) == (1 / 3) * N_mp))


        # BCDWIT
        bcdwitSeq <- bcdwit(
            N = N
          , mti = mti
          , p = p
        )$genSeq(r = nr)$getRandList()
        # recode treatment arm names to 0 and 1

        bcdwitSeq_recode <- match(bcdwitSeq, unique(bcdwitSeq[1, ]))

        randomWalk <- t(sapply(bcdwitSeq_recode, function(x) {
            cumsum(c(2 * (x - 1) - 1))
        }))

        testthat::expect_true(all(abs(randomWalk) <= mti))


        # # # # # # # # # # # # # # # # # # #
        # Assess two-arm BUD with unequal allocation

        # choose allocation ratio at random
        ratioUnequal <- sample(1:5, 2, replace = F)
        budSeqUnequal <- bud(
            N = N
          , lambda = lambda
          , ratio = ratioUnequal
        )$genSeq(nr)
        M <- budSeqUnequal$.__enclos_env__$private$M
        randomWalkUnequalA <- t(apply(M, 1, function(x) {
            c(cumsum(x == 1))
        }))
        randomWalkUnequalB <-
            matrix(rep((1:N), nr), nr, N, byrow = T) - randomWalkUnequalA
        # check whether random walk is within maximally tolerated boundaries
        # (see Fig. 2 in Zhao & Weng 2011)
        testthat::expect_true(all(
            (
                randomWalkUnequalA <=
                    ratioUnequal[1] / ratioUnequal[2] * randomWalkUnequalB +
                    lambda * ratioUnequal[1]
            ) & (
                randomWalkUnequalA >=
                    ratioUnequal[1] / ratioUnequal[2] * randomWalkUnequalB -
                    lambda * ratioUnequal[1]
            )
        ))


        # # # # # # # # # # # # # # # # # # #
        # Assess three-arm BUD with unequal allocation

        # choose allocation ratio at random
        ratioUnequal3Arm <- sample(1:5, 3, replace = F)
        budSeqUnequal3Arm <- bud(
            N = N
          , K = 3
          , lambda = lambda
          , ratio = ratioUnequal3Arm
        )$genSeq(nr)
        M <- budSeqUnequal3Arm$.__enclos_env__$private$M
        randomWalkUnequal3ArmA <- t(apply(M, 1, function(x) {
            c(cumsum(x == 1))
        }))
        randomWalkUnequal3ArmB <- t(apply(M, 1, function(x) {
            c(cumsum(x == 2))
        }))
        randomWalkUnequal3ArmC <-
            matrix(rep((1:N), nr), nr, N, byrow = T) -
            randomWalkUnequal3ArmA - randomWalkUnequal3ArmB

        # check whether random walk is within maximally tolerated boundaries
        # (see Fig. 2 in Zhao & Weng 2011)
        testthat::expect_true(all(
            (
                randomWalkUnequal3ArmA <=
                    ratioUnequal3Arm[1] / ratioUnequal3Arm[2] *
                    randomWalkUnequal3ArmB + lambda * ratioUnequal3Arm[1]
            ) & (
                randomWalkUnequal3ArmA >=
                    ratioUnequal3Arm[1] / ratioUnequal3Arm[2] *
                    randomWalkUnequal3ArmB - lambda * ratioUnequal3Arm[1]
            ) & (
                randomWalkUnequal3ArmA <=
                    ratioUnequal3Arm[1] / ratioUnequal3Arm[3] *
                    randomWalkUnequal3ArmC + lambda * ratioUnequal3Arm[1]
            ) & (
                randomWalkUnequal3ArmA >=
                    ratioUnequal3Arm[1] / ratioUnequal3Arm[3] *
                    randomWalkUnequal3ArmC - lambda * ratioUnequal3Arm[1]
            ) & (
                randomWalkUnequal3ArmB <=
                    ratioUnequal3Arm[2] / ratioUnequal3Arm[3] *
                    randomWalkUnequal3ArmC + lambda * ratioUnequal3Arm[2]
            ) & (
                randomWalkUnequal3ArmB >=
                    ratioUnequal3Arm[2] / ratioUnequal3Arm[3] *
                    randomWalkUnequal3ArmC - lambda * ratioUnequal3Arm[2]
            )
        ))


        # # # # # # # # # # # # # # # # # # #
        # Assess three-arm MWUD with unequal allocation

        # choose allocation ratio at random
        ratioUnequal3Arm <- sample(
            c(1, sqrt(2), sqrt(3), 2, sqrt(5))
          , 3
          , replace = F
        )

        K <- 3

        mwudSeqUnequal3Arm <- mwud(
            N = N
          , K = 3
          , alpha = alpha
          , ratio = ratioUnequal3Arm
        )$genSeq(nr)
        mwudListUnequal3Arm <- mwudSeqUnequal3Arm$getRandList()

        # function to measure imbalance as euclidean distance between
        # expected and observed assignments

        imbalance <- function(list, ratio) {
            N <- length(list)
            K <- length(ratio)
            weight <- ratio / sum(ratio)

            imbalanceMatrix <- matrix(0, N, K)
            for (j in 1:K) {
                for (i in 1:N) {
                    imbalanceMatrix[i, j] <-
                        sum(list[1:i] == LETTERS[j]) - i * weight[j]
                }
            }
            d <- sqrt(rowSums(imbalanceMatrix^2))
                return(d)
        }

        d <- t(sapply(1:nr, function(x) {
            imbalance(mwudListUnequal3Arm[x, ], ratioUnequal3Arm)
        }))

        # using formula (13) from Zhao (2015)
        maxImbalance <- sqrt(
            sum((
                (alpha - 1) * (1 - ratioUnequal3Arm / sum(ratioUnequal3Arm)) +
                    (K - 1)
            )^2)
        )

        testthat::expect_true(max(d) < maxImbalance)
    }
)


testthat::test_that(
    "BUD - Check Transition Matrix for equal allocation"
  , {

        lambda <- sample(2:5, 1)
        nr <- 1
        N <- 50000
        ratio <- c(1, 1)

        tolerance <- 0.015

        transitionMatrixBUD <- matrix(0, lambda + 1, lambda + 1)
        transitionMatrixBUD[1, 2] <- 1
        transitionMatrixBUD[lambda + 1, lambda] <- 1

        for (i in (2:lambda)) {
            transitionMatrixBUD[i, i - 1] <-
                0.5 + (i - 1) / (4 * lambda - 2 * (i - 1))
            transitionMatrixBUD[i, i + 1] <-
                0.5 - (i - 1) / (4 * lambda - 2 * (i - 1))
        }

        budSeq <- bud(N = N, lambda = lambda, ratio = ratio, K = 2)$genSeq(nr)
        M <- budSeq$.__enclos_env__$private$M
        randomWalk <- t(apply(M, 1, function(x) {
            abs(cumsum(c(2 * (x - 1) - 1)))
        }))

        transitions <- matrix(0, lambda + 1, lambda + 1)

        for (i in 1:(N - 1)) {
            transitions[randomWalk[i] + 1, randomWalk[i + 1] + 1] <-
                transitions[randomWalk[i] + 1, randomWalk[i + 1] + 1] + 1
        }
        transitionMatrixEstimated <- transitions / rowSums(transitions)

        testthat::expect_true(
            max(
                abs(
                    transitionMatrixBUD - transitionMatrixEstimated
                )
            ) < tolerance
        )
    }
)


testthat::test_that(
    "BUD: Check conditional transition probs for unequal allocation and 3 arms"
  , {

        lambda <- 2
        nr <- 1
        N <- 100000
        K <- 3
        ratio <- sample(c(1, 1, 2, 2), K, replace = FALSE)
        tolerance <- 0.05

        # function to determine (reduced) state of an active urn configuration

        determineStateBlockUrn <- function(N = c(0, 0), ratio = c(2, 1)) {

            # Calculate the number of times we can subtract the ratio from
            # each element of N without going below zero. We use integer
            # division to achieve this.
            times <- min(N / ratio)

            # Directly compute the result by subtracting the appropriate
            # multiples of the ratio from N
            result <- N - (floor(times) * ratio)

            return(result)
        }

        # generate a dataframe with all possible urn states

        allStates <- expand.grid(
            (0:(lambda * ratio[1]))
          , (0:(lambda * ratio[2]))
          , (0:(lambda * ratio[3]))
        )

        allStates$gen <- rowSums(allStates)

        allStates <- allStates[order(allStates$gen), ]

        # determine reduced states based on all states

        reducedStates <- t(sapply(
            X = (1:(dim(allStates)[1]))
          , FUN = function(x) {
                determineStateBlockUrn(
                    N = as.numeric(allStates[x, 1:K])
                  , ratio = ratio
                )
            }
        ))

        # only keep reduced states

        allStates <- allStates[!duplicated(reducedStates), ]

        # determine theoretical allocation probabilities
        alloProbTheoretical <- matrix(NA, nrow = (dim(allStates)[1]), ncol = K)

        for (i in (1:(dim(alloProbTheoretical)[1]))) {
            # determine state of the active urn
            activeUrn <- as.numeric(lambda * ratio - allStates[i, 1:K])
            for (j in 1:K) {
                # calculate conditional allocation probabilities
                alloProbTheoretical[i, j] <- activeUrn[j] / sum(activeUrn)
            }
        }

        # generate BUD sequence
        budSeq <- bud(N = N, lambda = lambda, ratio = ratio, K = K)$genSeq(nr)
        M <- budSeq$.__enclos_env__$private$M
        # set up dataframe for the observed states in the sequence
        statesObserved <- data.frame(i = (0:N))

        # generate observed states
        for (i in 1:K) {
            statesObserved <- cbind(statesObserved, c(0, cumsum(M == i)))
        }

        colnames(statesObserved) <- c("i", paste("N", 1:i, sep = ""))

        # insert assignment realised in respective state
        statesObserved$nextAssignment <- c(M, NA)

        # determine reduced states observed
        reducedStatesObserved <- t(sapply(
            X = (1:(dim(statesObserved)[1]))
          , FUN = function(x) {
                determineStateBlockUrn(
                    N = as.numeric(statesObserved[x, (2:(K + 1))])
                  , ratio = ratio
                )
            }
        ))

        # Create a unique identifier for each row in both allStates
        # and reducedStatesObserved
        # This can be done by pasting together the values in each row to form
        # a unique string for each row
        allStates_id <- apply(allStates[1:K], 1, paste, collapse = "-")
        reducedStatesObserved_id <- apply(
            reducedStatesObserved[, 1:K]
          , 1
          , paste
          , collapse = "-"
        )

        # Use match function to find the indices of allStates that match
        # each row in reducedStatesObserved
        matching_indices <- match(reducedStatesObserved_id, allStates_id)

        # determine observed allocation numbers
        alloNObserved <- matrix(0, nrow = (dim(allStates)[1]), ncol = K)

        # determine the number of observed allocations in each observed state
        for (i in 1:N) {
            alloNObserved[
                matching_indices[i]
              , statesObserved$nextAssignment[i]
            ] <- alloNObserved[
                matching_indices[i]
              , statesObserved$nextAssignment[i]
            ] + 1
        }

        # calculate observed allocation probabilities
        alloProbObserved <- alloNObserved / rowSums(alloNObserved)

        # Set up dataframe that contains both theretical and observed
        # conditional allocation probabilities
        allStates <- cbind(allStates, alloProbTheoretical, alloProbObserved)
        colnames(allStates) <- c(
            paste("n", (1:K), sep = "")
          , "gen"
          , paste("p", (1:K), sep = "")
          , paste("pObs", (1:K), sep = "")
        )

        testthat::expect_true(
            max(
                abs(alloProbObserved - alloProbTheoretical)
            ) < tolerance
        )
    }
)


testthat::test_that(
    "BUD: Check conditional transition probs for unequal allocation for 2 arms"
  , {

        lambda <- sample(c(2L, 3L), 1L)
        nr <- 1L
        N <- 50000L
        K <- 2L
        tolerance <- 0.05
        ratio <- sample(c(1L, 2L, 3L), K, replace = FALSE)

        # function to determine (reduced) state of an active urn configuration
        determineStateBlockUrn <- function(N = c(0, 0), ratio = c(2, 1)) {

            # Calculate the number of times we can subtract the ratio from
            # each element of N without going below zero. We use integer
            # division to achieve this.
            times <- min(N %/% ratio)

            # Directly compute the result by subtracting the appropriate
            # multiples of the ratio from N
            result <- N - (times * ratio)

            return(result)
        }

        # generate a dataframe with all possible urn states

        allStates <- expand.grid(
            (0:(lambda * ratio[1]))
          , (0:(lambda * ratio[2]))
        )

        allStates$gen <- rowSums(allStates)

        allStates <- allStates[order(allStates$gen), ]

        # determine reduced states based on all states

        reducedStates <- t(sapply(
            X = (1:(dim(allStates)[1]))
          , FUN = function(x) {
                determineStateBlockUrn(
                    N = as.numeric(allStates[x, 1:K])
                  , ratio = ratio
                )
            }
        ))

        # only keep reduced states

        allStates <- allStates[!duplicated(reducedStates), ]


        # determine theoretical allocation probabilities
        alloProbTheoretical <- matrix(NA, nrow = (dim(allStates)[1]), ncol = K)

        for (i in (1:(dim(alloProbTheoretical)[1]))) {
            # determine state of the active urn
            activeUrn <- as.numeric(lambda * ratio - allStates[i, 1:K])
            for (j in 1:K) {
                # calculate conditional allocation probabilities
                alloProbTheoretical[i, j] <- activeUrn[j] / sum(activeUrn)
            }
        }

        # generate BUD sequence
        budSeq <- bud(N = N, lambda = lambda, ratio = ratio, K = K)$genSeq(nr)
        M <- budSeq$.__enclos_env__$private$M

        # set up dataframe for the observed states in the sequence
        statesObserved <- data.frame(i = (0:N))

        # generate observed states
        for (i in 1:K) {
            statesObserved <- cbind(statesObserved, c(0, cumsum(M == i)))
        }

        colnames(statesObserved) <- c("i", paste("N", 1:i, sep = ""))

        # insert assignment realised in respective state
        statesObserved$nextAssignment <- c(M, NA)

        # determine reduced states observed
        reducedStatesObserved <- t(sapply(
            X = (1:(dim(statesObserved)[1]))
          , FUN = function(x) {
                determineStateBlockUrn(
                    N = as.numeric(statesObserved[x, (2:(K + 1))])
                  , ratio = ratio
                )
            }
        ))

        # Create a unique identifier for each row in both allStates and
        # reducedStatesObserved
        # This can be done by pasting together the values in each row to form
        # a unique string for each row
        allStates_id <- apply(allStates[1:K], 1, paste, collapse = "-")
        reducedStatesObserved_id <- apply(
            reducedStatesObserved[, 1:K]
          , 1
          , paste, collapse = "-"
        )

        # Use match function to find the indices of allStates that match each
        # row in reducedStatesObserved
        matching_indices <- match(reducedStatesObserved_id, allStates_id)

        # determine observed allocation numbers
        alloNObserved <- matrix(0, nrow = (dim(allStates)[1]), ncol = K)

        # determine the number of observed allocations in each observed state
        for (i in 1:N) {
            alloNObserved[
                matching_indices[i]
              , statesObserved$nextAssignment[i]
            ] <- alloNObserved[
                matching_indices[i]
              , statesObserved$nextAssignment[i]
            ] + 1
        }

        # calculate observed allocation probabilities
        alloProbObserved <- alloNObserved / rowSums(alloNObserved)

        testthat::expect_true(
            max(
                abs(alloProbObserved - alloProbTheoretical)
            ) < tolerance
        )
    }
)


testthat::test_that(
    "BSD: Check conditional allocation probabilities"
  , {

        mti <- 10
        nr <- 1
        N <- 100001

        tolerance <- 0.025

        transitionMatrixBSD <- matrix(0, mti + 1, mti + 1)
        transitionMatrixBSD[1, 2] <- 1
        transitionMatrixBSD[mti + 1, mti] <- 1

        for (i in (2:mti)) {
            transitionMatrixBSD[i, c(i - 1, i + 1)] <- 0.5
        }

        bsdSeq <- bsd(N = N, mti = mti)$genSeq(nr)
        M <- bsdSeq$.__enclos_env__$private$M
        randomWalk <- t(apply(M, 1, function(x) {
            abs(cumsum(c(2 * (x - 1) - 1)))
        }))

        transitions <- matrix(0, mti + 1, mti + 1)

        for (i in 1:(N - 1)) {
            transitions[randomWalk[i] + 1, randomWalk[i + 1] + 1] <-
                transitions[randomWalk[i] + 1, randomWalk[i + 1] + 1] + 1
        }
        transitionMatrixEstimated <- transitions / rowSums(transitions)

        testthat::expect_true(
            max(
                abs(
                    transitionMatrixBSD - transitionMatrixEstimated
                )
            ) < tolerance
        )
    }
)


testthat::test_that(
    "MWUD: Check Transition Matrix for equal allocation"
  , {
        # According to Zhao et al. (2024), 1:1 MWUD coincides with the Ehrenfest
        # Urn Design (Chen 2000) with the same corresponding MTI
        # The Ehrenfest Urn Design has transition probabilities of
        # (W+/-imb)/(2W) to if imb is the current absolute imbalance
        # W is the initial number of balls in each of the two urns,
        # corresponding to alpha here Zhao W, Carter K, Sverdlov O, Scheffold A,
        # Ryeznik Y, Cassarly C, Berger VW. Steady-state statistical properties
        # and implementation of randomization designs with maximum tolerated
        # imbalance restriction for two-arm equal allocation clinical trials.
        # Stat Med. 2024 Mar 15;43(6):1194-1212. doi: 10.1002/sim.10013. Epub
        # 2024 Jan 20. PMID: 38243729; PMCID: PMC10925840.
        # Chen YP. Which design is better? Ehrenfest Urn versus Biased Coin.
        # Adv Appl Probab 2000; 32: 738–749.

        alpha <- sample(2:5, 1)
        nr <- 1
        N <- 50000
        ratio <- c(1, 1)

        tolerance <- 0.015

        transitionMatrixMWUD <- matrix(0, alpha + 1, alpha + 1)
        transitionMatrixMWUD[1, 2] <- 1
        transitionMatrixMWUD[alpha + 1, alpha] <- 1

        # according to Zhao et al. ()

        for (i in (2:alpha)) {
            transitionMatrixMWUD[i, i - 1] <- (alpha + (i - 1)) / (2 * alpha)
            transitionMatrixMWUD[i, i + 1] <- (alpha - (i - 1)) / (2 * alpha)
        }

        mwudSeq <- mwud(N = N, alpha = alpha, ratio = ratio, K = 2)$genSeq(nr)
        M <- mwudSeq$.__enclos_env__$private$M
        randomWalk <- t(apply(M, 1, function(x) {
            abs(cumsum(c(2 * (x - 1) - 1)))
        }))

        transitions <- matrix(0, alpha + 1, alpha + 1)

        for (i in 1:(N - 1)) {
            transitions[randomWalk[i] + 1, randomWalk[i + 1] + 1] <-
                transitions[randomWalk[i] + 1, randomWalk[i + 1] + 1] + 1
        }
        transitionMatrixEstimated <- transitions / rowSums(transitions)

        testthat::expect_true(
            max(
                abs(
                    transitionMatrixMWUD - transitionMatrixEstimated
                )
            ) < tolerance
        )
    }
)


testthat::test_that(
    "MWUD: Check Transition Matrix for unequal allocation and multiple arms"
  , {

        alpha <- sample(2:4, 1)
        nr <- 10000
        N <- 10
        K <- 3
        tolerance <- 0.05
        ratio <- sample(c(1, 2, 3, 5), 3, repl = F)

        # generate a dataframe with all possible states of assignment
        # (some will not be eligible for MWUD)

        allStates <- expand.grid(
            (0:(alpha * ratio[1]))
          , (0:(alpha * ratio[2]))
          , (0:(alpha * ratio[3]))
        )

        allStates$gen <- rowSums(allStates)
        allStates <- allStates[order(allStates$gen), ]
        allStates <- allStates[allStates$gen <= (N - 1), ]

        # determine theoretical allocation probabilities
        alloProbTheoretical <- matrix(NA, nrow = (dim(allStates)[1]), ncol = K)

        for (i in (1:(dim(alloProbTheoretical)[1]))) {
            # determine weight of the balls in the urn
            alloProbTheoretical[i, ] <- as.numeric(pmax(
                alpha * ratio / sum(ratio) - allStates[i, 1:K] +
                    (allStates$gen[i]) * ratio / sum(ratio)
              , 0
            )) / sum(as.numeric(pmax(
                alpha * ratio / sum(ratio) - allStates[i, 1:K] +
                    (allStates$gen[i]) * ratio / sum(ratio)
              , 0
            )))
        }

        # generate MWUD sequence
        mwudSeq <- mwud(N = N, alpha = alpha, ratio = ratio, K = K)$genSeq(nr)
        M <- mwudSeq$.__enclos_env__$private$M

        # determine observed allocation numbers
        alloNObserved <- matrix(0, nrow = (dim(allStates)[1]), ncol = K)
        # This can be done by pasting together the values in each row to form
        # a unique string for each row
        allStates_id <- apply(allStates[1:K], 1, paste, collapse = "-")
        for (j in 1:nr) {

            # set up dataframe for the observed states in the sequence
            statesObserved <- data.frame(i = (0:N))

            # generate observed states
            for (i in 1:K) {
                statesObserved <- cbind(
                    statesObserved
                  , c(0, cumsum(M[j, ] == i))
                )
            }

            colnames(statesObserved) <- c("i", paste("N", 1:i, sep = ""))

            # insert assignment realised in respective state
            statesObserved$nextAssignment <- c(M[j, ], NA)


            # Create a unique identifier for each row in both allStates
            # and StatesObserved

            statesObserved_id <- apply(
                statesObserved[, (1:K) + 1]
              , 1
              , paste
              , collapse = "-"
            )

            # Use match function to find the indices of allStates that match
            # each row in reducedStatesObserved
            matching_indices <- match(statesObserved_id, allStates_id)

            # determine the number of observed allocations in each
            # observed state
            for (i in 1:N) {
                alloNObserved[
                    matching_indices[i]
                  , statesObserved$nextAssignment[i]
                ] <- alloNObserved[
                    matching_indices[i]
                  , statesObserved$nextAssignment[i]
                ] + 1
            }
        }

        # calculate observed allocation probabilities
        alloProbObserved <- alloNObserved / rowSums(alloNObserved)

        # Set up dataframe that contains both theretical and observed
        # conditional allocation probabilities
        allStates <- cbind(allStates, alloProbTheoretical, alloProbObserved)
        colnames(allStates) <- c(
            paste("n", (1:K), sep = "")
          , "gen"
          , paste("p", (1:K), sep = "")
          , paste("pObs", (1:K), sep = "")
        )

        testthat::expect_true(
            max(
                abs(
                    alloProbObserved[rowSums(alloNObserved > 0), ] -
                        alloProbTheoretical[rowSums(alloNObserved > 0), ]
                )
            ) < tolerance
        )
    }
)


testthat::test_that(
    "BCDWIT: Check conditional allocation probabilities"
  , {

        # success probability of biased coin
        mti <- 4
        p <- round(runif(1, min = 0.5, max = 1), 2)
        nr <- 1
        N <- 100001

        tolerance <- 0.015

        transitionMatrixBCDWIT <- matrix(0, mti + 1, mti + 1)
        transitionMatrixBCDWIT[1, 2] <- 1
        transitionMatrixBCDWIT[mti + 1, mti] <- 1

        for (i in (2:mti)) {
            transitionMatrixBCDWIT[i, i + 1] <- 1 - p
            transitionMatrixBCDWIT[i, i - 1] <- p
        }

        bcdwitSeq <- bcdwit(N, p, mti)

        sequences <- bcdwitSeq$genSeq(r = nr)$getRandList()

        randomWalk <- as.vector(apply(sequences, 1, function(x) {
            abs(cumsum(c(2 * ((x == "A")) - 1)))
        }))

        transitions <- matrix(0, mti + 1, mti + 1)

        for (i in 1:(N - 1)) {
            transitions[randomWalk[i] + 1, randomWalk[i + 1] + 1] <-
                transitions[randomWalk[i] + 1, randomWalk[i + 1] + 1] + 1
        }
        transitionMatrixEstimated <- transitions / rowSums(transitions)

        testthat::expect_true(
            max(
                abs(
                    transitionMatrixBCDWIT - transitionMatrixEstimated
                )
            ) < tolerance
        )
    }
)


testthat::test_that(
    "BCD: Check conditional allocation probabilities"
  , {
        # sample parameter of biased coin
        p <- round(runif(1, min = 0.5, max = 1), 2)
        nr <- 1
        N <- 100001

        bcdSeq <- bcd(N, p)
        sequences <- bcdSeq$genSeq(r = nr)$getRandList()

        randomWalk <- as.vector(apply(sequences, 1, function(x) {
            abs(cumsum(c(2 * ((x == "A")) - 1)))
        }))

        limit <- max(randomWalk)
        transitions <- matrix(0, limit + 1, limit + 1)

        for (i in 1:(N - 1)) {
            transitions[randomWalk[i] + 1, randomWalk[i + 1] + 1] <-
                transitions[randomWalk[i] + 1, randomWalk[i + 1] + 1] + 1
        }

        transitionMatrixEstimated <- transitions / rowSums(transitions)
        tolerance <- 2.58 * sqrt(p * (1 - p) / rowSums(transitions)) # 99% CI

        transitionMatrixBCD <- matrix(0L, limit + 1, limit + 1)
        transitionMatrixBCD[cbind(2L:limit, 1L:(limit - 1L))] <- p
        transitionMatrixBCD[cbind(2L:limit, 3L:(limit + 1L))] <- 1L - p
        transitionMatrixBCD[cbind(1L, 2L)] <- 1L
        transitionMatrixBCD[cbind(limit + 1, limit)] <- 1L

        testthat::expect_true(
            all(abs(
                transitionMatrixBCD - transitionMatrixEstimated
            ) < tolerance)
        )
    }
)


testthat::test_that(
    "CRD: Check conditional allocation probabilities for two arms"
  , {

        nr <- 1000
        N <- 100
        ratio <- c(1, 1)
        K <- 2
        p <- 0.5

        crdSeq <- crd(N, K, ratio)
        sequences <- crdSeq$genSeq(r = nr)$getRandList()

        randomWalk <- (apply(sequences, 1, function(x) {
            abs(cumsum(c(2 * ((x == "A")) - 1)))
        }))

        limit <- max(randomWalk)
        transitions <- matrix(0, limit + 1, limit + 1)

        for (j in 1:nr) {
            for (i in 1:(N - 1)) {
                transitions[
                    randomWalk[i, j] + 1
                  , randomWalk[i + 1, j] + 1
                ] <- transitions[
                    randomWalk[i, j] + 1
                  , randomWalk[i + 1, j] + 1
                ] + 1
            }
        }

        # estimate transition matrix
        transitionMatrixEstimated <- transitions / rowSums(transitions)
        tolerance <- 2.58 * sqrt(p * (1 - p) / rowSums(transitions)) # 99% CI

        # set up theoretical transition matrix for limit observed
        transitionMatrixCRD <- matrix(0L, limit + 1, limit + 1)
        transitionMatrixCRD[cbind(2L:limit, 1L:(limit - 1L))] <- p
        transitionMatrixCRD[cbind(2L:limit, 3L:(limit + 1L))] <- 1L - p
        transitionMatrixCRD[cbind(1L, 2L)] <- 1L
        transitionMatrixCRD[cbind(limit + 1, limit)] <- 1L

        # compare observed vs theoretical transition matrix
        testthat::expect_true(
            all(abs(
                transitionMatrixCRD - transitionMatrixEstimated
            ) < tolerance)
        )
    }
)
