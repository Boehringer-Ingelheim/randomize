# ------------------------------------------------------------------------------

#' Overview over the parameters used in the \code{randomize} package
#'
#' This list of parameters yields a comprehensive overview of the parameters
#' used in the \code{randomize} package.
#'
#' @param N the total sample size for the trial
#' @param K number of treatment groups
#' @param groups character vector containing the labels for the different
#' treatments
#'
#' @param alpha the total mass of the urn
#' @param lambda number of minimal balanced sets per block
#' @param mti maximum tolerated imbalance in patient numbers during the trial
#' @param p success probability of the biased coin
#' @param rb block lengths of the blocks that can be selected equiprobable at
#' random
#'
#' @name overview
#'
#' @importFrom R6 R6Class
#' @importFrom arrangements permutations
#' @importFrom bit64 integer64
#' @importFrom bit64 as.integer64
#' @importFrom rlang abort
#' @importFrom rlang env
#' @importFrom utils write.table
#'
NULL
