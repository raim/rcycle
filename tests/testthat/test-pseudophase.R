## get_pseudophase (rcycle_math vignette, "The pseudophase"): cells with
## cosine cohort profiles lie on a circle in the plane of the first two
## components, and the angle of their loadings is their phase, up to a
## constant shift and the direction (Alter et al. 2000).

library(testthat)
library(rcycle)

## circular distance
cdist <- function(x) abs((x + pi) %% (2*pi) - pi)

## smallest spread of theta_est - s*theta_true over the direction s
phase_error <- function(est, true) {
    min(sapply(c(1, -1), function(s) {
        d <- est - s*true
        m <- atan2(mean(sin(d)), mean(cos(d)))
        max(cdist(d - m))
    }))
}

sim <- function(n = 500, m = 6, amp = .5, tot = Inf, seed = 1,
                even = FALSE) {
    set.seed(seed)
    th <- if ( even ) 2*pi*(seq_len(n) - .5)/n - pi else runif(n, -pi, pi)
    psi <- 2*pi*(seq_len(m) - 1)/m
    S <- 1 + amp*cos(outer(psi, th, "-"))
    if ( is.finite(tot) ) S <- matrix(rpois(length(S), S*tot), m)/tot
    dimnames(S) <- list(paste0("c", seq_len(m)), paste0("x", seq_len(n)))
    list(S = S, theta = th)
}

test_that("get_pseudophase recovers the phase of cosine cohort profiles", {
    ## cells spread evenly over the cycle: the angle is the phase
    s <- sim(even = TRUE)
    P <- get_pseudophase(s$S, verb = 0)
    expect_lt(phase_error(P$rotation.phase$theta, s$theta), 1e-8)
    ## rank 2: the first two components carry all the variance
    expect_equal(sum(P$sdev[1:2]^2)/sum(P$sdev^2), 1)
    ## cells spread at random: an ellipse, the angle keeps the order
    s <- sim()
    P <- get_pseudophase(s$S, verb = 0)
    th <- P$rotation.phase$theta
    o <- order(s$theta)
    ## steps between cells in the true order: all forward in one direction
    d <- sapply(c(1, -1), function(sg) {
        x <- diff(c(sg*th[o], sg*th[o][1]))
        sum(((x + pi) %% (2*pi) - pi) < 0)
    })
    expect_equal(min(d), 0)
    expect_lt(phase_error(th, s$theta), .2)
    ## with Poisson noise (about 200 counts per cohort and cell)
    s <- sim(tot = 200, seed = 2)
    P <- get_pseudophase(s$S, verb = 0)
    d <- P$rotation.phase$theta
    err <- min(sapply(c(1, -1), function(sg) {
        x <- d - sg*s$theta
        median(cdist(x - atan2(mean(sin(x)), mean(cos(x)))))
    }))
    expect_lt(err, .15)
})

test_that("the rank phase is uniform and aligned at theta = 0", {
    s <- sim(n = 400, m = 5)
    P <- get_pseudophase(s$S, verb = 0)
    ph <- P$rotation.phase$phi
    th <- P$rotation.phase$theta
    ## same circular order as theta
    o <- order(th)
    expect_lte(sum(diff(ph[o]) < 0), 1)
    ## evenly spaced: rank/n spacing 2*pi/n
    expect_equal(sort(diff(sort(ph)))[2:(length(ph) - 2)],
                 rep(2*pi/length(ph), length(ph) - 3), tolerance = 1e-8)
    ## 0 at theta = 0
    expect_lt(abs(stats::approx(th, ph, xout = 0)$y), 1e-8)
})
