## Uniqueness of the closed-form inversions (rcycle_math vignette, Eq. 7,
## 10, 11): the right-hand sides of the root equations root_<model> are
## strictly monotone in x = gamma*tau, and those of root_tau_<model> in tau
## at a fixed ON time A/k, so a root is unique where it exists.

library(testthat)
library(rcycle)

mono <- function(f) all(diff(f) > 0) || all(diff(f) < 0)

test_that("the closed-form root equations are monotone", {
    x <- exp(seq(log(1e-4), log(50), length.out = 2000))
    for ( p in c(.05, .3, .5, .8, .95) ) {
        expect_true(mono(sapply(x, rcycle:::root_k, a = 0, phi = p)))
        expect_true(mono(sapply(x, rcycle:::root_k_dr, a = Inf, phi = p)))
        expect_true(mono(sapply(x, rcycle:::root_dr, a = Inf, phi = p)))
        f <- -sapply(x, rcycle:::root_k_dr_k0, a = 1, phi = p, R = 1,
                     Rmin = 1)
        expect_true(mono(f))
        ## falls from 1/2 (x -> 0) towards phi/2 (x -> Inf), and
        ## phi/2 < f < phi/2 + 1/x
        expect_equal(f[1], .5, tolerance = 1e-3)
        expect_true(all(f > p/2 & f <= p/2 + 1/x + 1e-12))
    }
    ## root_tau_*: tau above the ON time A/k
    for ( g in c(.3, 1, 3) ) {
        tau <- 1 + exp(seq(log(1e-4), log(100), length.out = 2000))
        expect_true(mono(sapply(tau, rcycle:::root_tau_k_dr, a = Inf,
                                gamma = g, A = 1, k = 1)))
        expect_true(mono(sapply(tau, rcycle:::root_tau_dr, a = Inf,
                                gamma = g, A = 1, k = 1)))
        expect_true(mono(sapply(tau, rcycle:::root_tau_k_dr_k0, a = 1,
                                gamma = g, A = 1, k = 1, R = 1, Rmin = 1)))
    }
})

test_that("the closed-form relative amplitude of model k is Eq. 7", {
    for ( p in c(.1, .5, .9) ) for ( x in c(.1, 1, 10) ) {
        a <- get_ramp_nogrowth(gamma = 1, phi = p, tau = x, model = "k")
        expect_equal(a, (1 - exp(-p*x))*(1 - exp(-(1 - p)*x))/
                        (p*(1 - exp(-x))))
        expect_equal(rcycle:::root_k(x, a = a, phi = p), 0)
    }
})
