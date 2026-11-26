## pwm_k's alpha as a spread of cell phases (vignette rcycle_math, "A
## spread of cell phases", Eq. 13b; added 2026-11-22): damping the n-th
## harmonic by exp(-alpha*n) is the mean over cells whose phases follow a
## wrapped Cauchy distribution with scale alpha (radians). Checked against
## a quadrature over phase shifts of the undamped periodic orbit, for
## models k and kb.

library(testthat)
library(rcycle)

test_that("pwm_k(alpha) is the mean over wrapped-Cauchy phase shifts", {
    g <- 2; ph <- .3; ta <- 1.5
    t <- 30*ta + seq(0, ta, length.out = 9)        # periodic state
    th <- 2*pi*((0:1999) + .5)/2000 - pi           # phase shifts, radians
    for ( al in c(.2, .6, 1.5) ) for ( k0 in c(0, .5) ) {
        sm <- pwm_k(t, R0 = 0, k = 3, k0 = k0, gamma = g, phi = ph,
                    tau = ta, alpha = al, N = 1000)$R
        w <- sinh(al)/(cosh(al) - cos(th)); w <- w/sum(w)
        avg <- sapply(t, function(x)
            sum(w*pwm_k(x - th*ta/(2*pi), R0 = 0, k = 3, k0 = k0, gamma = g,
                        phi = ph, tau = ta, N = 1000)$R))
        expect_equal(sm, avg, tolerance = 1e-8,
                     label = paste("alpha", al, "k0", k0))
    }
})

test_that("the spread keeps the mean and flattens the orbit", {
    g <- 2; ph <- .3; ta <- 1.5
    t <- 30*ta + seq(0, ta, length.out = 2001)[-1]
    r0 <- pwm_k(t, R0 = 0, k = 3, k0 = .5, gamma = g, phi = ph, tau = ta,
                N = 2000)$R
    r1 <- pwm_k(t, R0 = 0, k = 3, k0 = .5, gamma = g, phi = ph, tau = ta,
                alpha = .8, N = 2000)$R
    expect_equal(mean(r1), mean(r0), tolerance = 1e-6)
    expect_lt(diff(range(r1)), diff(range(r0)))
})
