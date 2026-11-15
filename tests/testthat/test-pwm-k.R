## pwm_k, the Fourier-series time course of model k with basal rate k0 in
## the OFF phase (dR/dt = kappa*k + (1-kappa)*k0 - gamma*R), against
## numerical integration of pwmode_k_dr_k0 with dr = 0 and mu = gamma
## (constant loss). Until 2026-11-15 pwm_k added k0 in both phases.

library(testthat)
library(rcycle)

test_that("pwm_k with k0 follows the ODE with k0 in the OFF phase", {
    skip_if_not_installed("deSolve")
    k <- 4; k0 <- 1; g <- 1.2; phi <- .3; tau <- 2
    ## pwm_k's t = 0 is the centre of an ON pulse
    hocf <- function(t) as.numeric(((t/tau + phi/2) %% 1) < phi - 1e-9)
    t <- seq(0, 6*tau, by = tau/1000)
    num <- deSolve::ode(c(R = 0), t, pwmode_k_dr_k0,
                        c(k = k, k0 = k0, dr = 0, mu = g),
                        hocf = hocf, method = "rk4")[, "R"]
    ana <- pwm_k(t = t, R0 = 0, k = k, k0 = k0, gamma = g, phi = phi,
                 tau = tau, N = 2000)$R
    expect_lt(max(abs(ana - num)), 1e-3*max(num))
    ## the periodic mean is the time-share mean (Appendix M5.1)
    last <- t >= 5*tau
    expect_equal(mean(ana[last][-1]), (phi*k + (1 - phi)*k0)/g,
                 tolerance = 1e-3)
    expect_equal(get_rmean(k = k, k0 = k0, dr = 0, mu = g, phi = phi,
                           tau = tau, model = "k_dr_k0"),
                 (phi*k + (1 - phi)*k0)/g)
})

test_that("pwm_k without k0 is unchanged", {
    ## k0 = 0: R0*exp(-g*t) + phi*k/g*(1-exp(-g*t)) + Fourier terms
    t <- c(0, .3, 1.7)
    a <- pwm_k(t = t, R0 = 2, k = 3, gamma = 1, phi = .4, tau = 1, N = 50)$R
    b <- pwm_k(t = t, R0 = 2, k = 3, k0 = 0, gamma = 1, phi = .4, tau = 1,
               N = 50)$R
    expect_equal(a, b)
    expect_equal(a[1], 2)
})
