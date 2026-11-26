## get_rorbit: the periodic orbit at any time, and its mean over a spread
## of cell phases (vignette rcycle_math, "Cells out of step", Eq. 17-19).
## Added 2026-11-22 (Claude, pwm kinetic_models_plan.md, analysis 1,
## tests T1-T5).

library(testthat)
library(rcycle)

## the five models: loss in the ON phase, OFF input (k0)
MODELS <- c("k", "kb", "dr", "k_dr", "k_dr_k0")
P <- list(k = 2, k0 = .5, dr = 1.7, mu = .15, phi = .35, tau = 1.6)

## T1 reference: deSolve, one phase at a time (no discontinuity inside an
## integration), from R0 at the ON start; R at the times u in [0, tau)
ode_orbit <- function(model, u, k, k0, dr, mu, phi, tau) {
    g <- dr + mu
    ## kb is k_dr_k0 with dr = 0 and growth rate gamma
    func <- list(k = pwmode_k, kb = pwmode_k_dr_k0, dr = pwmode_dr,
                 k_dr = pwmode_k_dr, k_dr_k0 = pwmode_k_dr_k0)[[model]]
    parms <- if ( model == "kb" ) c(k = k, k0 = k0, dr = 0, mu = g) else
        c(k = k, k0 = k0, dr = dr, mu = mu)
    R0 <- get_rorbit(0, k = k, k0 = k0, dr = dr, mu = mu, phi = phi,
                     tau = tau, model = model)
    a <- phi*tau
    run <- function(y0, times, kap)
        deSolve::ode(y = c(R = unname(y0)), times = times, func = func,
                     parms = parms, hocf = function(t) kap,
                     rtol = 1e-12, atol = 1e-14)
    t1 <- sort(unique(c(0, u[u < a], a)))
    o1 <- run(R0, t1, 1)
    R1 <- o1[nrow(o1), "R"]
    t2 <- sort(unique(c(a, u[u >= a], tau)))
    o2 <- run(R1, t2, 0)
    r <- ifelse(u < a, o1[match(u, o1[, "time"]), "R"],
                o2[match(u, o2[, "time"]), "R"])
    list(R = r, closure = o2[nrow(o2), "R"]/R0 - 1)
}

test_that("T1: get_rorbit without spread is the ODE orbit (five models)", {
    skip_if_not_installed("deSolve")
    u <- (0:49 + .5)/50*P$tau
    for ( p in list(P, modifyList(P, list(k0 = 30, mu = .3))) )
        for ( m in MODELS ) {
            a <- get_rorbit(u, k = p$k, k0 = p$k0, dr = p$dr, mu = p$mu,
                            phi = p$phi, tau = p$tau, model = m)
            o <- ode_orbit(m, u, p$k, p$k0, p$dr, p$mu, p$phi, p$tau)
            expect_lt(max(abs(a - o$R)/o$R), 1e-6, label = m)
            expect_lt(abs(o$closure), 1e-8, label = m)
            ## R0, R1 at the switches, as get_rcycle (kb as k_dr_k0)
            cy <- if ( m == "kb" )
                get_rcycle(k = p$k, k0 = p$k0, dr = 0, mu = p$dr + p$mu,
                           phi = p$phi, tau = p$tau, model = "k_dr_k0")
            else get_rcycle(k = p$k, k0 = p$k0, dr = p$dr, mu = p$mu,
                            phi = p$phi, tau = p$tau, model = m)
            r <- get_rorbit(c(0, p$phi*p$tau), k = p$k, k0 = p$k0,
                            dr = p$dr, mu = p$mu, phi = p$phi, tau = p$tau,
                            model = m)
            expect_lt(max(abs(r - c(cy$R0, cy$R1))/r), 1e-10, label = m)
        }
    ## the second set is the reversed regime of k_dr_k0: R falls while ON
    r <- get_rorbit(c(0, .35*1.6), k = 2, k0 = 30, dr = 1.7, mu = .3,
                    phi = .35, tau = 1.6, model = "k_dr_k0")
    expect_gt(r[1], r[2])
})

## T2 reference: midpoint quadrature over phase shifts of the exact orbit
wdens <- function(s, spread, sigma, alpha) {      # s in radians
    if ( spread == "normal" ) {
        sr <- 2*pi*sigma
        rowSums(sapply(-4:4, function(j) dnorm(s + 2*pi*j, sd = sr)))
    } else sinh(alpha)/(cosh(alpha) - cos(s))/(2*pi)
}
quad_orbit <- function(t, m, p, theta, spread, sigma = 0, alpha = 0,
                       M = 4000) {
    s <- 2*pi*((0:(M - 1)) + .5)/M - pi
    w <- wdens(s, spread, sigma, alpha); w <- w/sum(w)
    sapply(t, function(ti)
        sum(w*get_rorbit(ti - s*p$tau/(2*pi), k = p$k, k0 = p$k0,
                         dr = p$dr, mu = p$mu, phi = p$phi, tau = p$tau,
                         theta = theta, model = m)))
}

test_that("T2: the spread equals quadrature over shifted orbits", {
    t <- seq(0, P$tau, length.out = 13)
    ## rho_1 = 0.9, 0.5, 0.2
    sg <- sqrt(-log(c(.9, .5, .2))/(2*pi^2)); al <- -log(c(.9, .5, .2))
    for ( m in MODELS ) for ( i in 1:3 ) {
        a <- get_rorbit(t, k = P$k, k0 = P$k0, dr = P$dr, mu = P$mu,
                        phi = P$phi, tau = P$tau, theta = .7, model = m,
                        spread = "normal", sigma = sg[i])
        b <- quad_orbit(t, m, P, .7, "normal", sigma = sg[i])
        expect_lt(max(abs(a - b)/b), 1e-6, label = paste(m, "normal", i))
        a <- get_rorbit(t, k = P$k, k0 = P$k0, dr = P$dr, mu = P$mu,
                        phi = P$phi, tau = P$tau, theta = .7, model = m,
                        spread = "cauchy", alpha = al[i])
        b <- quad_orbit(t, m, P, .7, "cauchy", alpha = al[i])
        expect_lt(max(abs(a - b)/b), 1e-6, label = paste(m, "cauchy", i))
    }
})

test_that("T3: models k and kb with a Cauchy spread equal pwm_k(alpha)", {
    t <- 40*P$tau + seq(0, P$tau, length.out = 11)   # periodic state
    g <- P$dr + P$mu
    for ( m in c("k", "kb") ) for ( al in c(.2, .6, 1.5) )
        for ( th in c(0, 1.1) ) {
            k0 <- if ( m == "kb" ) P$k0 else 0
            a <- get_rorbit(t, k = P$k, k0 = k0, gamma = g, phi = P$phi,
                            tau = P$tau, theta = th, model = m,
                            spread = "cauchy", alpha = al)
            b <- pwm_k(t, R0 = 0, k = P$k, k0 = k0, gamma = g,
                       phi = P$phi, tau = P$tau, alpha = al,
                       theta = th + pi*P$phi)$R
            expect_lt(max(abs(a - b)/b), 1e-8, label = paste(m, al, th))
        }
})

test_that("T4: a spread keeps the mean; a wide one gives the mean", {
    for ( m in MODELS ) {
        cy <- if ( m == "kb" )
            get_rcycle(k = P$k, k0 = P$k0, dr = 0, mu = P$dr + P$mu,
                       phi = P$phi, tau = P$tau, model = "k_dr_k0")
        else get_rcycle(k = P$k, k0 = P$k0, dr = P$dr, mu = P$mu,
                        phi = P$phi, tau = P$tau, model = m)
        ## the mean over 4096 equispaced times of a sum of fewer
        ## harmonics is its constant term
        t <- (0:4095)/4096*P$tau
        for ( sp in c("normal", "cauchy") ) {
            b <- get_rorbit(t, k = P$k, k0 = P$k0, dr = P$dr, mu = P$mu,
                            phi = P$phi, tau = P$tau, model = m,
                            spread = sp, sigma = .05, alpha = .3)
            expect_lt(abs(mean(b)/cy$mean - 1), 1e-12, label = paste(m, sp))
        }
        w <- get_rorbit(t[1:50], k = P$k, k0 = P$k0, dr = P$dr, mu = P$mu,
                        phi = P$phi, tau = P$tau, model = m,
                        spread = "cauchy", alpha = 40)
        expect_lt(max(abs(w/cy$mean - 1)), 1e-12, label = m)
    }
})

test_that("T5: without kinetics the normal spread is Appendix M13.3", {
    ## model k with k = gamma and gamma*tau -> Inf: R -> the switch
    phi <- .4; sg <- .1; u <- seq(0, 1, length.out = 401)
    m13 <- rowSums(sapply(-3:3, function(j)
        pnorm((u + j)/sg) - pnorm((u - phi + j)/sg)))
    d <- sapply(c(100, 1000), function(gt)
        max(abs(get_rorbit(u, k = gt, gamma = gt, phi = phi, tau = 1,
                           model = "k", spread = "normal", sigma = sg) -
                m13)))
    expect_lt(d[2], .01)
    expect_gt(d[1]/d[2], 5)
})
