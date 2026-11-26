## Model kb (pwmode_kb): pulsed transcription with a basal rate k0 in the
## OFF phase and constant loss, dR/dt = kappa*k + (1-kappa)*k0 -
## (dr + mu)*R (the README's TODO; added 2026-11-22). Checked against
## numerical integration of pwmode_kb, against k_dr_k0 with dr = 0 and
## mu = gamma (how it was computed before it had a name), and by round
## trips through the inversions.

library(testthat)
library(rcycle)

## periodic steady state of pwmode_kb by numerical integration
ode_kb <- function(k, k0, dr, mu, phi, tau, nstep = 5000) {
    ncyc <- max(20, ceiling(40/((dr + mu)*tau)))
    hocf <- function(t) as.numeric(((t/tau) %% 1) < phi - 1e-9)
    times <- seq(0, ncyc*tau, length.out = ncyc*nstep + 1)
    out <- deSolve::ode(y = c(R = 0), times = times, func = pwmode_kb,
                        parms = c(k = k, k0 = k0, dr = dr, mu = mu),
                        hocf = hocf, method = "rk4")
    last <- which(times >= (ncyc - 1)*tau - tau/nstep/2)
    t <- out[last, "time"]; r <- out[last, "R"]
    c(Rmin = min(r), Rmax = max(r),
      mean = sum(diff(t)*(r[-1] + r[-length(r)])/2)/tau)
}

## k, k0, dr, mu, phi, tau; the last set is reversed (k0 > k)
PARS <- list(c(k = 10, k0 = 2, dr = 1, mu = 0.1, phi = 0.3, tau = 4),
             c(k = 10, k0 = 5, dr = 3, mu = 0.2, phi = 0.6, tau = 1),
             c(k = 2, k0 = 6, dr = 0.5, mu = 0.1, phi = 0.4, tau = 3))

cyc <- function(p, model = "kb", ...)
    get_rcycle(k = p[["k"]], k0 = p[["k0"]], dr = p[["dr"]], mu = p[["mu"]],
               phi = p[["phi"]], tau = p[["tau"]], model = model, ...)

test_that("get_rcycle for kb agrees with the ODE and with k_dr_k0, dr = 0", {
    skip_if_not_installed("deSolve")
    for ( p in PARS ) {
        g <- p[["dr"]] + p[["mu"]]
        cy <- cyc(p)
        num <- ode_kb(p[["k"]], p[["k0"]], p[["dr"]], p[["mu"]],
                      p[["phi"]], p[["tau"]])
        for ( v in c("Rmin", "Rmax", "mean") )
            expect_equal(cy[[v]], num[[v]], tolerance = 1e-3)
        ## the same as k_dr_k0 with dr = 0 and mu = gamma
        alt <- get_rcycle(k = p[["k"]], k0 = p[["k0"]], dr = 0, mu = g,
                          phi = p[["phi"]], tau = p[["tau"]],
                          model = "k_dr_k0")
        expect_equal(cy, alt, tolerance = 1e-12)
        ## k0/gamma plus model k with ON rate k - k0 (Eq. 1b)
        ck <- get_rcycle(k = p[["k"]] - p[["k0"]], gamma = g,
                         phi = p[["phi"]], tau = p[["tau"]], model = "k")
        for ( v in c("R0", "R1", "Rmin", "Rmax", "mean") )
            expect_equal(cy[[v]], p[["k0"]]/g + ck[[v]], tolerance = 1e-12)
        expect_equal(cy$mean,
                     (p[["phi"]]*p[["k"]] + (1 - p[["phi"]])*p[["k0"]])/g)
        ## get_rmean, get_ramp, get_rvar dispatch kb like k_dr_k0, dr = 0
        a1 <- c(get_rmean(k = p[["k"]], k0 = p[["k0"]], dr = p[["dr"]],
                          mu = p[["mu"]], phi = p[["phi"]], tau = p[["tau"]],
                          model = "kb"),
                get_ramp(k = p[["k"]], k0 = p[["k0"]], dr = p[["dr"]],
                         mu = p[["mu"]], phi = p[["phi"]], tau = p[["tau"]],
                         model = "kb"),
                get_rvar(k = p[["k"]], k0 = p[["k0"]], dr = p[["dr"]],
                         mu = p[["mu"]], phi = p[["phi"]], tau = p[["tau"]],
                         model = "kb"))
        a2 <- c(get_rmean(k = p[["k"]], k0 = p[["k0"]], dr = 0, mu = g,
                          phi = p[["phi"]], tau = p[["tau"]],
                          model = "k_dr_k0"),
                get_ramp(k = p[["k"]], k0 = p[["k0"]], dr = 0, mu = g,
                         phi = p[["phi"]], tau = p[["tau"]],
                         model = "k_dr_k0"),
                get_rvar(k = p[["k"]], k0 = p[["k0"]], dr = 0, mu = g,
                         phi = p[["phi"]], tau = p[["tau"]],
                         model = "k_dr_k0"))
        expect_equal(a1, a2, tolerance = 1e-12)
    }
    ## reversed: R falls during the ON phase
    cy <- cyc(PARS[[3]])
    expect_gt(cy$R0, cy$R1)
})

test_that("pwm_k with k0 is the time course of kb", {
    p <- PARS[[1]]; g <- p[["dr"]] + p[["mu"]]
    t <- 30*p[["tau"]] + seq(0, p[["tau"]], length.out = 4001)
    r <- pwm_k(t, R0 = 0, k = p[["k"]], k0 = p[["k0"]], gamma = g,
               phi = p[["phi"]], tau = p[["tau"]], N = 4000)$R
    cy <- cyc(p)
    expect_equal(min(r), cy$Rmin, tolerance = 1e-3)
    expect_equal(max(r), cy$Rmax, tolerance = 1e-3)
})

test_that("get_rates and get_times recover kb's rates and times", {
    for ( p in PARS[1:2] ) for ( mu in c(p[["mu"]], NA) ) {
        ## without growth (mu = NA) the data are made with mu = 0, and dr
        ## is the total loss rate
        p0 <- p; if ( is.na(mu) ) p0[["mu"]] <- 0
        cy <- cyc(p0)
        a <- (cy$Rmax - cy$Rmin)/cy$mean
        r <- get_rates("kb", a = a, R = cy$mean, Rmin = cy$Rmin,
                       phi = p[["phi"]], tau = p[["tau"]], mu = mu)
        expect_equal(unlist(r), p0[c("k", "dr", "k0")], tolerance = 1e-6)
        ## Rmax instead of Rmin
        r2 <- get_rates("kb", a = a, R = cy$mean, Rmax = cy$Rmax,
                        phi = p[["phi"]], tau = p[["tau"]], mu = mu)
        expect_equal(r2, r, tolerance = 1e-6)
        ## times, with k0 given and from Rmin
        tm <- get_times("kb", a = a, R = cy$mean, k = p0[["k"]],
                        k0 = p0[["k0"]], dr = p0[["dr"]], mu = mu)
        expect_equal(unlist(tm), p[c("phi", "tau")], tolerance = 1e-6)
        tm2 <- get_times("kb", a = a, R = cy$mean, Rmin = cy$Rmin,
                         k = p0[["k"]], dr = p0[["dr"]], mu = mu)
        expect_equal(tm2, tm, tolerance = 1e-6)
    }
})

test_that("get_rates for kb in the reversed regime", {
    p <- PARS[[3]]
    cy <- cyc(p)
    a <- (cy$Rmax - cy$Rmin)/cy$mean
    r <- get_rates("kb", a = a, R = cy$mean, Rmin = cy$Rmin, phi = p[["phi"]],
                   tau = p[["tau"]], mu = p[["mu"]], regime = "reversed")
    expect_equal(unlist(r), p[c("k", "dr", "k0")], tolerance = 1e-6)
    ## the normal regime has no solution for these data
    rn <- get_rates("kb", a = a, R = cy$mean, Rmin = cy$Rmin,
                    phi = p[["phi"]], tau = p[["tau"]], mu = p[["mu"]])
    expect_true(all(is.na(unlist(rn))))
})

test_that("models k and k_dr ignore k0; kb uses it", {
    a <- get_rcycle(k = 1, gamma = 2, phi = .3, tau = 1, model = "k")
    b <- get_rcycle(k = 1, k0 = .5, gamma = 2, phi = .3, tau = 1,
                    model = "k")
    expect_equal(b, a)
    expect_equal(get_rmean(k = 1, k0 = .5, gamma = 2, phi = .3, tau = 1,
                           model = "k"), .3/2)
    expect_equal(get_rmean(k = 1, k0 = .5, gamma = 2, phi = .3, tau = 1,
                           model = "kb"), (.3 + .7*.5)/2)
})
