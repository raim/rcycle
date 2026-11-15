## get_pmean against numerical integration of the protein ODE
## dP/dt = rho*l*kappa_P*R - (mu + dp)*P, driven by the PWM transcript
## model pwmode_k_dr_k0 (rcycle_math vignette, Eq. 14). p.model = "on"
## (translation in the transcription ON phase) added 2026-11-15.

library(testthat)
library(rcycle)

## mean protein over the last 10 of 60 periods; translation constant
## (tr = "const"), in the transcription ON phase ("on"), or none
prot_ode <- function(p, tr = c("const", "on")) {
    tr <- match.arg(tr)
    hocf <- function(t) as.numeric(((t/p$tau) %% 1) < p$phi - 1e-9)
    f <- function(t, y, parms, hocf) {
        kap <- hocf(t)
        with(as.list(c(y, parms)), {
            dR <- kap*k + (1 - kap)*k0 - ((1 - kap)*dr + mu)*R
            tp <- if ( tr == "on" ) kap else 1
            dP <- tp*rho*l*R - (mu + dp)*P
            list(c(dR, dP))
        })
    }
    times <- seq(0, 60*p$tau, length.out = 60*1000 + 1)
    out <- deSolve::ode(c(R = 0, P = 0), times, f,
                        unlist(p[c("k", "k0", "dr", "mu", "rho", "l",
                                   "dp")]),
                        hocf = hocf, method = "rk4")
    last <- times > 50*p$tau
    c(R = mean(out[last, "R"]), P = mean(out[last, "P"]))
}

P <- list(k = 10, k0 = 1, dr = 1.5, mu = .1, phi = .4, tau = 2,
          rho = 5, l = .2, dp = .05)

test_that("get_pmean equals the protein ODE for constant translation", {
    skip_if_not_installed("deSolve")
    num <- prot_ode(P, "const")
    ana <- get_pmean(rho = P$rho, l = P$l, dp = P$dp, mu = P$mu,
                     phi = P$phi, k = P$k, k0 = P$k0, dr = P$dr,
                     tau = P$tau, r.model = "k_dr_k0", p.model = "const")
    expect_equal(ana, unname(num["P"]), tolerance = 1e-4)
    ## and from a given mean transcript
    expect_equal(get_pmean(R = num[["R"]], rho = P$rho, l = P$l,
                           dp = P$dp, mu = P$mu),
                 unname(num["P"]), tolerance = 1e-4)
})

test_that("get_pmean with translation in a phase is exact for constant R", {
    skip_if_not_installed("deSolve")
    ## k = k0, dr = 0: constant transcription and loss, R constant
    p <- modifyList(P, list(k = 4, k0 = 4, dr = 0, mu = .3))
    num <- prot_ode(p, "on")
    ana <- get_pmean(rho = p$rho, l = p$l, dp = p$dp, mu = p$mu,
                     phip = p$phi, phi = p$phi, k = p$k, k0 = p$k0,
                     dr = p$dr, tau = p$tau, r.model = "k_dr_k0",
                     p.model = "phi")
    expect_equal(ana, unname(num["P"]), tolerance = 1e-4)
    ## with R oscillating in phase with translation, the exact mean is
    ## rho*l*<kappa*R>/(mu + dp), <kappa*R> the ON integral of the orbit;
    ## the approximation phip*<R> is below it (documented, not a bug)
    num <- prot_ode(P, "on")
    cy <- get_rcycle(k = P$k, k0 = P$k0, dr = P$dr, mu = P$mu, phi = P$phi,
                     tau = P$tau, model = "k_dr_k0")
    ton <- P$phi*P$tau
    iA <- (1 - exp(-P$mu*ton))/P$mu
    onR <- (cy$R0*iA + P$k*(ton - iA)/P$mu)/P$tau
    expect_equal(P$rho*P$l*onR/(P$mu + P$dp), num[["P"]], tolerance = 1e-4)
    ana <- get_pmean(rho = P$rho, l = P$l, dp = P$dp, mu = P$mu,
                     phip = P$phi, phi = P$phi, k = P$k, k0 = P$k0,
                     dr = P$dr, tau = P$tau, r.model = "k_dr_k0",
                     p.model = "phi")
    expect_lt(ana, num[["P"]])
})

test_that("get_pmean with translation in the ON phase equals the ODE", {
    skip_if_not_installed("deSolve")
    num <- prot_ode(P, "on")
    for ( m in c("k_dr_k0", "k_dr", "dr", "k") ) {
        ana <- get_pmean(rho = P$rho, l = P$l, dp = P$dp, mu = P$mu,
                         phi = P$phi, k = P$k, k0 = P$k0, dr = P$dr,
                         tau = P$tau, r.model = m, p.model = "on")
        if ( m == "k_dr_k0" )
            expect_equal(ana, num[["P"]], tolerance = 1e-4)
        ## <kappa*R> is at most the whole mean
        expect_lt(ana, get_pmean(rho = P$rho, l = P$l, dp = P$dp,
                                 mu = P$mu, phi = P$phi, k = P$k,
                                 k0 = P$k0, dr = P$dr, tau = P$tau,
                                 r.model = m))
    }
    ## no loss in the ON phase (mu = 0): the small-loss branch
    a <- get_pmean(rho = 1, l = 1, dp = .1, mu = 0, phi = .3, k = 2,
                   dr = 1, tau = 2, r.model = "k_dr", p.model = "on")
    b <- get_pmean(rho = 1, l = 1, dp = .1, mu = 1e-7, phi = .3, k = 2,
                   dr = 1 - 1e-7, tau = 2, r.model = "k_dr", p.model = "on")
    expect_equal(a, b, tolerance = 1e-5)
})
