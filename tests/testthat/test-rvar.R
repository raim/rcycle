## get_rvar: the exact variance of the periodic orbit over a random phase,
## against numerical integration of get_rcycle's orbit and the sawtooth
## limit. Added 2026-11-15 (Claude, pwm snapshot_bound_plan.md D4).

library(rcycle)
library(testthat)

orbit_cv2 <- function(k, k0, dr, mu, phi, tau, model, n = 2e5) {
    cy <- get_rcycle(k = k, k0 = k0, dr = dr, mu = mu, phi = phi, tau = tau,
                     model = model)
    g <- dr + mu
    lon <- if ( model == "k" ) g else mu
    if ( model == "dr" ) k0 <- k
    if ( model %in% c("k", "k_dr") ) k0 <- 0
    t <- (seq_len(n) - .5)/n*tau
    R <- ifelse(t < phi*tau, k/lon + (cy$R0 - k/lon)*exp(-lon*t),
                k0/g + (cy$R1 - k0/g)*exp(-g*(t - phi*tau)))
    mean((R - mean(R))^2)/mean(R)^2
}

test_that("get_rvar equals the numerically integrated orbit", {
    G <- expand.grid(model = c("k", "k_dr", "k_dr_k0", "dr"),
                     phi = c(.05, .2, .57, .95), tau = c(.01, .3, 2, 15),
                     stringsAsFactors = FALSE)
    for ( i in seq_len(nrow(G)) ) {
        a <- get_rvar(k = 1, k0 = .22, dr = 1.3, mu = .4, phi = G$phi[i],
                      tau = G$tau[i], model = G$model[i])
        b <- orbit_cv2(1, .22, 1.3, .4, G$phi[i], G$tau[i], G$model[i])
        expect_lt(abs(a - b)/b, 1e-7)
    }
})

test_that("get_rvar has the sawtooth limit for fast switching", {
    for ( p in c(.2, .5, .95) )
        expect_equal(get_rvar(gamma = 1, phi = p, tau = .01, model = "k"),
                     (1 - p)^2*.01^2/12, tolerance = 1e-4)
})

test_that("get_rvar: no loss in the ON phase and absolute variance", {
    ## mu = 0: model k_dr has no loss while ON (the l*T -> 0 branch)
    a <- get_rvar(k = 1, dr = 2, mu = 0, phi = .4, tau = 1, model = "k_dr")
    b <- orbit_cv2(1, 0, 2, 1e-9, .4, 1, "k_dr")
    expect_lt(abs(a - b)/b, 1e-6)
    m <- get_rmean(k = 3, gamma = 1, phi = .3, tau = 2, model = "k")
    expect_equal(get_rvar(k = 3, gamma = 1, phi = .3, tau = 2, model = "k",
                          relative = FALSE)/m^2,
                 get_rvar(k = 3, gamma = 1, phi = .3, tau = 2, model = "k"))
})
