## get_rates and get_times invert each other: rates and times give a
## periodic orbit (get_rcycle); its mean, amplitude and minimum give the
## rates back from the times (get_rates), and the times back from those
## rates (get_times). With and without growth, all four models.

library(rcycle)
library(testthat)

PARS <- list(c(k = 10, k0 = 2, dr = 1, mu = 0.1, phi = 0.3, tau = 4),
             c(k = 3, k0 = .5, dr = 2, mu = 0.3, phi = 0.6, tau = 1.5),
             c(k = 10, k0 = 2, dr = 1, mu = 0, phi = 0.3, tau = 4))

test_that("get_rates and get_times recover each other's inputs", {
    for ( p in PARS ) for ( mod in c("k", "dr", "k_dr", "k_dr_k0") ) {
        lab <- paste(mod, paste(names(p), p, sep = "=", collapse = " "))
        cy <- get_rcycle(k = p[["k"]], k0 = p[["k0"]], dr = p[["dr"]],
                         mu = p[["mu"]], phi = p[["phi"]], tau = p[["tau"]],
                         model = mod)
        a <- (cy$Rmax - cy$Rmin)/cy$mean
        rt <- get_rates(mod, a = a, R = cy$mean, Rmin = cy$Rmin,
                        phi = p[["phi"]], tau = p[["tau"]], mu = p[["mu"]])
        expect_equal(rt$k, p[["k"]], tolerance = 1e-5, label = lab)
        expect_equal(rt$dr, p[["dr"]], tolerance = 1e-5, label = lab)
        k0 <- if ( mod == "k_dr_k0" ) rt$k0 else NA
        if ( mod == "k_dr_k0" )
            expect_equal(k0, p[["k0"]], tolerance = 1e-5, label = lab)
        tm <- get_times(mod, a = a, R = cy$mean, Rmin = cy$Rmin, k = rt$k,
                        k0 = k0, dr = rt$dr, mu = p[["mu"]])
        expect_equal(tm$phi, p[["phi"]], tolerance = 1e-4, label = lab)
        expect_equal(tm$tau, p[["tau"]], tolerance = 1e-4, label = lab)
    }
})
