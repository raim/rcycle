### THE PERIODIC ORBIT AT ANY TIME, WITH A SPREAD OF CELL PHASES

#' Periodic orbit at any time, averaged over a spread of cell phases.
#'
#' The periodic steady state \eqn{R(t)} of the pulse width-modulated
#' models, at arbitrary times, for one cell or as the mean over cells whose
#' phases are spread around a common one. Each cell runs the same orbit
#' (two exponential segments, \code{\link{get_rcycle}}), shifted by its own
#' phase; the bulk is the orbit convolved with the distribution of the
#' shifts. The orbit's Fourier coefficients are closed-form, and the
#' convolution multiplies the \eqn{n}-th by the characteristic function of
#' the phases, \eqn{\rho_n}: \eqn{e^{-\alpha n}} for a wrapped Cauchy
#' distribution (scale \code{alpha}, radians; the damping of
#' \code{\link{pwm_k}}), \eqn{e^{-2\pi^2\sigma^2 n^2}} for a wrapped normal
#' (standard deviation \code{sigma}, a fraction of the period). Derived in
#' \code{vignette("rcycle_math")}, section "Cells out of step" (Eq. 17-19).
#'
#' For models \code{"k"} and \code{"kb"} (constant loss) the mean of the
#' cells' orbits is the orbit driven by the mean switch, and the result
#' equals \code{\link{pwm_k}} with \code{alpha} at its periodic state. For
#' the models with phase-switched degradation (\code{"dr"}, \code{"k_dr"},
#' \code{"k_dr_k0"}) it is not: the loss rate multiplies \eqn{R}, so the
#' orbits, not the switch, are averaged, which is what cells out of step
#' do.
#'
#' Model \code{"kb"} (constant loss with basal transcription \code{k0} in
#' the OFF phase) is computed as \code{"k_dr_k0"} with \code{dr = 0} and
#' growth rate \code{gamma}, for which \code{\link{get_rcycle}} is exact.
#' @param t times.
#' @param k transcription rate in the ON phase.
#' @param gamma total loss rate in the OFF phase, \code{dr + mu}; if
#' missing, calculated from \code{dr} and \code{mu}.
#' @param k0 basal transcription rate in the OFF phase (models \code{"kb"}
#' and \code{"k_dr_k0"}; ignored by the others).
#' @param dr degradation rate; used only to calculate a missing
#' \code{gamma}.
#' @param mu growth rate (dilution, both phases); if missing or \code{NA}, 0.
#' @param phi duty cycle, the fraction of the period in the ON phase.
#' @param tau period.
#' @param theta phase, in radians, at which the ON phase of a cell at the
#' centre of the spread starts (as \code{pwm_simple}); \code{pwm_k}'s
#' \code{theta} is the centre of the pulse, \code{theta + pi*phi}.
#' @param model one of \code{"k"}, \code{"kb"}, \code{"dr"}, \code{"k_dr"},
#' \code{"k_dr_k0"}.
#' @param spread \code{"none"} (one cell, or cells in step),
#' \code{"normal"} (wrapped normal, \code{sigma}) or \code{"cauchy"}
#' (wrapped Cauchy, \code{alpha}).
#' @param sigma standard deviation of the wrapped normal, as a fraction of
#' the period.
#' @param alpha scale of the wrapped Cauchy, in radians; the mean resultant
#' length of the phases is \code{exp(-alpha)}.
#' @param tol the Fourier sum stops at the first \eqn{n} with
#' \eqn{\rho_n/n^2 <} \code{tol}.
#' @param nmax maximal number of harmonics (a warning if reached).
#' @return numeric vector, the (mean) abundance at \code{t}.
#' @seealso \code{\link{get_rcycle}}, \code{\link{pwm_k}}
#' @examples
#' t <- seq(0, 2, length.out = 200)
#' plot(t, get_rorbit(t, k = 1, dr = 3, mu = .1, phi = .4, tau = 1,
#'                    model = "k_dr"), type = "l")
#' lines(t, get_rorbit(t, k = 1, dr = 3, mu = .1, phi = .4, tau = 1,
#'                     model = "k_dr", spread = "normal", sigma = .1),
#'       col = 2)
#' @export
get_rorbit <- function(t, k = 1, gamma, k0 = 0, dr, mu, phi, tau,
                       theta = 0,
                       model = c("k", "kb", "dr", "k_dr", "k_dr_k0"),
                       spread = c("none", "normal", "cauchy"),
                       sigma = 0, alpha = 0, tol = 1e-12, nmax = 1e5) {

    model <- match.arg(model)
    spread <- match.arg(spread)
    if ( missing(mu) ) mu <- 0
    if ( is.na(mu) ) mu <- 0
    if ( missing(gamma) ) gamma <- dr + mu
    if ( model %in% c("k", "k_dr") ) k0 <- 0
    if ( model == "dr" ) k0 <- k

    ## the segments: ON (loss lon) and OFF (input k0, loss gamma)
    lon <- if ( model %in% c("k", "kb") ) gamma else mu
    cy <- if ( model == "kb" )
        .pwm_cycle(k = k, k0 = k0, gamma = gamma, mu = gamma, phi = phi,
                   tau = tau, model = "k_dr_k0")
    else .pwm_cycle(k = k, k0 = k0, gamma = gamma, mu = mu, phi = phi,
                    tau = tau, model = model)
    R0 <- cy$R0; R1 <- cy$R1
    a <- phi*tau
    omega <- 2*pi/tau

    if ( spread == "none" || (spread == "normal" && sigma == 0) ||
         (spread == "cauchy" && alpha == 0) ) {
        ## exact: time since the ON start of the cell
        u <- (t - theta/omega) %% tau
        ## (1 - exp(-l*x))/l, stable for l -> 0
        f1 <- function(l, x) if ( !length(x) ) x else
            if ( l*max(x) < 1e-8 ) x - l*x^2/2 else -expm1(-l*x)/l
        on <- u < a
        R <- numeric(length(t))
        R[on] <- R0*exp(-lon*u[on]) + k*f1(lon, u[on])
        x <- u[!on] - a
        R[!on] <- R1*exp(-gamma*x) + k0*f1(gamma, x)
        return(R)
    }

    ## Fourier coefficients of the orbit (Eq. 17): for a segment with
    ## dR/dt = q - l*R from time s to s+T, integration by parts gives
    ## int R e^{-zt} dt = [R(s)e^{-zs} - R(s+T)e^{-z(s+T)}
    ##                     + q (e^{-zs} - e^{-z(s+T)})/z] / (l + z)
    rho <- function(n) if ( spread == "normal" )
        exp(-2*pi^2*sigma^2*n^2) else exp(-alpha*n)
    N <- 64
    while ( N < nmax && rho(N)/N^2 >= tol ) N <- 2*N
    n <- seq_len(min(N, nmax))
    n <- n[rho(n)/n^2 >= tol | n == 1]
    if ( max(n) >= nmax ) warning("nmax harmonics reached")
    z <- 1i*n*omega
    E <- exp(-z*a)
    ion <- (R0 - R1*E + k*(1 - E)/z)/(lon + z)
    ioff <- (R1*E - R0 - k0*(1 - E)/z)/(gamma + z)
    cn <- rho(n)*(ion + ioff)/tau

    ## the bulk (Eq. 19): c0 + 2 Re sum rho_n c_n e^{in(omega t - theta)}
    ph <- outer(omega*t - theta, n)
    cy$mean + 2*as.numeric(cos(ph) %*% Re(cn) - sin(ph) %*% Im(cn))
}
