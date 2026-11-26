# rcycle (development version)

* New `get_rorbit()`: the periodic orbit of all models (`k`, `kb`, `dr`,
  `k_dr`, `k_dr_k0`) at any time, for cells in step or as the mean over
  a spread of cell phases (wrapped normal `sigma`, a fraction of the
  period, or wrapped Cauchy `alpha`, radians). The orbit's Fourier
  coefficients are closed-form (two exponential segments), and the spread
  multiplies them by the phases' characteristic function. For `k` and
  `kb` it equals `pwm_k(alpha)`; for the models with switched degradation
  it averages the cells' orbits, not the switch. `kb` is computed as
  `k_dr_k0` with `dr = 0` and growth rate `gamma`. Vignette `rcycle_math`,
  new section "Cells out of step" (Eq. 17-19). Tests:
  `test-orbit-spread.R` (deSolve, quadrature over phases, `pwm_k`, the
  mean, the limit without kinetics). No existing function changes.
* New model `kb`: pulsed transcription with a basal rate `k0` in the OFF
  phase and constant degradation, `dR/dt = kappa*k + (1-kappa)*k0 -
  (dr+mu)*R` (the README's TODO; the tempalloc time-share model, Appendix
  M5.1, M12.4). New ODE `pwmode_kb`; `"kb"` in `get_rcycle`, `get_rmean`,
  `get_ramp`, `get_rvar`, `get_rates`, `get_times` and `get_pmean`.
  `get_rates` and `get_times` always use the exact orbit for it (it has no
  closed form among the `*_nogrowth` functions); its regimes are `k0 < k`
  (normal) and `k0 > k`. It was computed before as `k_dr_k0` with
  `dr = 0` and `mu = gamma`, which still works and gives the same numbers.
  Tests: `test-kb.R`.
* `pwm_k(alpha)` (and the internal `pw_fourier`) documented as a spread of
  cell phases: damping the n-th harmonic by `exp(-alpha*n)` is the mean
  over cells whose phases follow a wrapped Cauchy distribution with scale
  `alpha` (radians), exact for models `k` and `kb`; same circular standard
  deviation as a wrapped normal of SD `sigma` (fraction of the period) at
  `alpha = 2*pi^2*sigma^2`. Vignette `rcycle_math`, new section "A spread
  of cell phases". Test: `test-phase-spread.R`.
* The help of `get_rcycle` says that models `k` and `k_dr` ignore `k0`.
  No results change.

* `get_rates()`, models `kb` and `k_dr_k0` (with growth): data whose
  trough lies below what the model reaches without a basal rate now give
  a negative `k0`, as `get_rates_nogrowth()` does for `k_dr_k0`, instead
  of `NA`. In the normal regime a `q = k0/k` below 0 follows directly
  from `Rmin/R`, since the trough and the mean are linear in it. This
  also fixes `k0 = 0`, and often a small `k0`, which gave `NA`: their
  root lay on or next to the edge of `q >= 0`, where the grid that
  brackets the roots had no finite neighbour. Of 1022 exact orbits of
  `k_dr_k0` with `k0/k` from -0.05 to 1, none is `NA` now; before, all
  302 with `k0 < 0`, all 144 with `k0 = 0`, and 104 of 144 at
  `k0/k = 0.001`, 63 at 0.01 and 7 at 0.1. Of 800 orbits of `kb`
  (`k0/k < 1`, `gamma*tau < 100`) none; before, all 272 with `k0 < 0`,
  and 132, 99 and 47 of 132 at 0, 0.001 and 0.01. Values found before
  are unchanged. Test in `test-rates-growth.R`.

* `get_rates()`: new argument `k0.negative` (models `kb`, `k_dr_k0`,
  with and without growth). By default a negative `k0` is returned with a
  warning that counts them; `k0.negative = FALSE` returns `NA` for `k`,
  `dr` and `k0` there instead. Rounding around an exact `k0 = 0`
  (`k0 > -sqrt(.Machine$double.eps)*k`) neither warns nor becomes `NA`.
  Values do not change. Callers that loop over many genes see one warning
  per call.

# rcycle 0.1.0

First tagged release, to be archived on Zenodo so that work using
rcycle can cite a fixed version.

* New vignette `rcycle_math` ("rcycle: the math"): derivations of the
  pulse width-modulated transcription models (`pwmode_k`, `pwmode_dr`,
  `pwmode_k_dr`, `pwmode_k_dr_k0`), the exact periodic steady state with
  dilution in both phases (`get_rcycle`, `get_rmean`, `get_ramp`), the
  closed forms without dilution in the ON phase (`get_*_nogrowth`), the
  inversions to rates and times (`get_rates`, `get_times`, `get_tau`,
  `root_*`) and when they are unique, the orbit variance (`get_rvar`),
  the protein mean (`get_pmean`), the pseudophase (`get_pseudophase`),
  the division phase (`division_phase`, `cohort_states`) and the ERA age
  (`era_age`, `era_fraction`); each result with the test that checks the
  code against it, and the differences from the tempalloc manuscript's
  Appendix.
* New tests: `test-roots.R` (uniqueness of the closed-form inversions),
  `test-pmean-ode.R` (`get_pmean` against the protein ODE),
  `test-pseudophase.R` (`get_pseudophase` on cosine cohort profiles);
  `test-rates.R` now checks that `get_rates` and `get_times` recover
  each other's inputs (it was a placeholder that always failed).
* Fixes found while writing the vignette (no tempalloc or pwm script
  called the changed code):
  - `pwm_k()`: `k0` is now the basal rate in the OFF phase, as in
    `pwmode_k_dr_k0()` and `get_rcycle()` (mean
    `(phi*k + (1-phi)*k0)/gamma`); it was added in both phases. Results
    with `k0 = 0` are unchanged. Test: `test-pwm-k.R`.
  - `get_pmean()`: new `p.model = "on"`, translation in the ON phase of
    transcription, exact from the orbit; `"phi"` is documented as the
    approximation it is (`phip*R`, translation uncorrelated with R).
  - `get_rcycle()` help: in the ON phase R relaxes towards `k/gamma` for
    model `"k"`, not `k/mu`.
* License: MIT.
* `phase_time` vignette builds from the package alone: 2000 cells of
  Jackson et al. 2020 in YPD, cohort genes only, as
  `data(jackson20_ypd)`; the analyses of all 11 media and of
  Nadal-Ribelles et al. 2025 moved out of the package with their
  scripts (formerly `inst/scripts/*phasetime*.R`). The vignettes and
  tests no longer read files from the author's machine.
* ERA help pages (`era_age`, `era_fraction`, `era_duration`,
  `phase_time`): assumptions and reference.
* `get_rvar()`: exact variance (or CV^2) of the periodic orbit over a
  random phase (2026-11-15).
* Division-cycle phase in time: `division_phase()`, `cohort_states()`,
  `phase_time()`, `era_age()`, `era_fraction()`, `era_duration()`,
  landmarks, durations and their confidence intervals, per-cell quality
  (2026-10); see the `phase_time` vignette and `ROADMAP.md`.
* Exact solutions with dilution in both phases (`get_rcycle`,
  `get_rmean`, `get_ramp`, `get_rates`, `get_times`); the earlier closed
  forms are kept as `get_*_nogrowth` (2026-09).
  **This changes results for a growth rate `mu > 0`.** Before, these
  functions had no loss at all in the ON phase of the models with
  phase-switched degradation (`dr`, `k_dr`, `k_dr_k0`). Now dilution
  `mu` acts in both phases, with `dr` the degradation rate and
  `gamma = dr + mu` the total loss in the OFF phase. At the
  conditions of the yeast respiratory oscillation the old means were
  2-14% higher than those of the `pwmode_*` ODEs, so `get_rmean`,
  `get_ramp`, `get_rates` and `get_times` give different values for
  these models when `mu > 0`. The means agree for `mu = 0` or missing,
  and for model `k`. Code that needs the old values calls
  `get_*_nogrowth`.
* PWM transcription models and their analytic solutions (December 2025
  to January 2026); pseudophase of cyclic transcription from
  single-cell snapshots (`get_pseudophase`, 2024-2025).
