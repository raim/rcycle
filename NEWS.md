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
