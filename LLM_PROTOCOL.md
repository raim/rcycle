# LLM protocol: automated additions to rcycle

A record of every change made to this repository by Claude Code or any
other coding agent (ChatGPT/Codex, ...). `ROADMAP.md` says where the
package is going; this file says which parts of it a machine wrote, on
whose request, and how it was checked. Started 2026-11-18.

## Rules for agents

* **Append an entry for every session that changes files here**, in
  the same commit as the change (or the last commit of the session).
  Newest entries at the bottom. Never rewrite or delete earlier
  entries; correct them with a new, dated entry that names the old one.
* An entry gives: date, agent and model, the session (title and, if
  known, the directory it ran from), what the owner asked for, what
  changed (commits, files, functions), how it was verified (tests, ODE
  integration, R CMD check, ...) and what is left open or unverified.
* Changes the owner made by hand do not go here. Mixed commits do,
  with the agent's part named.
* Commit messages of agent commits end with a `Co-Authored-By:` line;
  `git log --grep='Co-Authored-By: Claude'` lists them. This file adds
  the why and the checks that the log does not hold.

## Entries

### 2026-09-30, Claude (Opus), rcycle session: exact PWM functions, docs, package hygiene

Owner's request: exact periodic-state functions for the pwmode ODEs
with dilution in both phases; review and document the package.

* Exact steady state, amplitude, mean, rate and time inversions with
  dilution in both phases (`get_rmean_exact`, then the exact versions
  made the default; closed forms kept as `get_*_nogrowth`), commits
  1acefb1, 03fe985, 7791e4c, bb74857, 1e6cdba, 5ce6f55, 2068073.
* Bug fixes with tests: four `get_*` bugs (a9dd2b9); review fixes in
  `*_nogrowth`, `evaluate_order`, `get_cohorts`, `cohort2clustering`,
  `center_phase` (a7949d9, test-review-fixes.R); `arrows.phases`
  cohort lookup (574de44, test-arrows-phases.R).
* roxygen documentation of all exported functions (76a0118).
* Package hygiene: DESCRIPTION Imports/Suggests, `segmenTools::`
  calls (4a74003); `.Rbuildignore` (0319649); `inherits()` for
  try-errors (0319649, e721549); `plotPC` argument (198905b); ASCII
  escapes in `show_morlet` (8c130d2).
* Removed: broken stubs `get_coherence`, `ccor` (1920721) and
  `CorCircularRad` (377b30d), after checking for callers in rcycle and
  the genomeBrowser mammary/yeast scripts.

Verified: exact functions against numerical ODE integration (tests in
tests/testthat).

### 2026-10-02, Claude (Opus): README TODO for model kb

ce4cadb, at the owner's request: model kb (basal transcription in OFF,
constant degradation) noted as TODO; so far only in
`pwm/d6_kdrk0_fit.R`.

### 2026-10-30, Claude (Opus), rcycle session: division-cycle phase in time

Owner's request: time spent in each division-cycle phase from one
single-cell snapshot; plan agreed and recorded in `ROADMAP.md`.

* `phase_time` and ERA age (`era_age`, `era_fraction`,
  `era_duration`), landmarks, durations, per-cell quality, bootstrap,
  closed principal curve (7111c0e); `division_phase`, `duration_ci`,
  `time_weights`, `time_mean` (c4adcee); regularized `principal_phase`
  (ed29b6e); ERA under asymmetric division with test (b576ce6);
  `duration_ci.Rd` (e1afee0).
* phase_time vignette with Methods and figures; Jackson 2020 and
  Nadal-Ribelles 2025 scripts in inst/scripts (60d71ca, 0b978b3,
  bfb345d).
* ROADMAP.md results and plans (0b9666c, 43217f8, 9f1ab3c, 40e7578;
  40e7578 corrects an earlier circular +8% claim).

Verified: ERA under asymmetric division on the agent-based
mother/daughter simulation; angle vs principal curve by split-half
reproducibility and Cyclebase peak times (ed29b6e).

### 2026-11-15, Claude (Opus 5.5), pwm_paper session "Fig. 4H bound at the PWM shares with rcycle" (~/work/teaching/pwm)

Session started from the pwm_paper session (PWM roadmap and tempalloc
paper). Attribution confirmed by this session from its own transcript
(2026-11-18): 0195a5a is its only rcycle commit; it made no other
change to rcycle files.

Owner's request: recompute the Fig. 4H switching bound at the paper's
time shares (review round 3, P2, relayed by the parent session). The
orbit variance was first written in pwm `snapshot_bound_lib.R`, with
the owner to decide where it should live; the owner then said in
chat "put get_rvar in rcycle" (2026-11-15).

* 0195a5a: `get_rvar()` in `R/models.R`, after `get_ramp`: the
  variance (`relative = TRUE`: CV^2) of the periodic orbit over a
  uniformly random phase, i.e. what a snapshot of unsynchronised cells
  sees of a clock-like switch. Closed form from `get_rcycle`'s start
  values `R0`, `R1`: the integrals of R and R^2 over the two exponential
  segments. Models `k`, `dr`, `k_dr`, `k_dr_k0`, with the same loss
  rates per phase as `get_rcycle` (model `k` ignores `k0`, as
  `get_rcycle` does; basal transcription is `k_dr_k0` with dr = 0).
  Roxygen export (NAMESPACE), `man/get_rvar.Rd`,
  `tests/testthat/test-rvar.R`.
* Used outside rcycle: pwm `snapshot_bound_lib.R` (class wrappers,
  teaching dd77852) and tempalloc `R/plotSnapshotLimit.R` (eedb1cd:
  the exact clock curve of Fig. 4H, now Fig. 5C, replacing the
  simulated eta 0.1 curve).
* The installed rcycle in the owner's user library was updated with
  R CMD INSTALL --no-test-load; not a repository change.

Verified:

* `test-rvar.R`, 69 expectations: against numerical integration of
  the orbit (2e5 midpoints per period) on a grid of four models x four
  phi x four tau (0.01 to 15), relative error < 1e-7; the sawtooth
  limit (1-phi)^2 (gamma tau)^2/12 at gamma tau = 0.01 (tolerance
  1e-4); the branch without loss in the ON phase (`k_dr`, mu = 0,
  < 1e-6); `relative = FALSE` divided by the squared `get_rmean`
  equals `relative = TRUE`. Rerun 2026-11-18 on the current source
  (after 6d1a7bf): all pass.
* In pwm (snapshot_bound_plan.md, check V1, declared before the run):
  at phi = 0.5, floor + `get_rvar` lies within 25% of the simulated
  eta 0.1 switch at every grid point within a factor 3 of the real
  cells' value. Below about half an mRNA lifetime the simulated
  "clock-like" switch has 1.5-2x the exact clock's variance (its
  jitter, not the formula), which is why Fig. 4H was redrawn with
  the exact curve.

Open:

* At commit time only `test-rvar.R` was run, not the whole suite or
  R CMD check (the math-vignette session's check after 32d3556 covers
  it).
* The test integrates the segments from `get_rcycle`'s own `R0`, `R1`,
  so it checks the variance integral, not the orbit; the orbit is
  checked against deSolve only through its mean (`test-rmean-ode.R`).
  No direct test of `get_rvar` against a deSolve trajectory.
* The Rd cites the tempalloc manuscript's Eq. 5 and Appendix M21.1 for
  the random-switch counterpart; those numbers may change with the
  paper.

### 2026-11-15, Claude (Opus 5.5), pwm_paper session "rcycle: math vignette and a tagged release" (~/work/teaching/pwm)

Session started from the pwm_paper session (PWM roadmap and tempalloc
paper). Attribution confirmed by this session itself: the four commits
below are all of its rcycle commits (get_rvar, 0195a5a, is the Fig. 4H
session's).

Owner's request (relayed by the parent session): a vignette deriving
the PWM models (`pwmode_k`, `pwmode_dr`, `pwmode_k_dr`,
`pwmode_k_dr_k0`), `get_rcycle`, `get_rmean`, `get_ramp`, the
`get_*_nogrowth` closed forms, the inversions (`get_rates`,
`get_times`, `get_tau`, `root_*`) and when they are unique,
`get_rvar`, `get_pmean`, `get_pseudophase` (cite Alter 2000),
`division_phase`, `cohort_states`, `era_age`, `era_fraction`, in the
code's notation; name each result's function and test, add ODE tests
where none existed; report code/formula disagreements instead of
fixing them; README "Math" section; release preparation (version,
NEWS, CITATION.cff, written GitHub/Zenodo steps). Not to push, tag or
release, download nothing, not to edit the tempalloc paper or
Appendix. Later in chat: "use MIT license"; "suggest fixes to the
problems you found"; the owner's "Yes, apply them" (fixes 1-3, relayed
by the parent session); "fix the pseudophase help and the check NOTEs
too".

* 54ee6e2: `vignettes/rcycle_math.Rmd` (Eq. 1-16, with a comparison
  to the tempalloc Appendix's notation) and `rcycle_math.bib`
  (Alter2000, Kafri2013, copied verbatim from tata.bib); new tests
  `test-roots.R` (uniqueness of the root equations),
  `test-pmean-ode.R` (`get_pmean` against the protein ODE),
  `test-pseudophase.R` (cosine cohort profiles); `test-rates.R`: the
  always-failing placeholder replaced by `get_rates` <-> `get_times`
  round trips; README "Math" section; DESCRIPTION 0.1.0 with Title,
  Description, VignetteBuilder knitr, Suggests knitr, rmarkdown,
  bookdown; NEWS.md; CITATION.cff (no email); RELEASE.md (owner's
  steps); `.Rbuildignore`.
* 46764f3: MIT license (`usethis::use_mit_license`: LICENSE,
  LICENSE.md), CITATION.cff license, RELEASE.md step 1 dropped.
* 6d1a7bf, the three code/formula mismatches the vignette found, fixed
  after the owner's "Yes, apply them":
  1. `pwm_k` (Fourier solution) added `k0` in both phases (mean
     `(phi*k + k0)/gamma`), while `pwmode_k_dr_k0` and `get_rcycle`
     take `k0` as the OFF-phase rate. Now OFF-phase only:
     `rc <- (k*phi + k0*(1-phi))/gamma*(1-EGT)`,
     `rp <- 2*(k-k0)/pi*sm`. New `test-pwm-k.R`.
  2. `get_pmean(p.model = "phi")` uses `phip*<R>` for `<kappa_P R>`,
     which ignores the correlation of translation and transcript;
     with translation in the transcription ON phase the exact mean
     was 14% higher in the vignette example (k = 10, k0 = 1,
     dr = 1.5, mu = .1, phi = .4, tau = 2). "phi" kept and documented
     as an approximation; new exact `p.model = "on"` (internal
     `.pwm_on_mean()`, the ON-phase integral of the orbit);
     `match.arg` on `p.model`.
  3. `get_rcycle` help said the ON phase relaxes towards k/mu; it is
     k/gamma for model k.
* 32d3556: `get_pseudophase` help: theta is the cell's phase (up to
  shift and direction) only for cells spread evenly over the cycle,
  otherwise an ellipse that keeps only their order; roxygen
  `@importFrom graphics box matlines rect segments text` and
  `@importFrom stats median` (pre-existing plotting code); devtools
  in Suggests (`phase_time.Rmd`); `rcycle.Rmd` VignetteIndexEntry
  (was dpseg's title); regenerated NAMESPACE and man/.

Verified:

* Every formula in the vignette against the code; `ok()` chunks
  recompute the key results and stop the vignette build if code and
  formula disagree (periodic orbit, closed forms, inversions, root
  uniqueness, `get_rvar` sawtooth limit, `get_pmean` "on", ERA
  inverse, Appendix M5.1/M12.4 = `k_dr_k0` with dr = 0, mu = gamma,
  k0 = q*k, to machine precision). The orbit figure overlays the
  analytic orbit on an rk4 integration of the ODE.
* Uniqueness of the roots: proven by monotonicity in x = gamma*tau for
  `dr`, `k_dr`, `k_dr_k0`; for model `k` only checked numerically
  (`test-roots.R`).
* Fix 1: `pwm_k` with k0 against `pwmode_k_dr_k0` (dr = 0,
  mu = gamma) and its mean against `get_rmean` (`test-pwm-k.R`).
  Fix 2: `p.model = "on"` against the integrated protein ODE
  (`test-pmean-ode.R`).
* Callers before fixes 1-2 (grep of ~/work/tempalloc/R and
  ~/work/teaching/pwm, plus genomeBrowser and rcycle scripts): no
  tempalloc or pwm script calls `pwm_k` or `get_pmean`;
  `vignettes/plot_simulations.R` calls `pwm_k` with k0 = 0
  (unchanged); genomeBrowser `proteinHomeostasis.R`,
  `processThompson1980.R` and rcycle `plot_protein_homeostasis.R`
  use the default `p.model = "const"`, which is exact (unchanged).
  The paper uses `get_rvar` and `division_phase`/ERA, which depend
  only on the cells' order: no numerical change to any result.
* R CMD build and R CMD check --no-manual (R 4.3.3) after 32d3556:
  all tests and all three vignettes OK, 0 WARNINGs, 1 NOTE (installed
  size 7.9 MB).
* The installed rcycle in the owner's user library was updated with
  R CMD INSTALL (to render the vignettes); not a repository change.

Open:

* Push, tag and the GitHub/Zenodo release: owner's steps in
  RELEASE.md, not done by the agent. The paper should cite the
  version DOI once it exists.
* The size NOTE (rcycle.html 4.7 MB with 62 plots, li06_data.rda
  1.9 MB, already compressed): matters only for CRAN, not fixable
  without removing content.
* `get_pmean(p.model = "phi")` remains an approximation (documented).
* Uniqueness of `root_k` is numerical, not proven.
* Not in rcycle (vignette, Appendix comparison): the Appendix's
  measured duty cycle (M1.4), first-harmonic filter (M11),
  bulk-oriented angle (M16.1), random switch (M21.1, M21.5).

### 2026-11-18, Claude (Opus 5.5), rcycle session: this protocol

Owner's request: start a protocol of all automated additions. Created
this file from the git history (all commits with a Claude
`Co-Authored-By:` line, 1acefb1 to 32d3556) and added it to
`.Rbuildignore`. Also added `CLAUDE.md` (agent protocol, modelled on
`~/work/teaching/CLAUDE.md`) with `AGENTS.md` as a symlink to it, both
build-ignored. The session attributions of the 2026-09-30 to
2026-10-30 entries are inferred from the commit messages, not from
session transcripts.
