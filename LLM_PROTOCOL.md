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

### 2026-11-19, Claude (Opus 5.5), session "LLM_PROTOCOL.md for genomeBrowser and segmenTools" (~/work/teaching/pwm): corrections to the entries of 2026-09-30, 2026-10-02 and 2026-10-30

Owner's request: "did you also do the comparison ... for rcycle?", then
"ok" to a dated correction entry. The entries above were checked
against git (messages, files) and against the session transcripts
(`~/.claude/projects/*/*.jsonl`): each of the 37 agent commits matches
the `git commit` command of exactly one session. The earlier entries
are left as written; this entry corrects them.

* **2026-09-30, "rcycle session: exact PWM functions, docs, package
  hygiene"** was two sessions, not one:
  * "pwm model" (`local_563dce80-e193-457e-9871-797e652b010d`, run from
    ~/work/teaching, Opus 5.5): the exact solutions with dilution in
    both phases, 1acefb1, a9dd2b9, 03fe985, 7791e4c, 1e6cdba, bb74857,
    2068073, 5ce6f55. The same session made the matching genomeBrowser
    commits (4039ca2 to 406f618; entry in genomeBrowser's
    LLM_PROTOCOL.md).
  * "rcycle package roxygen docs"
    (`local_e39201ec-6f47-4e27-bfa1-ec4ffd9de5cf`, run from
    ~/programs/rcycle, Opus 5.5): the docs and package hygiene,
    76a0118, a7949d9, 574de44, 4a74003, 0319649, e721549, 198905b,
    8c130d2, 1920721, 377b30d.
  * The file lists of the entry are right; 0319649 also changed
    `get_tau` (`inherits()`), which the entry gives under e721549 only.
* **2026-10-02, ce4cadb**: session "writing and coordination 3"
  (`local_b84512c0-c21d-4551-aad6-4e117103738e`, ~/work/teaching/pwm).
* **2026-10-30, "rcycle session: division-cycle phase in time"**:
  session "rcycle: phase durations via ergodic rate analysis"
  (`local_828dc249-006f-43dc-a09a-575337778856`, run from
  ~/programs/rcycle, Opus 5.5), started by the pwm session "Discuss and
  refine pseudophase-window figures"
  (`local_0cb9d1c3-7901-4896-b4f6-da5573742798`).
  * **Where ERA came from.** Not from the owner's chat: the brief that
    the starting session (an agent) wrote proposed `phase_time()` with
    the ERA age `T*(1-log2(2-F))`, and said the owner had added Kafri
    et al. 2013 to the PDF library for this. The rcycle session checked
    the formula against Kafri's Box 2, ran a pilot (G1 share rising with
    doubling time, Spearman +0.75 over 9 media) and asked; the owner
    chose "1 phase_time (ERA)", with per-cell quality, variability and
    geometry, in a question card (2026-10-30, 09:28). The pilot's trend
    was later found to come from misordered media (60d71ca: "the
    earlier +0.78 came from misordered media").
  * Not named in the entry: four exported plot functions,
    `plotPhasePlane`, `plotPhaseOrder`, `plotEra`, `plotAgeStates`
    (bfb345d, `R/plotphasetime.R`); `cohort_states` (c4adcee); in
    7111c0e, `project_cells`, `noise_states`, `split_counts`,
    `group_durations`, `age_profile`, and changes to existing code:
    `get_pseudophase` stores `log` and `row.means` for projection,
    `revert` also flips `lambda`; the phase_time vignette itself
    was created in 7111c0e (the entry gives it under 60d71ca, 0b978b3,
    bfb345d).
* **2026-11-15 (both) and 2026-11-18**: sessions and files as stated
  ("Fig. 4H bound ...": `local_6239b8d1`; "rcycle: math vignette ...":
  `local_3909ed04`; the protocol: `local_d1cdda14`).

### 2026-11-19, Claude (Opus 5.5), the same session: documentation, and vignettes that build without the owner's files

Owner's requests, after the check above: "fix the rcycle protocol and
docs"; on the vignette: "we should get rid of this dependency, and
move useful stuff based on the full jackson data elsewhere, where the
data lives (or to genomeBrowser), and add slim data (slim enough for
CRAN or bioconductor) to the package"; on "the closed forms of the
slides": "such notes should refer to a math vignette".

* Help pages (roxygen, `devtools::document()`): `get_rmean`,
  `get_rmean_nogrowth` refer to `vignette("rcycle_math")`, Eq. 9,
  instead of "the slides (`pwm_equ.md`)"; every exported function of
  `R/models.R` is already derived there. `rcycle_math.Rmd` no longer
  names `pwm_equ.md` either. `era_age`, `era_fraction`,
  `era_duration`, `phase_time`: the assumptions of ERA (balanced
  exponential growth, `T` the population doubling time, one path,
  two newborn cells at the origin, correct order and origin; size
  does not enter; asymmetric division) and Kafri et al. 2013 as
  reference (from tata.bib).
* NEWS.md: the change of September 2026 is now stated as one: for
  `mu > 0` the models with phase-switched degradation give different
  values (the old means were 2-14% above the ODEs at YRO conditions,
  1acefb1); `get_*_nogrowth` give the old ones.
* New data `jackson20_ypd` (`R/jackson20_ypd.R`, 0.79 MB): 2000 random
  cells (seed 1) of Jackson et al. 2020, YPD, counts of the 3162
  cohort genes only, total counts, cohort lists, growth rate; made by
  `data-raw/jackson20_ypd.R` (build-ignored) from the owner's extract
  `~/work/teaching/pwm/scmw/jackson20.rda`.
* `vignettes/phase_time.Rmd` rewritten on it: the step-by-step figure,
  the Methods (unchanged text) and the YPD sections, computed in the
  vignette; its own `phase_time.bib` (Hastie1989, Jackson2020,
  Kafri2013, Spellman1998, verbatim from tata.bib). The 11-media,
  growth-cohort and Nadal-Ribelles sections and their scripts
  (`inst/scripts/jackson20_phasetime.R`, `nadal25_phasetime.R`,
  `phasetime_utils.R`, removed here) moved to genomeBrowser
  `data/yeast/phasetime/` (entry there). No tempalloc, pwm or
  genomeBrowser script sourced them (grep).
* `vignettes/rcycle.Rmd` and the scripts it runs (`li06_pca.R`,
  `li06_plot.R`, `simulate_pca.R`): no more `source()` of
  `~/programs/rcycle/R/*.R` or `/home/raim/...` paths; scripts via
  `system.file()`, its own `rcycle.bib` (Alter2000, Macosko2015,
  Schwabe2020). `tests/testthat/test-ramp.R`, `test-rmean.R`: no more
  `source()` of the owner's `R/models.R` (and an unused `out.path`).
* DESCRIPTION: RSpectra in Suggests (used by the li06 scripts),
  devtools no longer (no longer used), `Depends: R (>= 3.5.0)` (the
  saved data need it). `.Rbuildignore`: `data-raw`,
  `vignettes/phase_time.html`.

Verified:

* `devtools::test()`: all pass.
* R CMD build and R CMD check --no-manual (R 4.3.3) of a copy of the
  tracked and new files only, with `HOME` set to an empty folder so
  that no `~/` path could be read: all three vignettes build and
  re-build, tests and examples OK; 0 errors, 0 warnings, 1 NOTE
  (installed size 8.4 MB: doc 5.2 MB, of which rcycle.html 4.7 MB;
  data 2.7 MB).
* The moved report renders from genomeBrowser (output to a scratch
  folder).

Open:

* For CRAN or Bioconductor the package is still too large: the
  tarball is 6.9 MB (CRAN's limit is 5 MB), mostly `rcycle.html` (62
  plots) and `li06_data.rda` (2.0 MB); not changed.
* `CLAUDE.md`'s "Checking" section still says `phase_time.Rmd` and
  `rcycle.Rmd` build only on the owner's machine; not edited without
  the owner's word. `ROADMAP.md` still names the moved scripts by
  their old paths.
* The vignette's YPD numbers are from 2000 of 11037 cells and differ
  from the full-data ones in the moved report.

### 2026-11-19, Claude (Opus 5.5), the same session: `rcycle.Rmd` slimmed, the full plot sets to teaching

Owner's request: "we need to clean out the many plots. perhaps we can
move some to a new rcycle project in teaching", then "Yes, as
proposed" (keep the basics and the processing of `get_pseudophase`,
move the rest).

* `inst/scripts/simulate_pca.R`: `sim.rows`, `proc.rows` select the
  data and processing variants; all by default, as before.
* `vignettes/rcycle.Rmd`: the simulation for two data variants
  (regular; random means, amplitudes and phases) with the processing
  of `get_pseudophase` (row centering, column scaling), with a
  paragraph saying so; the eight `li06_plot.R` figures replaced by one
  two-panel figure, eigen vs prcomp loadings and eigenvalues vs PC
  variances (the rest of `li06_plot.R` repeated the earlier sections or
  compared further variants). 62 figures and 4.7 MB of HTML down to 13
  and 0.97 MB.
* The full sets are rendered by `~/work/teaching/rcycle/pca_explorations.Rmd`
  (new teaching project with its own ROADMAP.md), which sources the
  installed package scripts.

Verified: both documents rendered against the changed package
installed into a scratch library: the vignette with 13 figures, the
teaching report with all 56 moved ones (8 + 48). R CMD build and
R CMD check --no-manual of a clean copy with `HOME` set to an empty
folder: Status OK (no NOTE; the installed-size NOTE is gone), tarball
4.1 MB.

### 2026-11-22, Claude (Opus 5.5), pwm session (`~/work/teaching/pwm`, tempalloc revision): model `kb` and `alpha` as a phase spread

Owner's request, after an evaluation of rcycle's models for the pwm
example-gene simulations: "Draft them" (basal transcription for model
`k`; `pwm_k`'s `alpha` documented as a spread of cell phases).

* Drafted in a scratch clone and handed over as a patch
  (`~/work/teaching/rcycle/draft_kb_alpha_20261122.patch`), applied on
  the owner's word; this entry is part of the patch.
* `R/models.R`: new `pwmode_kb`; model `"kb"` (the README's TODO) in
  `get_rcycle`/`.pwm_cycle` (ON-phase loss `gamma`, as for `"k"`),
  `get_rmean`, `get_ramp`, `get_rvar`, `.pwm_on_mean`/`get_pmean`,
  `get_rates` (exact orbit always, regime boundary `q = 1`) and
  `get_times`. Documentation of `alpha` in `pwm_k` and `pw_fourier`;
  `k0` documentation of `get_rcycle` (ignored by `k` and `k_dr`) and of
  the `*_nogrowth` closed forms (their own `@param k0`). `man/`,
  `NAMESPACE` by `devtools::document()`.
* `vignettes/rcycle_math.Rmd`: `kb` in Eq. 1 and the model table, Eq. 1b
  (`k0/gamma` plus model `k` with ON rate `k - k0`) with a check chunk;
  the `kb` inversion, with a check that
  `(R - Rmin)/(Rmax - Rmin)` runs monotonically in `gamma*tau` from 1/2
  to `phi` (so `dr` is unique) and a round trip; new section "A spread
  of cell phases" (Eq. 13b) with a quadrature check; the manuscript
  table (`kb`; `alpha` against Appendix M13.3).
* Callers checked before the change (rule 4): tempalloc `R/`, teaching
  `pwm/`, genomeBrowser `data/`, ChemostatData `src/`. No call passes
  `model = "kb"`; calls with model `"k"` pass `k0` = 0 or `NA`
  (`clusterTranscriptomes_simulations.R`, `d6_slopes.R`); constant loss
  with basal is called as `k_dr_k0` with `dr = 0` (`snapshot_bound_lib.R`),
  which is unchanged. Nothing existing returns a different value.
* A warning for a nonzero `k0` with models `k` and `k_dr` was drafted and
  dropped: the package's own tests pass one parameter set, `k0`
  included, to all models in loops (141 warnings in 7 test files).

Verified: `devtools::test()` 76 tests, 661 expectations, 0 failures,
0 warnings (new: `test-kb.R`, `kb` against `deSolve` integration of
`pwmode_kb`, against `k_dr_k0` with `dr = 0`, inversion round trips with
and without growth and in the reversed regime; `test-phase-spread.R`,
`pwm_k(alpha)` against a 2000-point quadrature over wrapped-Cauchy
phase shifts, relative difference below 1e-8, for `alpha` 0.2, 0.6, 1.5
and `k0` 0, 0.5). `rcycle_math.Rmd` rendered against the draft
(`pkgload::load_all`), all `ok()` checks passing. Not run: R CMD check.
Open: a phase spread for the models with phase-switched degradation
(average the cells' orbits, not the switch) and a wrapped normal
`sigma` beside `alpha`.

### 2026-11-22, Claude (Opus 5.5), pwm kinetic-models session (`~/work/teaching/pwm`, plan KM): `get_rorbit`

Owner's request (pwm `kinetic_models_plan.md`, analysis 1; owner: "Run
1 + 2 (fits)"): one rcycle function giving the periodic orbit of every
model at arbitrary times, with an optional spread of cell phases, to fit
YRO transcript series gene by gene with measured decay.

* New file `R/orbit.R`: `get_rorbit()` (exported; `man/get_rorbit.Rd`
  and `NAMESPACE` by `devtools::document()`). Without a spread it
  evaluates the two exponential segments of `.pwm_cycle`; with one, the
  closed-form Fourier coefficients of the orbit (by integration by parts,
  exact for any loss including `mu = 0`) times `exp(-alpha*n)` or
  `exp(-2*pi^2*sigma^2*n^2)`. `theta` is the ON start in radians, as
  `pwm_simple`. Model `"kb"` is passed to `.pwm_cycle` as `"k_dr_k0"` with
  `mu = gamma`, so it does not need the draft patch
  (`~/work/teaching/rcycle/draft_kb_alpha_20261122.patch`, not applied as
  of this entry) and still works after it.
* Kept apart from the draft patch on purpose: a new file, a new test
  file, the vignette section placed before "Phases from single-cell
  snapshots". `git apply --check` of the patch passes after these
  changes. If the patch is applied, its NEWS heading "rcycle (development
  version)" and this one should be merged, and its section "A spread of
  cell phases" (Eq. 13b, `pwm_k`'s `alpha` for `k` and `kb`) can point to
  this one for the other models.
* `vignettes/rcycle_math.Rmd`: new section "Cells out of step: the orbit
  with a spread of phases" (Eq. 17-19, the identity with `pwm_k` for `k`
  and `kb`, why it fails for switched loss, the limit without kinetics =
  tempalloc Appendix M13.3), one check chunk and one figure (five models,
  synchronous and smoothed; dashed the orbit driven by the smoothed
  switch). `NEWS.md` entry.
* No existing function changed; no caller affected.

Verified: `tests/testthat/test-orbit-spread.R` (T1-T5 of the pwm plan):
deSolve one phase at a time, max relative error 3e-12; quadrature over
wrapped-normal and wrapped-Cauchy phases (4000 points), below 1e-6
(4e-8 at rho_1 = 0.5); `pwm_k(alpha)` for `k` and `kb`, 4e-13; the mean
kept by any spread; the limit without kinetics 0.04 at gamma*tau = 100
and 0.004 at 1000. `devtools::test()`: all files pass. `rcycle_math.Rmd`
rendered with `pkgload::load_all` (all `ok()` checks pass). Not run:
R CMD check. Not committed (owner commits).

### 2026-11-23, Claude (Opus 5.5), pwm kinetic-models session (`~/work/teaching/pwm`, plan KM): `get_rates` returns a negative `k0`

Owner's request: after the `k0 = 0` fix was drafted
(`~/work/teaching/rcycle/draft_k0zero_20261123_on_kb.patch`, which left
data that need `k0 < 0` at `NA`) and the question "Should get_rates return a
negative k0 there, as the no-growth path does?", the owner answered "Yes,
draft that".

* Drafted in a scratch clone and handed over as a patch
  (`~/work/teaching/rcycle/draft_k0neg_20261123_on_kb.patch`, for the
  tree with `draft_kb_alpha_20261122_on_rorbit.patch` applied), applied
  on the owner's word; this entry is part of the patch. Model `kb` has
  the same edge and gets the same change. It **replaces** the `k0 = 0`
  patch and is not to be applied with it: with `q < 0` allowed,
  `f` is finite on both sides of the edge of `q >= 0`, and the boundary
  that patch added to the grid is not needed.
* The `NA` this also fixes: `get_rates(model = "k_dr_k0")` with growth,
  and `get_rates(model = "kb")`, gave `NA` for exact data with `k0 = 0`,
  and often for a small `k0`. For each `dr`, `qfit` matched `q = k0/k` to
  `Rmin/R` within `[0, gamma/mu)` (`kb`: `[0, 1)`);
  below the `dr` where `q = 0` gives `Rmin/R` no such `q` fits and `f`
  was `NA`, so a root on that edge (`k0 = 0`) or between it and the next
  grid point (200 points, `dr` steps of 12% for `lower = 1e-6`,
  `upper = 1e4`) had no finite neighbour and no sign change was seen.
* `R/models.R`, `get_rates`, `qfit`: in the normal regime, where `Rmin/R`
  at `q = 0` lies above the data's (`m`), `q < 0` is solved directly. The
  trough `R0` and the mean are linear in `q`, so from the orbits at
  `q = 0` and 1, `q = (m*mean(0) - R0(0))/(R0(1) - R0(0) - m*(mean(1) -
  mean(0)))`, the one root of the monotone `Rmin/R - m`, with
  `R0 = m*mean > 0` there; `NA` if `m <= 0`. Where `q = 0` lies at or
  below the data's `Rmin/R`, the root search over `q >= 0` is unchanged.
  A first draft searched `[qz, 0]` (`qz` where the trough reaches 0) by
  `uniroot`, with the same results (within 1e-10 for `k_dr_k0`, 2e-9
  for `kb`, and 1e-4 in `kb`'s saturated orbits below), but at about
  twice the time per gene. Help of `get_rates` (details, value);
  `man/get_rates.Rd` by `devtools::document()`. `NEWS.md` entry.
* Behaviour: data with a deeper trough than the model reaches without a
  basal rate get a negative `k0` that reproduces them, instead of `NA`,
  as `get_rates_nogrowth` does for `k_dr_k0` (`get_basal`); `k0 = 0` and
  small `k0` are found; exact data with `k0 = 0` give `|k0| < 5e-12`,
  of either sign. Values found before are unchanged, exactly. Still `NA`:
  data with `Rmin <= 0` (the closed form returns a value there), and data
  that no `dr` and `k0` reproduce (most of the orbits whose trough was
  lowered by 5% of the amplitude; the closed form gives `NA` in the same
  rows).
* For the owner: a negative `k0` is not small, and it comes with a lower
  `dr`. A `k0 = 0` orbit (`dr` 1, `tau` 2.3, `mu` 0.125, `phi` 0.4) whose
  trough is lowered by 2% of the amplitude gives `k0/k = -0.16` and
  `dr = 0.68`; without growth, `k0/k` from -0.10 to -0.43 over eight
  such orbits (the closed form's values). With noise, about half of the
  genes without a basal rate fall on that side; they now give a negative
  `k0` and a lower `dr` where they gave `NA`.
* Cost: 1.2-1.4 times the time of the unpatched package per gene (96
  exact orbits, `k0/k` 0 to 0.3: 3.2-3.7 s against 2.6 s), from two more
  orbits per grid point below the edge.
* Callers checked (rule 4): `get_rates` is called by
  `genomeBrowser/data/yeast/clusterTranscriptomes_simulations.R` (all
  four models with the data set's `mu`, so `k_dr_k0` takes the exact
  path). Its stored `k_dr_k0` rates would gain genes on a rerun, some
  with a negative `k0`; `get_times` takes them (checked: `phi` and `tau`
  come back exactly for `k0/k` down to -0.17), the consensus `k0` (row
  means, `na.rm`) then mixes signs, and its log-scale plot drops values
  at or below 0. Model `kb` is new with the `kb` patch and has no
  callers yet. `get_rates` is also called in teaching
  `pwm/d6_rates_mu.R` (exact `k_dr_k0`; rerun with this patch on
  2026-11-24, `d6/d6_rates_mu_k0neg*`: models `k`, `dr` and `k_dr`, and
  every `k_dr_k0` value found before, unchanged exactly; 1683 more of
  28416 gene and data set pairs solved, 12596 -> 14279, 1614 of them
  with `k0 < 0`, median `k0/k` -0.34, down to -3.4, and a much lower
  `dr`, median 0.35/h against 1.82/h for HOC and 0.55/h against 5.5/h
  for LOC; each reproduces its data within 1e-12) and
  `pwm/kinetic_models_minmax_check.R` (23 of 52 rows change: the
  `k0 = 0` rows are solved; in parts 2 and 4 the `NA` shares fall from
  0.08-0.54 to 0-0.31, and the medians move: with noise at 2.3 h and 10
  samples `dr` 1.37 -> 1.00 of the truth and `k0/k` 0.34 -> 0.14, with
  sparse samples `dr` down by up to 0.26, e.g. 0.95 -> 0.75; recorded in
  plan KM, `kinetic_models/minmax_check_k0neg.csv`). No call in
  tempalloc or elsewhere under `~/work` and `~/programs`.

Verified: new test in `tests/testthat/test-rates-growth.R`, for `kb` and
`k_dr_k0` (exact orbits for three `tau`, `mu`; `k0/k` -0.01 to 0.1,
leaving out `kb` at 7.5 h with -0.01, whose trough is below 0; 200 and
1000 grid points; a trough 2% of the amplitude below a `k0 = 0` orbit
gives a negative `k0` that reproduces the data; for `k_dr_k0` at `mu ->
0` the closed form's `k0` and `dr`); it fails on the unpatched package.
1152 exact orbits (`phi` 0.2-0.8, `tau` 1-20, `mu` 0.05-0.3, `dr` 0.1-5,
`k0/k` -0.05 to 1; 1022 with a positive trough): `NA` before all 302
with `k0 < 0`, all 144 with `k0 = 0`, 104 at 0.001, 63 at 0.01, 7 at
0.1, 0 at 1; after none, largest error 2e-8; where the unpatched package
found a value, the patched one gives the same value exactly, and where
the `k0 = 0` patch found one, within 1e-11. The same orbits with `Rmin`
lowered by 5% of the amplitude (712 with a positive trough): solved 55
before, 177 after (120 with `k0 < 0`), each reproducing the data's `a`
and `Rmin/R` within 1e-12. Against the closed form at `mu = 1e-9` (40
orbits with a positive trough, lowered by 2% and 10% of the amplitude):
`k0`, `dr` and `k` agree within 1e-8 where both solve, and both give
`NA` in the same 21. `kb`, the 800 exact orbits with `k0/k < 1` and
`gamma*tau < 100`: `NA` before all 272 with `k0 < 0`, and 132, 99, 47
and 0 of 132 at `k0/k` 0, 0.001, 0.01 and 0.1; after none, largest error
2e-7; values found before unchanged exactly. At `gamma*tau` 101-106 (`dr
= 5`, `tau = 20`) `kb`'s orbit saturates in both phases and `dr` is
hardly identifiable: of 48 exact orbits 20 are wrong before and after,
by the same values, and 4 are `NA` after, 10 before. With the trough
lowered by 5% of the amplitude (612 orbits with a positive trough,
outside saturation): solved 275 before, 318 after (43 with `k0 < 0`),
each reproducing the data within 1e-12. `k_dr_k0` gives the same values
on this tree as on the one without `kb`, exactly. `devtools::test()`:
all files pass. Not run: R CMD check. Not committed (owner commits).

### 2026-11-26, Claude (Opus 5.5), pwm kinetic-models session (`~/work/teaching/pwm`, plan KM): drafts applied; `k0.negative` switch and warning

Owner's request: "please add the new function and implement the
patches", and for negative `k0` "add both a switch and a warning".

* `get_rorbit()` (entry of 2026-11-22) is part of this change set.
* Applied, in this order, on top of it:
  `~/work/teaching/rcycle/draft_kb_alpha_20261122_on_rorbit.patch`
  (model `kb`, `alpha` as a phase spread; entry of 2026-11-22) and
  `draft_k0neg_20261123_on_kb.patch` (negative `k0`; entry of
  2026-11-23). The `k0 = 0` patches are superseded and not applied.
* `R/models.R`: `get_rates(k0.negative = TRUE)` and the helper
  `.k0_negative()`, applied on both the growth and the no-growth path.
  Default: negative `k0` returned with one warning per call ("n of m
  solutions have k0 < 0, outside the model"); `FALSE`: `k`, `dr`, `k0`
  set to `NA` there. Threshold `k0 < -sqrt(.Machine$double.eps)*k`, so
  rounding around an exact `k0 = 0` counts as 0. No value changes.
  `man/get_rates.Rd` by `devtools::document()`; NEWS.
* Callers (rule 4): `get_rates` is called with `kb`/`k_dr_k0` by
  genomeBrowser `clusterTranscriptomes_simulations.R` and by pwm
  `d6_rates_mu.R`, `kinetic_models_shape.R`, `chin12_limits_stored.R`
  (`kinetic_models_minmax_check.R` suppresses warnings). With the
  default they get the negative `k0` that the 2026-11-23 patch already
  returns, plus a warning; none relied on `NA` for these genes except
  by dropping them. Not rerun here.

Verified: `tests/testthat/test-rates-growth.R` now checks, for `kb` and
`k_dr_k0` on the exact orbits with `k0/k` -0.01 to 0.1 (three `tau`,
`mu`; 200 and 1000 grid points), that the warning comes exactly for
`k0 < 0` (not for `k0 = 0`), and that `k0.negative = FALSE` is silent
and gives `NA` exactly there; the 2% trough and the `mu -> 0` cases
expect the warning; the switch also without growth. `devtools::test()`
(1266 pass, 0 warnings) and `rcycle_math.Rmd` (renders, all checks pass). Not run: R CMD check. Not
committed (owner commits).
