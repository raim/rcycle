# rcycle — agent protocol

This repo is worked on by Claude Code and other coding agents
(ChatGPT/Codex, ...). `CLAUDE.md` and `AGENTS.md` are the same file
(`AGENTS.md` is a symlink), so the agents cannot drift on protocol.
Set up by the owner on 2026-11-18.

## What this repo is

An R package (`raim/rcycle` on GitHub, MIT license): exact periodic
solutions of pulse width-modulated (PWM) transcription models and their
inversions (`R/models.R`), pseudophases of cyclic transcription from
single-cell snapshots (`get_pseudophase`) and cell age by ergodic rate
analysis (`R/phasetime.R`, `R/division.R`). The math is derived in
`vignettes/rcycle_math.Rmd`, each result with its test.

## Orient yourself, in this order

1. `ROADMAP.md`: where the package is going, results so far.
2. `LLM_PROTOCOL.md`: what agents have already changed and why.
3. `README.md` (its TODO list), `NEWS.md`, `RELEASE.md`.

## Rules

1. **Log every change in `LLM_PROTOCOL.md`.** One entry per session
   that changes files, in the same commit, following the rules at the
   top of that file. Agent commits end with a `Co-Authored-By:` line.
2. **No push, tag, GitHub release or Zenodo deposit.** These are public
   and are the owner's steps (`RELEASE.md`). Commit only when asked.
3. **Math changes need a check against the ODE.** A new or changed
   exact function gets a test in `tests/testthat` against numerical
   integration (deSolve) or a known limit, and its derivation goes into
   `rcycle_math.Rmd`. Closed forms without dilution in the ON phase are
   `get_*_nogrowth`; the exact functions are the default.
4. **Behaviour changes need the owner's yes, and a look at the
   callers first.** rcycle is used by the PWM/tempalloc paper
   (`~/work/tempalloc`, scripts in `~/work/teaching/pwm`) and by the
   mammary/yeast scripts in `~/programs/genomeBrowser`. Grep them before
   changing what a function returns, and say in the commit what you
   found.
5. **Docs are roxygen.** Edit the `#'` comments in `R/`, then
   regenerate `man/` and `NAMESPACE` with `devtools::document()`;
   never edit `man/*.Rd` by hand.
6. **Do not commit generated files**: vignette PDFs and PNGs,
   `rcycle.html`, `pwm.R`, editor backups (`*~`), `.RData`. They are in
   `.Rbuildignore`; leave the owner's untracked files alone.

## Checking

```sh
Rscript -e 'devtools::test()'
R CMD build rcycle && R CMD check --no-manual rcycle_<version>.tar.gz
```

The build runs all vignettes: `phase_time.Rmd` needs
`~/work/teaching/pwm/scmw/jackson20.rda` and `rcycle.Rmd` sources files
from `~/programs/rcycle`, so they build only on this machine;
`R CMD build --no-build-vignettes` skips them.
