# Releasing rcycle with a Zenodo DOI

Steps for the package owner. They need the owner's GitHub and Zenodo
accounts, and a pushed tag is public, so none of them is done by an
agent. Prepared 2026-11-15 for version 0.1.0 (DESCRIPTION, NEWS.md,
CITATION.cff are bumped already).

1. **Pick a license** (DESCRIPTION still has the usethis placeholder,
   and `R CMD check` warns about it). In R, from the package directory:
   `usethis::use_mit_license()` or `usethis::use_gpl3_license()` (or
   another). Then add the matching SPDX id to `CITATION.cff`, e.g.
   `license: MIT` or `license: GPL-3.0-or-later`. Zenodo shows the
   license; without one, the code is "all rights reserved".
2. **Check the author name.** DESCRIPTION and CITATION.cff spell it
   `Machne`; the vignettes write `Machn&eacute;`. Change CITATION.cff
   (`family-names: Machné`) if the accent is wanted in the citation.
3. **Build and check** (from the parent directory):
   ```sh
   R CMD build rcycle
   R CMD check --no-manual rcycle_0.1.0.tar.gz
   ```
   `R CMD build` builds all three vignettes; `phase_time.Rmd` needs
   `~/work/teaching/pwm/scmw/jackson20.rda` and takes a few minutes,
   `rcycle.Rmd` sources files from `~/programs/rcycle`; neither builds
   on another machine. `R CMD build --no-build-vignettes` skips them.
4. **Commit and push** `main`.
5. **Connect Zenodo once**: log in at <https://zenodo.org> with GitHub,
   open *Account > GitHub*, and switch on `raim/rcycle`. This must be
   done **before** the release is published, or Zenodo does not see it.
6. **Tag and release**:
   ```sh
   git tag -a v0.1.0 -m "rcycle 0.1.0"
   git push origin v0.1.0
   gh release create v0.1.0 --title "rcycle 0.1.0" --notes-file NEWS.md
   ```
   (or *Releases > Draft a new release* on GitHub, choosing the tag).
   Zenodo archives the release and mints two DOIs: one for this
   version, and a concept DOI for all versions.
7. **Record the DOI**: add `doi: <concept DOI>` and
   `date-released: <YYYY-MM-DD>` to `CITATION.cff`, a DOI badge to
   README.md, and bump DESCRIPTION to `0.1.0.9000` for development;
   commit and push.
8. **Cite the version DOI** (not the concept DOI) in the tempalloc
   manuscript, so that the paper points at the code it used.
