# release - one folder per CRAN release

One job: build, check and submit one version of the package to CRAN, and keep what was sent and what came back.

A release is a folder named for its version (`0.4.0/`). Its status is what it holds: a tarball means built, a submit script means sent, a CRAN log means CRAN answered.

## Inputs
- Working (this release): `../../DESCRIPTION`, `../../NEWS.md`, `../../cran-comments.md`
- Reference (every release): the previous release's folder, for its submit script and CRAN log

Do NOT load: `../_archive/`, older release folders, the tarballs.

## Process
Run from the repo root. In PowerShell write `R.exe` for `R`, which is an alias there.

1. If `NEWS.md` has no section for the version to release, stop and say so.
2. Set the version in `DESCRIPTION` and the top heading of `NEWS.md`, then run `Rscript -e "roxygen2::roxygenise()"`.
3. If a vignette changed, rebuild its copy in `inst/doc/`.
4. Rewrite `cran-comments.md` for this version: release summary, check results, test environments.
5. Build: `R CMD build .`, then move `metafrontier_<version>.tar.gz` into a new `dev/release/<version>/`.
6. Check the tarball: `R CMD check --as-cran --output=dev/release/<version> dev/release/<version>/metafrontier_<version>.tar.gz`.
7. Open a pull request to `main` and wait for its five check jobs.
8. Submit, only on the maintainer's word: copy the previous release's submit script into this folder, point it at the new tarball and run it. The maintainer confirms by the link CRAN emails.
9. Save CRAN's reply in the folder (as in `0.4.0/00details.log`). If CRAN asks for changes, fix them and start again at step 4 with a "Resubmission" section in `cran-comments.md`.

## Outputs
- `metafrontier_<version>.tar.gz`, the submit script and CRAN's log -> `<version>/`

## Check
Before step 8 the maintainer confirms three things: `R CMD check --as-cran` reports 0 errors, 0 warnings and 0 notes; the five check jobs on the pull request are green; the check takes under 10 minutes on Windows (CRAN returned 0.4.0 at 11 minutes).
