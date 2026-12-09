# dev - working files that never ship

One job: hold what the package needs around it and CRAN must not get. `../.Rbuildignore` drops the whole folder (`^dev$`).

`../.gitignore` keeps everything here out of git except `CONTEXT.md` files: the scripts carry machine paths and the tarballs are build products. To track a file, add a `!dev/<path>` line to it.

| Folder | Job | Contract |
|---|---|---|
| `release/` | one folder per CRAN release: what was sent and what came back | [release/CONTEXT.md](release/CONTEXT.md) |
| `monte-carlo/` | simulation studies of the estimators | none yet, see below |
| `_archive/` | finished work kept for the record | none: nothing reads it |

`monte-carlo/` has no contract of its own yet: it holds two scripts from April 2026. Write its `CONTEXT.md` when the Monte Carlo study in `../ROADMAP.md` (item S5) starts, naming the designs, the command that runs them, where the results go and the check.

`_archive/review-2026-04/` is the review round of April 2026: the reviewers' test scripts and the editorial report.
