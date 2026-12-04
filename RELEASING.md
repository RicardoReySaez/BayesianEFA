# Releasing BayesianEFA

## Version numbers and branches

`DESCRIPTION` records the R package version. `NEWS.md` records
user-visible changes. An annotated Git tag identifies the exact source
of a release.

| Stage                  | Branch | `DESCRIPTION` | Git tag  |
|:-----------------------|:-------|:--------------|:---------|
| Release candidate      | `dev`  | `0.2.0`       | None     |
| Released 0.2.0         | `main` | `0.2.0`       | `v0.2.0` |
| Next development cycle | `dev`  | `0.2.0.9000`  | None     |

Use patch versions (`0.2.1`) for fixes and minor versions (`0.3.0`) for
feature releases. During the 0.x series, a minor release can include
documented breaking changes. Published version tags are immutable: fixes
receive a new version and tag. Keep `main` as the released line and
`dev` as the integration branch. Prefer a pull request for each release.
An authorized maintainer can also merge a verified candidate directly
into an unprotected `main`, preserving the boundary with a merge commit.

Versioned releases under this process start with `v0.2.0`. Do not invent
a historical `v0.1.0` tag: first establish which commit or source
archive was actually distributed. The current `main` commit is not
automatically proof of that release source.

## 0.2.0 readiness review

Review snapshot: `dev` at `305771d`, 16 commits ahead of `main` at
`24c15ac`, with no commits behind (verified through the public GitHub
API on 2026-12-04). The scope is a minor release with breaking changes,
rather than a patch. Ordinal/categorical models remain outside this
release; `ordered = TRUE` is not implemented.

The latest [R CMD check
run](https://github.com/RicardoReySaez/BayesianEFA/actions/runs/43061746970)
passed on Windows, macOS, Linux R release and Linux oldrel-1. The Linux
R-devel job failed during `setup-r`, before package checks. The latest
[coverage
run](https://github.com/RicardoReySaez/BayesianEFA/actions/runs/43061747026)
also failed during R installation. Both reported `sudo` exit code 100
while the runners warned about migration to Ubuntu 26. The workflows now
pin Ubuntu 24.04; a fresh successful run is still required to confirm
the change resolves those failures. The website workflow also uses the
additional repositories declared for the optional backends.

CI installs stanli for sampling coverage, but omits the optional
compiled Stan interfaces from the general checks and website builds.
Those jobs do not run compiled-backend integration tests; run the opt-in
suite locally before release. Missing optional interfaces are allowed by
`_R_CHECK_FORCE_SUGGESTS_=false` in the check matrix. The macOS check
uses the standard `macos-26-intel` runner to avoid relying on the ARM
pool selected by `macos-latest`, which encountered provisioning queues
during this release. Earlier candidate checks also passed on ARM.

These are historical results for that commit, not validation of the
final release commit. Check the exact release candidate again before
merging.

Local verification on 2026-12-04 with R 4.5.0 and stanli 0.32.0: 1,637
expectations passed, with no test failures or test warnings. One opt-in
integration test for compiled backends was skipped. The migration
vignette renders successfully and the pkgdown website builds locally.
`R CMD check --as-cran --no-manual` completed with 0 errors, 0 warnings
and 2 notes: incoming submission metadata (development version and
optional backends available through `Additional_repositories`), and
inability to verify the current time. All documentation URLs passed
`urlchecker`. The PDF manual was not checked in this run. The CRAN
package link returned 404 and the incoming check identified a new
submission, so the README does not display a CRAN availability badge.

Release-candidate verification (`0.2.0`): the opt-in integration suite
also passed with cmdstanr and stanr available, covering MCMC, ADVI and
Pathfinder (60 expectations, no failures, warnings or skipped tests).
The full `R CMD check --as-cran`, including the PDF and HTML manuals,
completed with 0 errors, 0 warnings and 2 notes: incoming submission
metadata (new submission and optional backends from additional
repositories), and inability to verify the current time.

## Before opening the release pull request

Keep local experiments and future-feature plans out of the release
commit. Inspect `git status --short` and stage release files explicitly.

Run the complete test suite with a working stanli runtime. Distinguish
passing tests from tests skipped because a backend was unavailable.

Run the integration tests with stanli and the opt-in tests with cmdstanr
and stanr. Recheck adapters after dependency updates.

Build and check the package with its vignettes using
`--as-cran --no-manual`. Explain the remaining notes.

Check the PDF manual and repeat checks on the final `0.2.0` candidate.

Build the pkgdown website and inspect the tutorials, migration guide,
NEWS and function reference.

Confirm R-CMD-check and coverage CI pass on the release candidate,
including Linux R-devel; do not infer success from older commits.

Review the changed priors and fit structure in NEWS and the migration
vignette. Preserve the 0.1.0 release notes as history.

From the package root, with development dependencies installed:

``` r

# Only needed if sampling examples or their sources have changed:
source("vignettes/precompile.R")

devtools::test(stop_on_failure = TRUE)
devtools::check(args = "--as-cran")
pkgdown::build_site()
```

The sampling tutorials are precomputed from `vignettes/*.Rmd.orig`;
`vignettes/precompile.R` also renders `README.Rmd`. The migration
vignette is edited directly and its examples are not evaluated. For
prose-only README changes, synchronize the generated Markdown without
replacing the existing sampling output. Build/check must still validate
all vignettes.

## Finalize the candidate

1.  Change `Version:` in `DESCRIPTION` to `0.2.0`.
2.  Change the development heading in `NEWS.md` to `# BayesianEFA 0.2.0`
    and remove the sentence saying it has not been released. Record the
    actual publication date in the GitHub release.
3.  Replace the README’s preparation notice with a release notice, link
    the published migration article, and offer installation with
    `ref = "v0.2.0"`. Keep `ref = "dev"` as the separate development
    option. Update `README.Rmd` and `README.md` together.
4.  Review `.github/releases/v0.2.0.md` as the GitHub release body,
    removing its draft status sentence when publishing.
5.  Commit only the intended release changes on `dev`, push that branch
    and wait for the checks on that exact candidate. Open a release pull
    request into `main` when using the pull request workflow.
6.  Merge the verified candidate into `main`, through the release pull
    request or an authorized maintainer merge (`git merge --no-ff dev`).
    Wait for the checks and website deployment on the resulting `main`
    commit before tagging it.

Do not mark 0.2.0 as published while these steps are pending.

## Tag and publish the verified main commit

Run these commands from a clean checkout after the release PR has merged
and the checks on `main` have passed. Substitute the verified commit SHA
for `<release-sha>`; confirm its `DESCRIPTION` says `0.2.0`.

``` sh
git fetch origin --tags
git switch main
git pull --ff-only origin main
git status --short
git rev-parse HEAD
git show <release-sha>:DESCRIPTION
git tag -a v0.2.0 <release-sha> -m "BayesianEFA 0.2.0"
git show v0.2.0 --no-patch
git push origin v0.2.0
```

Publish a GitHub release from that existing tag using the prepared
release body. A GitHub release does not submit the package to CRAN. If
CRAN distribution is intended, prepare `cran-comments.md` from actual
checks, verify reverse dependencies and repository policies, and submit
the same version separately. Never claim CRAN availability before
acceptance.

## Start the next development cycle

Bring the released `main` back into `dev`, change `DESCRIPTION` to
`0.2.0.9000`, and start a fresh `# BayesianEFA (development version)`
section above the archived 0.2.0 notes. Commit and push that development
change on `dev`; keep the release commit and `v0.2.0` unchanged.

Release-process reference: [R Packages: Releasing to
CRAN](https://r-pkgs.org/release.html).
