# Contributing to ocean3d

Thanks for your interest in contributing! **ocean3d** is an R package
for three-dimensional marine spatial analysis. It grew out of several
lab analyses (Bangladesh fisheries overlap, WOA environmental
extraction, deep-sea depth refuge) and is being generalised into
reusable, tested functions.

This document covers how to get set up, how we branch and coordinate,
and what a contribution needs to look like to be merged.

- [How contributing works for
  ocean3d](#how-contributing-works-for-ocean3d)
- [AI-assisted contributions](#ai-assisted-contributions)
- [What a good contribution looks
  like](#what-a-good-contribution-looks-like)
- [Quick orientation](#quick-orientation)
- [Development setup](#development-setup)
- [Data setup](#data-setup)
- [Coding conventions](#coding-conventions)
- [Testing](#testing)
- [Documentation and vignettes](#documentation-and-vignettes)
- [Questions, and how to get help](#questions-and-how-to-get-help)

------------------------------------------------------------------------

## Why contribute to **ocean3d**?

**ocean3d** is an open-source package, built on collaboration across
researchers and projects. Currently, **ocean3d** is a very new project
undergoing active development, which means that you can shape and
directly contribute to the work done. Functionality that you wished
existed? You can write an issue with what you would like, reaching
contributors with your direct feedback. Even better, you can develop
that functionality and add it to **ocean3d** yourself, broadening the
impact of your work. Other people can then come along and use your code
to use in their projects, making science overall more efficient and
impactful.

------------------------------------------------------------------------

## Useful resources for learning how to contribute

### Writing code in R

R Packages (2e) <https://r-pkgs.org/>

Advanced R <http://adv-r.had.co.nz/>

### Using Git and GitHub

Happy Git and GitHub for the useR <https://happygitwithr.com/>

GitHub Flow
<https://docs.github.com/en/get-started/using-github/github-flow>

------------------------------------------------------------------------

## How contributing works for **ocean3d**

### The loop

    GitHub issue  →  self-assign  →  branch  →  PR  →  merge

We use issues as the unit of work and the record of its current state.

1.  **Find or open an issue.** Every piece of work starts as an issue.
    - Issues describe anything that needs to be developed, fixed,
      refined within this codebase. The easiest way to open issues is
      via this package’s [GitHub
      repository](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues).
      When creating the issue, choose any template that fits (or write
      your own from scratch). You can write issues without implementing
      it; it’s totally acceptable and encouraged to write issues about
      what you wish this package did or problems that you have found
      with it, without intention of coding those actual fixes yourself.
2.  **Claim it.**
    - Assign yourself and comment before you start coding. You can claim
      your own issues, or claim another issue that someone else has
      written but it currently unassigned. This is how we avoid two
      people extracting the same function from the same prior analysis.
      If an issue has been assigned, but it’s been silent for a month,
      comment and see if the assigned contributor is still working on
      it.
3.  **Branch from an up-to-date `main`.**
    - Create a new branch from the most recent commit on `main`. Easiest
      way is click `Create a branch` under `Development`, within the
      sidebar of the Issue page in GitHub. We use short-lived branches
      off `main`, with **one issue per branch**.
    - Branches will be named with the format of
      `<issue-number>-<short-slug>`. Using the above `Create a branch`
      procedure should automatically generate branch names based on the
      issue number and title of the issue.
4.  **Open a Pull Request early**
    - A draft Pull Request is fine. This way, others can see what areas
      are being worked on. A Pull Request is a review of the work done
      on the branch, so that it can be merged with the main branch. This
      is the main gate for coordinating work done. Ideally, we would
      have some formal process for PRs, but for now Jay will review
      these before merging with main to keep work coordinated.
5.  **Get Pull Request approval**
    - Another contributor should review and approve of your code before
      the PR can get merged into the main branch.
6.  **Merge** and delete the branch. Currently,
    [@JayMatsushiba](https://github.com/JayMatsushiba) will be in charge
    of this step.
    - Write `Closes #N` in the PR description so the issue closes when
      the PR merges into `main`. `(#N)` in the title doesn’t close it. A
      PR from a branch made with `Create a branch` in the issue sidebar
      is also linked automatically; branches created locally (as agents
      do) aren’t.

`main` must always be installable — never push work-in-progress directly
to it. All changes to `main` should be done via a Pull Request.

### Ownership map — how to avoid collisions

Work is naturally partitioned by file. Coordinate before crossing these
lines, because these files are where merge conflicts actually happen:

| Area | Files | Typical SPEC section |
|----|----|----|
| 3D classes and conversions | `R/AllClasses.R`, `R/AllGenerics.R`, `R/create_3d_objects.R`, `R/voxel_profiles.R`, `R/accessors.R`, `R/utils-3d.R` | Build |
| Spatial query | `R/intersect.R` | Intersect |
| Volume | `R/volume.R` | Summarise: volume calculations |
| Environmental extraction | `R/extract_to_points.R`, `R/extract_to_buffer.R`, `R/extract_to_track.R`, `R/extract_to_area.R` | Summarise: extraction; Data model |
| netCDF reading (shared by extraction) | `R/netcdf-sources.R`, `R/netcdf-dims.R`, `R/netcdf-read.R`, `R/netcdf-horizontal.R`, `R/netcdf-depth.R`, `R/netcdf-bounds.R` | Data model |
| Conditions | `R/utils-conditions.R` | — |
| Bathymetry | `R/gebco_bathymetry.R` | Build; Utilities |
| WOA | `R/woa.R` | Build; Utilities |
| Fisheries | `R/gfw.R` | Build; Utilities |
| Species data | `R/iucn_utils.R` | Utilities |

Two people *can* work in the same area — just make the split explicit in
the issue thread.

### Labels

Please apply these when you open an issue:

The templates apply a type label for you; add priority and area
yourself.

- Priority: `high`, `medium`, `low`
- Type (one per branch type): `bug`, `enhancement`, `documentation`,
  `test`, `refactor`, `chore`
- Extra: `good first issue`, `needs-data` (= blocked on a dataset the
  contributor may not have)

### Review and merge

- Every PR needs one approving review from a maintainer (currently
  [@JayMatsushiba](https://github.com/JayMatsushiba)) before merge.
- CI (`R CMD check`) must be green.
- The PR body says `Closes #N` (the PR template has a `Closes` line).
- Merge with a message referencing the issue:
  `Add load_eez() for Marine Regions EEZ polygons (#12)`.
- Delete the branch after merging.

### Versioning

Development versions end in a `.9000`-style suffix. Bump its last number
in `DESCRIPTION` (for example, `.9002` to `.9003`) when a PR adds or
changes an exported function.

------------------------------------------------------------------------

## AI-assisted contributions

Contributions written with AI coding agents (Claude Code, Codex,
Copilot, Cursor and others) are welcome. The person who submits the work
is responsible for it: read and understand the changes before asking for
review.

Agents follow the same loop as everyone else. Each agent works on one
issue, on its own branch and git worktree from an up-to-date `main`.
Agents can push their branch and open a PR; a person reviews every PR,
and the developer approves and squash-merges. Commits and PR
descriptions written with an agent say so, for example with a
`Co-Authored-By:` trailer naming the model.

[AGENTS.md](https://marine-biodiversity-conservation-lab.github.io/ocean3d/AGENTS.md)
has the details agents need: reuse rules, internal helpers, conditions,
tests, PR size and review. `CLAUDE.md` points to it.

------------------------------------------------------------------------

## What a good contribution looks like

A PR implementing a SPEC function should include **all** of:

1.  The function in the appropriate `R/*.R` file, with full roxygen2
    docs (`@param`, `@returns`, `@examples`, `@export`).
2.  Tests in the mirroring `tests/testthat/test-*.R` file, covering the
    happy path, input validation errors, and at least one edge case.
3.  `devtools::document()` run, so `man/` and `NAMESPACE` are updated.
4.  `devtools::check()` passing locally with no new NOTEs.

If you are generalising code from one of the prior analyses, the goal is
**generalisation**, not a copy-paste. Parameterise the hard-coded
species lists, study areas, and file paths, and make the function work
for any input meeting the documented contract.

------------------------------------------------------------------------

## Quick orientation

| Path | What lives there |
|----|----|
| `R/` | Package functions, one file per topic |
| `tests/testthat/` | One test file per `R/` file (`test-volume.R` ↔︎ `R/volume.R`) |
| `tests/testthat/_vcr/` | Recorded HTTP fixtures (cassettes) for API tests |
| `man/` | roxygen2-generated docs — **never edit by hand** |
| `vignettes/` | Vignettes: short tutorials that use small made-up data and are part of the package. See [Vignette or article?](#vignette-or-article) |
| `vignettes/articles/` | Articles: longer guides and worked analyses, often with real data, shown only on the website |
| `SPEC.md` | Why the package works the way it does, decisions taken, and specs for work not yet built. |
| `renv.lock` | Pinned dependency versions |

**Read `SPEC.md` before proposing work.** Its *Architecture and
conventions* section is binding on any new code, and its *Planned work*
section specifies the things that still need building — each entry is
written to seed an issue, with an intended signature and, where one
exists, a note on the prior analysis it should be generalised from (that
source material is not in this repo — ask the maintainer).

To see what needs working on, see the [open
issues](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues)
and the package reference (`man/`,
[`?ocean3d`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/ocean3d-package.md)).

------------------------------------------------------------------------

## Development setup

### 1. Requirements

- **R 4.5.3**
- Git, and system GDAL/GEOS/PROJ + NetCDF libraries for `sf` and `terra`
  - Ubuntu/Debian:
    `sudo apt install libgdal-dev libgeos-dev libproj-dev libudunits2-dev netcdf-bin libnetcdf-dev`
  - macOS: `brew install gdal geos proj udunits netcdf`

### 2. Clone and restore the environment

``` bash
git clone https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d.git
cd ocean3d
```

``` r

renv::restore()   # installs pinned dependency versions
devtools::load_all()
```

If `renv::status()` reports the project is out of sync, run
`renv::restore()` to match the lockfile. Only run `renv::snapshot()` —
and commit the resulting `renv.lock` change — when your PR
**intentionally** adds or upgrades a dependency; say so in the PR
description.

Note that `gfwr` is installed from GitHub (`Remotes:` field in
`DESCRIPTION`), not CRAN.

### 3. API keys

Several functions and articles need credentials. Put them in
`~/.Renviron` (`usethis::edit_r_environ()`) — **never** commit them:

    IUCN_REDLIST_KEY="..."   # https://api.iucnredlist.org/  — fetch_species_assessments()
    GFW_TOKEN="..."          # https://globalfishingwatch.org/our-apis/tokens — gfwr::gfw_auth()

Code and tests must degrade gracefully without these: use
`testthat::skip_if(identical(Sys.getenv("IUCN_REDLIST_KEY"), ""))` or a
recorded `vcr` cassette rather than assuming a key exists.

### 4. Everyday commands

``` r

devtools::load_all()          # load package for interactive work
devtools::document()          # regenerate man/ + NAMESPACE from roxygen comments
devtools::test()              # run the full test suite
testthat::test_file("tests/testthat/test-volume.R")   # one file
devtools::check()             # full R CMD check — run before opening a PR
pkgcheck::pkgcheck()          # pkgcheck for rOpenSci submission
```

------------------------------------------------------------------------

## Data setup

| Dataset | Used for | Where to get it |
|----|----|----|
| GEBCO 2025 sub-ice topo (`.nc`) | The common bathymetry grid for everything | <https://www.gebco.net/data_and_products/gridded_bathymetry_data/> |
| IUCN Red List `SHARKS_RAYS_CHIMAERAS` range shapefile | Species ranges | <https://www.iucnredlist.org/resources/spatial-data-download> (requires a data request) |
| Marine Regions World EEZ v12 | Study-area clipping | <https://www.marineregions.org/downloads.php> |
| World Ocean Atlas 2023 | Environmental covariates | Downloaded automatically by [`woa_download()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/woa_download.md) into a cache dir; see [`woa_cache_dir()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/woa_cache_dir.md) |
| Global Fishing Watch effort | Fisheries effort | Fetched via `gfwr` with `GFW_TOKEN` |

## Coding conventions

- **Style:** tidyverse style (`styler::style_pkg()` if in doubt).
  Snake_case function and argument names.
- **Imports:** `terra` is imported wholesale; `sf`, `stringr`, `rlang`,
  `magrittr`, `methods` and `utils` are imported selectively via
  `@importFrom`. Other packages (`ncdf4`, `glue`, `curl`, `rredlist`)
  are called as `pkg::fun()`. Add new dependencies to `DESCRIPTION`
  deliberately — this package is already heavy, so justify each one in
  the PR.
- **Optional dependencies:** guard with
  [`requireNamespace("pkg", quietly = TRUE)`](https://rdrr.io/r/base/ns-load.html)
  and give a clear error telling the user what to install (see
  [`fetch_species_assessments()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/fetch_species_assessments.md)
  and `rredlist`).
- **Errors:** validate inputs early and fail with an actionable message
  naming the offending argument.
- **Depth layers:** anything producing a multi-depth `SpatRaster`
  **must** emit `{variable}_depth={value}` layer names.
- **Units:** volumes in km³, areas in km², depths in metres as
  **positive numbers increasing downward** (bathymetry from GEBCO is
  negative below sea level — be explicit in your docs about which
  convention a given argument uses).
- **No side effects on load**, no
  [`library()`](https://rdrr.io/r/base/library.html) calls inside `R/`,
  no writing to the user’s filesystem outside
  [`tools::R_user_dir()`](https://rdrr.io/r/tools/userdir.html) (see
  [`woa_cache_dir()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/woa_cache_dir.md)
  for the pattern).

------------------------------------------------------------------------

## Testing

- `testthat` edition 3. One test file per source file.
- **Tests must not require external data, API keys, or network access.**
  Construct small synthetic objects in the test itself — see
  `tests/testthat/test-volume.R` for the pattern to copy.
- HTTP-dependent tests use `vcr` cassettes stored in
  `tests/testthat/_vcr/`. If you add an API-backed test, record a
  cassette rather than hitting the live service; scrub API keys from the
  recorded YAML before committing.
- Use `skip_if_not_installed()` for optional-dependency tests and
  `skip_on_cran()` for anything slow.
- Keep the suite fast. If a test needs more than a few seconds, it
  probably needs smaller synthetic inputs.

------------------------------------------------------------------------

## Documentation and vignettes

- Roxygen2 with markdown enabled. Every exported function needs a
  runnable `@examples` block (wrap in `\dontrun{}` only if it genuinely
  needs external data or a key — prefer building a tiny synthetic
  example instead).
- Regenerate docs with `devtools::document()`; never hand-edit `man/`.
- `README.md` is generated from `README.Rmd` — edit the `.Rmd` and knit
  with `devtools::build_readme()`.

### Vignette or article?

Both are `.Rmd` files, and the package website lists both under
“Articles”. The difference is what they teach and what they need to run:

- A **vignette** teaches how the package works. It uses small made-up
  data, so readers can run it without finding any data.
- An **article** covers a particular study, species or data source, or
  explains a function using real data.

|  | Vignette | Article |
|----|----|----|
| **Folder** | `vignettes/` | `vignettes/articles/` |
| **Where people read it** | On the website, and in R with [`vignette()`](https://rdrr.io/r/utils/vignette.html) if installed with `build_vignettes = TRUE` | On the website only |
| **Data** | Small and made up in the code | Usually real, sometimes with made-up examples |
| **Needs a download, account or API key** | Never | Sometimes |
| **Does the code run when the page is built?** | Always | Only if all its data is in the repository |
| **Example** | [Depth levels](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/depth-levels.html) | [Working with World Ocean Atlas data](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/working-with-woa.html) |

**To decide where your work goes,** ask: could someone run all of it
straight after installing ocean3d and its suggested packages, with no
data files, downloads, accounts or API keys?

- **No:** write an article.
- **Yes, and it explains how part of the package works:** write a
  vignette.
- **Yes, but it’s about one particular study, species or data source:**
  write an article.

If you’re still not sure, start with an article. It can become a
vignette later.

**Writing a vignette**

- Set `eval = TRUE` in the setup chunk, so the code is tested when the
  website is built for each pull request. Turn it off only for chunks
  that shouldn’t run, such as installing the package.
- Create the data in the code, and keep it small enough to build in
  seconds.
- Use only packages listed in `DESCRIPTION` under `Imports` or
  `Suggests`.
- Give it a part number in the title and in `VignetteIndexEntry`, such
  as “Part 6: …”, and add it in that order under “Learn ocean3d” in
  `_pkgdown.yml`. Link to it from the part before it and from “Next
  steps” in “Getting started”. Update the number of tutorials there and
  at the end of the last part.
- If it belongs between two parts, renumber the later ones, in their
  titles and in the text of links to them. Don’t put the number in file
  names, so that links keep working.

**Writing an article**

- For a worked analysis, use this order: study question, data loading,
  analysis, figures, interpretation.
- If the data can go in the repository, put it in a folder beside the
  article with a README giving its source and licence, and set
  `eval = TRUE`.
- If the data is too large, needs an account or can’t be shared, set
  `eval = FALSE` in the setup chunk. Then:
  - say where to get the data;
  - run the article yourself and paste in the printed output;
  - save the figures in a folder beside the article, with a README on
    how to update them.
- Don’t include data you don’t have permission to share, or unpublished
  results. This covers printed output and figures as well as data files.
- If the code runs when the website is built and needs a package that
  isn’t in `DESCRIPTION`, add it to `Config/Needs/website` there.

**For both**

- Write the code out step by step, so that readers new to R can follow
  it.

- If any data is made up, say so in the text and in the figure captions.

- Add the page to the `articles` list in `_pkgdown.yml`: `my-page` for a
  vignette, `articles/my-page` for an article.

- Preview it with the code below, which saves the page in
  `docs/articles/`. For an article, use `"articles/my-page"`.

  ``` r

  devtools::load_all()
  pkgdown::build_article("my-page", new_process = FALSE)
  ```

------------------------------------------------------------------------

## Questions, and how to get help

- For usage, methods, or interpretation questions, open a [GitHub
  Discussion](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/discussions).
- For bugs or feature/function work, open a [GitHub
  issue](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues).
- For anything else, contact the maintainer directly: Jay Matsushiba
  <hello@jmatsushiba.com>.

## Attribution

Contributors who add substantive code or analysis will be added to
`Authors@R` in `DESCRIPTION` with an appropriate role (`aut` for
substantial contributions, `ctb` otherwise). If your contribution feeds
into a manuscript, authorship will be discussed openly on the relevant
issue. Please add your ORCID when you’re added.

By contributing you agree that your contributions are licensed under the
project’s [GNU General Public License
v3.0](https://marine-biodiversity-conservation-lab.github.io/ocean3d/LICENSE.md).
