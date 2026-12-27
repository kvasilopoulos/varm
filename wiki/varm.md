---
title: varm
type: project
status: active
created: 2026-12-27
updated: 2026-12-27
sources: []
tags: [project, tool]
verified_commit: 561960160bf0da9059e445f1f620066bf1c77243
files: [DESCRIPTION, R, .github/workflows]
---
# varm

R package for vector autoregressions and local projections, frequentist and Bayesian, with a C++ engine.

Version 0.1.0 (October 2026) is a full rewrite of the 2021 code.

## Stack
R with Rcpp and RcppArmadillo; ggplot2 for plots, tibbles as output. Dependencies with `rv`, formatting with `air`, lint with `jarl`.

## Run and test
`devtools::load_all()`, `devtools::test()`, `devtools::check()`. CI runs the check, lint, coverage and the pkgdown site, which is deployed to `gh-pages`.

## Layout
- `R/`, `src/` reduced-form VAR, Bayesian VAR, TVP-VAR, identification, proxy SVAR and local projections
- `validation/` scripts that compare results with other toolboxes; `DIARY.md` is the log
- `docs-src/` design notes and draft docs; `vignettes/` theory and usage

Related: [[projects/psvar/psvar]] is the earlier proxy SVAR code; [[projects/econdata/econdata]] has matching data. [[conventions]].
