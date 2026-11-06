# Lunney_response

Code and data for:

> Bino G, Hawke T. Effort, coverage, and the limits of detection: bounding the
> distributional change consistent with two questionnaire surveys of the Platypus
> *Ornithorhynchus anatinus* in New South Wales – a Reply to Lunney et al. (2026).
> *Australian Zoologist*. https://doi.org/10.1071/AZ26036

## What is here

| Folder | What it holds |
|---|---|
| `Reply_R_pipeline/` | The R reproduction package. Every table, every reported number and every figure in the Reply and its Supplementary Material is produced by one command, `Rscript reproduce.R`, run from this folder. An renv lockfile pins R and every package version. **Start with `Reply_R_pipeline/README.md`.** |
| `python_crosscheck/` | The code of the independent Python implementation the analyses were first run in, deposited as the record of the R-versus-Python cross-check. Its outputs are in `Reply_R_pipeline/ref/`, and the tables comparing the two implementations are in `Reply_R_pipeline/outputs/`. It does not run from this repository; see `python_crosscheck/README.md`. |

R is the canonical implementation. Where the two implementations differ, the R
value is the one the paper reports, and `Reply_R_pipeline/outputs/VERIFICATION.md`
lists each difference and its cause.

## Versions

This version (6 November 2026) accompanies the published article. It replaces
`Dryad_package_Reply_R.zip` (29 June 2026), which accompanied the manuscript as
first submitted. That file remains in this repository's history.

## Data sources and licences

The occurrence and recording-effort data are derived from Atlas of Living
Australia downloads. The New South Wales catchment boundaries are redistributed
under Creative Commons Attribution. Sources, attribution and licence details are
in `Reply_R_pipeline/README.md`, section 5, and in Section S1 of the
Supplementary Material.
