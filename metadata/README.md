# Metadata directory: scope and verification status

This directory contains candidate metadata and derived lookup files used to describe
the analysis inputs. It is not a declaration that every URL, variable mapping or
derived classification has been independently validated for public release.

## `variable_map.csv`

- Contains 140 candidate cycle-specific variable mappings.
- Every row currently has `verified=FALSE`.
- The file records proposed source datasets, variable names, units/rules, source URLs
  and intended use. It is a traceability aid, not a completed codebook-validation
  report.
- The 2005, 2007, 2009, 2011 and 2013 cycle labels correspond to the five primary
  two-year cycles through 2013–2014.
- The 2015 and 2017 labels correspond to the optional 2015–2016 and 2017–2018
  all-cause extension cycles. `config.R` currently disables that extension.

## `download_manifest.csv`

- Contains 119 candidate dataset URL/path entries.
- Every row currently has `verified=FALSE`.
- URLs and relative paths are proposed acquisition references. They do not prove that
  files were downloaded, that links were live when this candidate was prepared, or
  that each file passed checksum, schema and codebook validation.
- The 2015 and 2017 cycle labels refer to the 2015–2016 and 2017–2018 optional
  all-cause extension cycles, not the default primary analysis.

## `mortality_files.csv`

Lists the 2019 public-use linked mortality files and their intended analytic scope.
The entries are source references, not evidence of a successful live download in
this release-preparation process.

## `medication_classification.csv`

This table is derived from the NHANES 1988 `RXQ_DRUG.xpt` dictionary by
`adapters/harmonize.R`. See
`MEDICATION_CLASSIFICATION_PROVENANCE.md` for the source fields, classification
rules, missing-value handling and the remaining source/redistribution review.

## Use restrictions

Before using these files in a new analysis, independently retrieve the relevant
source files, verify cycle-specific codebooks and variable availability, inspect the
applicable data-use terms, and document the actual downloaded file versions. Do not
change `verified=FALSE` to `TRUE` without performing and recording those checks.
