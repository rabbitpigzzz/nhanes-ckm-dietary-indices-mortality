> Historical v1.1 record only. The current public candidate contains 56 scripts; see RELEASE_STATUS.md. Historical references to 58 do not describe current distribution.

# CODE RELEASE v1.1 — documentation-only update

## Purpose

This is a documentation and release-metadata clarification of
`Candidate_Public_Release_v1.zip`. It does not change the underlying analysis code,
statistical outputs, manuscript, supplementary materials or response letter.

## Changes

1. Corrected the output-map filename reference in `RUN_AND_DATA_CONTRACT.md` to
   `OUTPUT_MAP.csv`.
2. Clarified that the primary analytic data use NHANES 2005–2014 (five two-year
   cycles), while 2015–2018 entries are optional all-cause extension metadata. The
   current `config.R` keeps `extension_enabled = FALSE`.
3. Added `metadata/README.md` to explain that all 140 variable-map rows and all 119
   download-manifest rows remain `verified=FALSE`, and to define what that status
   means.
4. Added `metadata/MEDICATION_CLASSIFICATION_PROVENANCE.md` documenting the
   1988 NHANES `RXQ_DRUG.xpt` source, the project-coded category rules, missing-value
   handling and outstanding redistribution review.
5. Updated the README, data-access guide and release checklist to point to these
   clarifications.
6. Expanded `LICENSE_CANDIDATES.md` with the required ownership, collaborator,
   third-party dependency, PyMuPDF, licence and citation-metadata decision sequence.
   No active licence was selected and no `LICENSE` file was created.
7. Rebuilt `FILE_HASHES.csv` for all other files in the candidate archive.

## Explicitly unchanged

- All 58 included project scripts remain byte-for-byte identical to the v1 candidate
  and to their corresponding source scripts in `Candidate_Public_Code.zip`.
- The one held Nature Figure helper remains excluded.
- `metadata/variable_map.csv`, `metadata/download_manifest.csv`,
  `metadata/medication_classification.csv`, all other data/metadata CSV values and
  all statistical result files remain unchanged.
- No models, cross-validation, bootstrap, Fay resampling or MI were run.
- No manuscript, supplementary Word file or reviewer response was modified.
- No GitHub repository, Zenodo deposit, DOI or public release was created.

## Status

`Candidate_Public_Release_v1.1.zip` remains an author-review candidate. All included
scripts remain subject to provenance, ownership, collaborator-consent and licence
confirmation. End-to-end independent reproduction remains `NOT_RUN`.
