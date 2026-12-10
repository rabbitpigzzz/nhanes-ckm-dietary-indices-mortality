# Data access and required references

## Primary NHANES cycles

The manuscript's primary analytic samples use the five two-year NHANES cycles from
2005–2006 through 2013–2014. Obtain the public-use source files from
https://wwwn.cdc.gov/nchs/nhanes/default.aspx. The 2019 public-use linked mortality
files for these cycles are listed in `metadata/mortality_files.csv` and are available
through NCHS at https://www.cdc.gov/nchs/linked-data/mortality-files/.

## Optional all-cause mortality extension

`metadata/download_manifest.csv` and `metadata/variable_map.csv` also contain entries
for the 2015–2016 and 2017–2018 NHANES cycles. These are labelled
`allcause_extension_only`; the metadata uses 2015 and 2017 (the first year of each
two-year cycle) as cycle labels. The current `config.R` sets
`extension_enabled = FALSE`, so these cycles are not enabled in the default primary
analysis workflow. Their presence in the metadata does not mean they were included in
the manuscript's primary analytic samples.

## Metadata verification status

The candidate metadata files are documentation aids, not verified download or
harmonization results. All rows in `metadata/download_manifest.csv` and
`metadata/variable_map.csv` currently have `verified=FALSE`. The URLs, paths,
candidate variable names and harmonization notes have not all been independently
validated by live download and cycle-specific codebook review for this release
candidate. See `metadata/README.md` before using them.

## FII and NOVA inputs

FII requires the exact developer/team-supplied participant-level 39-component day-1
FII/FISI1 score. Obtain an authorised version and dictionary from the provider.
Reconstructed sensitivity FII is not a replacement for the primary input. NOVA data
access follows https://epi.grants.cancer.gov/nova/ and its application route. No
supplied records, provider construction code, dictionaries or restricted participant
derivatives are included. Access permission is not redistribution permission.

The external-authentication script is retained as project interface logic subject to
author provenance approval. Historical gate PASS values concern analytic input checks,
not public redistribution; its UNKNOWN licence fields concern external resources. Do
not change those values or present them as cleared permissions.

## Reference tables and medication classification

`metadata/DII_27_reference.csv` is withheld: its 27-row source names the pinned
`dietaryindex/DII_NHANES_FPED` source, but upstream software MIT wording does not
independently resolve all underlying reference-data attribution and redistribution
conditions. Verify the pinned-source notices and author rights. The
`metadata/KDIGO_RISK_MATRIX.csv` is also withheld pending translation/source terms.
Do not substitute parameters or redefine the score to bypass missing references.
Obtain authorised matching files at their expected relative paths.

The derived lookup `metadata/medication_classification.csv` is intentionally omitted
from this candidate pending source-attribution and redistribution review.
`adapters/harmonize.R` generates it locally from the NHANES 1988 `RXQ_DRUG.xpt` drug
dictionary after the user obtains that source through its authorised channel. It is
not an independently validated clinical drug taxonomy. See
`metadata/MEDICATION_CLASSIFICATION_PROVENANCE.md` for its generation rules and
limitations.

See `RUN_AND_DATA_CONTRACT.md` for all RDS, registry, fold and weight prerequisites.
