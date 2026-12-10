# Medication classification lookup: provenance and limitations

## Source and generation

The project script can generate a derived lookup table at
`metadata/medication_classification.csv` from
`adapters/harmonize.R`. That script obtains the NHANES 1988 public-use drug dictionary
file `RXQ_DRUG.xpt` (and its HTML codebook when absent) from:

https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/1988/DataFiles/RXQ_DRUG.xpt

The script reads the dictionary with `haven::read_xpt()`, checks that `RXDDRGID` is a
unique key, selects dictionary columns whose names contain `CN`, and writes the
selected drug identifier/name and four classification flags to
`metadata/medication_classification.csv`.

## Classification rules encoded in the project script

- `antihypertensive`: any selected category matches one of the following labels:
  angiotensin converting enzyme (ACE) inhibitors; angiotensin II inhibitors;
  beta-adrenergic blocking agents; calcium channel blocking agents; diuretics;
  antiadrenergic agents, centrally acting; antiadrenergic agents, peripherally acting;
  vasodilators; renin inhibitors; or antihypertensive combinations.
- `lipid_lowering`: any selected category matches `ANTIHYPERLIPIDEMIC AGENTS`.
- `statin`: any selected category matches
  `HMG-COA REDUCTASE INHIBITORS (STATINS)`.
- `glucose_lowering`: any selected category matches `ANTIDIABETIC AGENTS`.

For each flag, the project function returns `NA` when all selected category fields are
missing or blank; otherwise it returns whether any selected category matches the
specified label. During participant-level harmonization, `RXQ_RX.RXDDRGID` is matched
to this lookup. The script separately records medication IDs that do not match the
dictionary.

## Interpretation limits

This is the project's rule-based lookup derived from the named NHANES drug dictionary.
It is not an independently validated or comprehensive clinical drug taxonomy, and
the category flags should not be interpreted as a substitute for clinical
adjudication. The table's presence does not establish that every source category or
classification decision has been externally validated.

## Public-release condition

The derived CSV is intentionally omitted from this v1.2 release candidate. Before
redistributing a generated copy, the authors must confirm applicable NCHS source
attribution and reuse terms for the 1988 dictionary and the derived lookup. Users
should obtain the source dictionary through its authorised channel and generate the
lookup locally using the unchanged project script, subject to the applicable terms.
The project script itself remains in the MIT-licensed code inventory.
