## Data acquisition and required input contract

1. Obtain the five primary two-year NHANES cycles (2005–2006, 2007–2008, 2009–2010,
   2011–2012 and 2013–2014) from https://wwwn.cdc.gov/nchs/nhanes/default.aspx.
   These are the cycles used for the manuscript's primary analytic samples. The
   metadata download manifest records candidate dataset URLs, not proof that this
   candidate downloaded or validated those files.
The metadata files also list 2015–2016 and 2017–2018 NHANES entries for the optional
all-cause mortality extension. The manifest uses the first year of each two-year
cycle (2015 and 2017) as its cycle label. `config.R` currently sets
`extension_enabled = FALSE`; these later cycles are therefore not part of the
default primary analysis workflow. Their presence in metadata is not evidence that
the extension was enabled or included in the manuscript's primary analyses.

2. Obtain the **2019 public-use** NHANES linked mortality files through NCHS
   https://www.cdc.gov/nchs/linked-data/mortality-files/. Preserve follow-up through
   2019 and cause codes 001/005. Do not substitute the later restricted-use linkage.
3. Obtain the exact developer-supplied participant-level 39-component FII input from
   its provider. Redistribution permission and historical author construction code are
   not supplied with this package. The independent reconstructed FII is sensitivity
   input and is not a substitute for the primary author score.
4. NOVA data access follows https://epi.grants.cancer.gov/nova/ and its proposal route.
   Permission to redistribute the supplied file/derivatives has not been documented.
   Primary NOVA-UPF is 100 × ultra_processed.kcal / official day-1 DR1TKCAL, with
   category NA retained as missing. NA-to-zero belongs to the frozen sensitivity only.
5. The final analysis starts from locally prepared inputs at their original relative paths:
   results/final_method_freeze/official_prevent_rescued_eligible.rds;
   data/derived/FULL14_FINAL_SCORE_DATA_OUTCOME_BLIND.rds;
   data/derived/01_merged.rds;
   data/derived/03_score_inputs.rds;
   data/derived/full14_score_inputs.rds.
   Later modules require the frozen common-sample, design-frame, score-input, registry,
   fold-map and shared multiplier artifacts generated/approved in the original workflow.
   FII/NOVA-derived participant inputs, provider component dictionaries and some registry
   materials are withheld pending rights review. This is an input contract, not a claim
   that raw public downloads alone currently rebuild every required artifact.

## Run order for a future authorized reproduction

Run from this directory as working directory, in a disposable output tree with the required
inputs present. The following is documentation only; it is not an automatically executed
driver. Do not run inside the original frozen project.

- Acquisition/staging references: 01_download_merge.R; 02_construct_ckm.R;
  03_calculate_diet_indices.R; analysis/final_method_freeze/01_official_prevent.R;
  02_raw_rescue_and_stage.R. These precede the final saved input contract and still have
  historical metadata prerequisites. This candidate has not closed that raw-to-final chain.
- Score preparation references: analysis/full14/02_calculate_scores.R and
  analysis/external_data_authentication/02_full14_external_gate_closeout.R. They require
  exact external inputs, original reference dictionaries and rights approval.
- Primary: analysis/full14_formal/01_freeze_and_samples.R, 02_association.R,
  03_prediction.R, then 05_lmf_calibration.R as sensitivity. Main sample targets are
  association 13,691 (1,609/462 deaths) and prediction 15,214 (1,652/470 deaths).
- Resampling: analysis/full14_resampling/01_generate_weights.R creates the shared
  family, then 02_association_replicates.R. For exact historical reproduction supply
  the original authenticated weight bundle rather than generating a different one.
  Prediction uses only corrections/full14_prediction_resampling_20261022/code/
  03_allcause_prediction_corrected.R and 04_cvd_prediction_corrected.R, followed by
  05_summarize_corrected.R. Do not use the excluded old prediction replicate/summarize
  scripts. The corrected summary retains a before/after audit that reads historical
  summary CSVs; those CSVs are not distributed here. Historical association summary/rank
  inputs are also not bundled. A standalone clean all-result driver remains unverified.
- Existing sensitivities: analysis/final_sensitivity_lock/01_early_ckm_association.R,
  02_component_mi.R, 03_nova_fii.R, 04_lmf_summary.R. Component MI uses the retained
  recovery helper definitions, never imputes dietary scores/outcomes, and retains
  education/PIR/alcohol complete-case restrictions for association.
- Existing publication additions: analysis/publication_additions/01_run_publication_sensitivity.R
  then 02_cdaI_ph_sensitivity.R. No new analyses are proposed by including their code.
- Stage 2 after approved inputs: Rscript revision_stage2/code/stage2_descriptive.R . revision_stage2
  (create revision_stage2/results before running). Stage 3 after the original corrected
  raw outputs and archived diagnostic are available:
  Rscript revision_stage3/code/paired_comparisons.R revision_stage3
  (the fixed comparison-scope CSV is included; no new models are fitted by that script).
- Figure generators and source outputs are listed in OUTPUT_MAP.csv.
  The Nature Figure alignment-helper installation is an external dependency, not bundled
  or relicensed. Provide it at external_dependencies/nature_figure_scripts and set the
  documented AUTHOR_EXTERNAL environment value where required by R figure scripts.
  These plotting scripts were not executed in candidate preparation.

## Tables and formatting provenance

The actual submitted Word tables remain the numerical/text authority. The old general
Word assembler generates obsolete Table 5/11 wording and was deliberately excluded.
The table-source preparation script and Table 12–15 generator are included where traced,
but final author edits/formatting are not represented by one verified Word build pipeline.
No byte-identical regeneration of the submitted Word files is claimed.

## Software and random numbers

Historical snapshots are in environment/. R 4.6.0 was recorded; relevant versions include
survey 4.5, survival 3.8-6, svrep 0.9.1, mice 3.19.0 and preventr 0.12.0. dietaryindex 2.1
was pinned to commit 882f6847b6dfa347989ff16473f51c3641a43dc5, from the upstream
jamesjiadazhan/dietaryindex repository. Install third-party packages from their original
sources under their original licenses. Their source and binaries are not vendored here.
The snapshots are not a complete dependency lockfile. Python plotting dependencies
for the public 56 subset include numpy, pandas, matplotlib, Pillow and python-docx; PyMuPDF applies only to the two withheld private workflows and is not a public-subset requirement.
Exact Python environment reproduction has not been independently established.

Formal point/score seed 20260903; shared full14 resampling seed 20260905; sensitivity
seed 20260905; publication-addition seed 20260915. Stage 2/3 summaries consume fixed
inputs without new random draws. Retain the exact saved CV folds/PSU bundle for parity.


This text documents the source-code contracts, not executed reproduction. Some external helper and reference files are withheld from v1; see MATERIALS_NOT_DISTRIBUTED.csv. The verification flags and limitations of the candidate metadata files are explained in metadata/README.md.


## Public56 scope override

The two supplementary figure Python scripts listed in WITHHELD_WORKFLOWS.md are not distributed. References to their outputs are historical workflow contracts, not a claim their full workflows can execute from this subset. Six original helper callsites belonged to the 58-script master; only remaining callers are recorded in EXTERNAL_HELPER_CALLS.csv. No data, statistical definition or seed was changed.
