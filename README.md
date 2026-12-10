# NHANES–CKM FULL14

## Study overview

NHANES–CKM FULL14 examines mortality associations and incremental predictive value of 14 dietary indices across cardiovascular–kidney–metabolic (CKM) stages. The study uses five NHANES cycles, 2005–2006 through 2013–2014, with all-cause and cardiovascular mortality follow-up from the 2019 public-use linked mortality files.

The panel comprises modified AHEI-2010, HEI-2020, DASH, aMED, PDI, hPDI, uPDI, PHDI, DII, CDAI, DI-GM, NOVA-UPF, FII and KDR. Association analyses use survey-weighted Cox models. Prediction analyses assess the incremental performance of each index beyond a clinical base model using five-fold PSU-grouped cross-validation.

This public-release candidate contains **56 project-authored scripts**. The formal analytical entry point is [common-sample construction](analysis/full14_formal/01_freeze_and_samples.R), once the final clinical and score inputs described below are available.

## Repository structure

| Directory | Role |
|---|---|
| [R/](R/) | Shared scoring, outcome, association and prediction modules |
| [adapters/](adapters/) | NHANES harmonization and mortality-linkage interfaces |
| [analysis/](analysis/) | Data preparation, formal FULL14 analyses, resampling and sensitivity procedures |
| [corrections/](corrections/) | **Current corrected prediction-resampling implementation** and associated figure-generation scripts |
| [revision_stage2/](revision_stage2/) | Missing-data summaries and included/excluded participant comparisons |
| [revision_stage3/](revision_stage3/) | Exploratory paired comparisons from saved estimates and replicates |
| [metadata/](metadata/) | Input mappings, source descriptions and provenance records |
| [environment/](environment/) | Historical and observed software-version records |
| [tools/](tools/) | Publication table-source preparation |

The numbered root scripts describe upstream acquisition and earlier core-score preparation. Their shared [configuration](config.R) retains earlier settings; the [formal common module](analysis/full14_formal/00_common.R) defines the FULL14 panel, and the resampling modules specify their respective designs. These root scripts are preparation references rather than a single executable final-analysis pipeline.

## Analytical workflow

Run the analyses from the repository root in a separate working copy. The [run and input contract](RUN_AND_DATA_CONTRACT.md) describes the required inputs, script arguments and random seeds.

| Step | Scripts and dependencies |
|---|---|
| **1. Data preparation and score construction** | Acquisition and earlier scoring are described in [01_download_merge.R](01_download_merge.R), [02_construct_ckm.R](02_construct_ckm.R) and [03_calculate_diet_indices.R](03_calculate_diet_indices.R). Final clinical preparation uses [01_official_prevent.R](analysis/final_method_freeze/01_official_prevent.R), followed by [02_raw_rescue_and_stage.R](analysis/final_method_freeze/02_raw_rescue_and_stage.R). FULL14 scoring and external-input integration use [02_calculate_scores.R](analysis/full14/02_calculate_scores.R) and [02_full14_external_gate_closeout.R](analysis/external_data_authentication/02_full14_external_gate_closeout.R). |
| **2. Common-sample construction** | [01_freeze_and_samples.R](analysis/full14_formal/01_freeze_and_samples.R) constructs and saves the common samples and survey-design frame from the final clinical and score inputs and registry. |
| **3. Primary association analysis** | [02_association.R](analysis/full14_formal/02_association.R) uses the saved common samples and design frame for survey-weighted Cox estimates. |
| **4. Prediction analysis** | [03_prediction.R](analysis/full14_formal/03_prediction.R) uses common samples and raw scoring components for training-fold preprocessing and cross-validated prediction. |
| **5. Resampling** | For association resampling, [01_generate_weights.R](analysis/full14_resampling/01_generate_weights.R) defines the shared replicate design, followed by [02_association_replicates.R](analysis/full14_resampling/02_association_replicates.R). Exact historical reproduction requires the original saved weight bundle. Prediction uses the **corrected** [03_allcause_prediction_corrected.R](corrections/full14_prediction_resampling_20261022/code/03_allcause_prediction_corrected.R) and [04_cvd_prediction_corrected.R](corrections/full14_prediction_resampling_20261022/code/04_cvd_prediction_corrected.R), followed by [05_summarize_corrected.R](corrections/full14_prediction_resampling_20261022/code/05_summarize_corrected.R). |
| **6. Sensitivity and supplementary analyses** | [final_sensitivity_lock/](analysis/final_sensitivity_lock/) contains early-death exclusions, CKM restrictions, component-level multiple imputation and score sensitivities; [05_lmf_calibration.R](analysis/full14_formal/05_lmf_calibration.R) covers mortality-linkage calibration. Additional procedures are in [01_run_publication_sensitivity.R](analysis/publication_additions/01_run_publication_sensitivity.R) and [02_cdaI_ph_sensitivity.R](analysis/publication_additions/02_cdaI_ph_sensitivity.R). Missing-data and participant-selection summaries use [stage2_descriptive.R](revision_stage2/code/stage2_descriptive.R); paired comparisons from saved results use [paired_comparisons.R](revision_stage3/code/paired_comparisons.R). |
| **7. Publication preparation** | Table sources are prepared by [prepare_delivery_tables.R](tools/prepare_delivery_tables.R), and source versions of Supplementary Tables 12–15 are generated by [06_build_supplementary_tables.py](analysis/publication_additions/06_build_supplementary_tables.py). Main Figure 1 is generated by the [participant-flow script](analysis/publication_additions/03_main_figure_1_participant_flow.py). Corrected Main Figures 2–3 and Supplementary Figure S4 use the [figure-update scripts](corrections/full14_prediction_resampling_20261022/submission_update/scripts/). |

The dated correction directory is the active prediction-resampling path. Recovery and method-preparation directories contain dependencies used by these workflows.

## Data requirements and access

The [data access guide](DATA_ACCESS_GUIDE.md) describes NHANES source acquisition, the 2019 public-use mortality linkage and external materials. Primary analyses use the five cycles through 2013–2014; the optional 2015–2018 extension represented in the metadata is disabled in the current configuration.

Formal analyses require the final clinical file `results/final_method_freeze/official_prevent_rescued_eligible.rds` and score file `data/derived/FULL14_FINAL_SCORE_DATA_OUTCOME_BLIND.rds`. Subsequent steps require merged and raw scoring inputs, common samples, design frames, registry records, saved cross-validation folds and shared replicate multipliers. Their expected paths are listed in the run contract.

Primary FII uses the developer-supplied participant-level 39-component score. NOVA inputs follow the provider's application route. Provider materials and restricted derivatives are externally controlled; access permission does not establish redistribution rights. Required DII and KDIGO reference tables are also listed in [materials not distributed](MATERIALS_NOT_DISTRIBUTED.csv).

The medication-classification **lookup table**, `metadata/medication_classification.csv`, is not included. Its [source and generation description](metadata/MEDICATION_CLASSIFICATION_PROVENANCE.md) is included, and [adapters/harmonize.R](adapters/harmonize.R) contains the generation procedure. Obtaining and using the source dictionary remains subject to its applicable terms.

The candidate cycle-specific input mappings have not yet been independently verified. The [metadata descriptions](metadata/README.md) explain their scope and intended use.

## Software requirements

The [dependency manifest](DEPENDENCY_MANIFEST.csv) distinguishes historical version evidence from versions observed in a currently installed environment. The [environment records](environment/) include a historical R package snapshot and [observed Python requirements](environment/requirements-observed.txt); the latter list NumPy, pandas, Matplotlib, Pillow and python-docx. Historical R records include R 4.6.0 and a pinned dietaryindex source revision documented in the run contract.

These records provide partial environment information. [00_packages.R](00_packages.R) checks or installs its listed R packages; it is not a complete environment-restoration tool. The `restore_environment.R` mentioned in its messages is absent from this package. See [environment status](environment/LOCK_STATUS.md) for remaining version and environment constraints.

## Reproducibility and workflow limitations

Independent end-to-end reproduction of this public package has not yet been performed. Reconstructing the full workflow requires external reference/provider inputs, saved design artifacts and historical summaries that are not all distributed. The complete raw-data-to-final-input chain and historical software environment remain unresolved.

Two Python scripts are intentionally withheld because PyMuPDF licensing clearance remains unresolved:

- `analysis/publication_additions/04_supplementary_figure_s1_targeted_rcs.py`
- `analysis/publication_additions/05_supplementary_figure_s2_weighted_outcome_curves.py`

These omissions leave the corresponding Supplementary Figure S1–S3 Python-generation workflows incomplete. PyMuPDF is not required by the 56 retained scripts. Other figure callers require separately authorised Nature Figure helpers, including the held R alignment helper. Details are in [withheld workflows](WITHHELD_WORKFLOWS.md), [external dependencies](EXTERNAL_DEPENDENCIES.md), [dependency gaps](DEPENDENCY_GAPS.csv) and [reproducibility limitations](REPRODUCIBILITY_LIMITATIONS.md).

## Outputs and manuscript mapping

[OUTPUT_MAP.csv](OUTPUT_MAP.csv) links manuscript tables and figure panels to analytical scripts, expected source outputs and workflow limitations. It identifies both retained generation procedures and workflows affected by withheld components.

Generated table and figure sources precede final author edits. The submitted manuscript artifacts remain the authority for final wording and presentation; source builders do not establish byte-for-byte regeneration of every final publication file. The [code inventory](CODE_INVENTORY.csv) lists the 56 included source scripts.

## Citation and licensing

Use the author and software metadata in [CITATION.cff](CITATION.cff) when citing this code. The current version is `1.2.4-public-subset-candidate`.

The [MIT licence](LICENSE) applies only to the 56 included project-authored scripts, as defined in [LICENSE_SCOPE.md](LICENSE_SCOPE.md). Third-party software, external helpers and datasets retain their own terms; see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
