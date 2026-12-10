# Protocol choices are explicit; changing these does not resolve missing data.
config <- list(
  protocol_version = "1.3.0-core5-milestone", seed = 20260903L,
  cycles = seq(2005L, 2013L, 2L), age = c(30L, 79L), day = 1L,
  primary_outcomes = c("all_death", "cvd_death"),
  extension_cycles = seq(2005L, 2017L, 2L),
  extension_outcomes = "all_death", extension_enabled = FALSE,
  mortality_year = 2019L, mortality_access = "public",
  mortality_landing = "https://www.cdc.gov/nchs/linked-data/mortality-files/index.html",
  mortality_codebook = "https://www.cdc.gov/nchs/data/datalinkage/public-use-linked-mortality-files-data-dictionary.pdf",
  cvd_definition = "heart_and_cerebrovascular",
  cvd_codes = c("001", "005"),
  mortality_public_2022_verified = FALSE,
  mortality_data = "data/raw/mortality_2019",
  mortality_mapping = "metadata/mortality_mapping.csv",
  dietaryindex_sha = "882f6847b6dfa347989ff16473f51c3641a43dc5",
  indices = c("mAHEI2010", "HEI2020", "DASH", "aMED", "DII"),
  direction = c(mAHEI2010=1, HEI2020=1, DASH=1, aMED=1, PHDI=1, DII=-1, DI_GM=1),
  # DII is selected as the primary member of the DII/E-DII family. E-DII is
  # unavailable until its own energy-standardized reference is documented.
  ahei_definition = "modified_AHEI2010_10_components_0_100", ckm_definition = "AHA_2023_operational",
  primary_model = "B", primary_cohort = "CKM_0_4",
  prediction_times = seq(0, 60, 6), horizon = 60,
  folds = 5L, bootstrap = 100L, bootstrap_stability = 0.90,
  mice_m = 20L, mice_iterations = 20L,
  min_n = 10000L, min_all_deaths = 1500L, min_cvd_deaths = 350L,
  source_checked = "2026-09-04",
  # All these rows need evidence, not merely TRUE flags, before consumption.
  audit_file = "metadata/readiness.csv"
)
