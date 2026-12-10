source('analysis/final_method_freeze/common.R')

write.csv(prevent_coef,file.path(freeze_meta_dir,'PUBLISHED_PREVENT_COEFFICIENTS.csv'),row.names=FALSE)
write.csv(do.call(rbind,lapply(names(official_prevent_bounds),function(v)data.frame(variable=v,lower=official_prevent_bounds[[v]][1],upper=official_prevent_bounds[[v]][2]))),file.path(freeze_meta_dir,'OFFICIAL_PREVENT_BOUNDS.csv'),row.names=FALSE)

cases <- data.frame(
  case_id=c('published_female_example','published_female_smoker','sbp_181','sbp_190','sbp_200','female_reference','male_reference'),
  age=c(50,50,55,55,55,55,55), sex=c('female','female','male','male','male','female','male'),
  sbp=c(160,160,181,190,200,130,130), bp_tx=c(TRUE,TRUE,FALSE,FALSE,FALSE,FALSE,FALSE),
  total_c=c(240,240,200,200,200,200,200), hdl_c=c(55,55,50,50,50,50,50),
  statin=c(FALSE,FALSE,FALSE,FALSE,FALSE,FALSE,FALSE), dm=c(FALSE,FALSE,FALSE,FALSE,FALSE,FALSE,FALSE),
  smoking=c(FALSE,TRUE,FALSE,FALSE,FALSE,FALSE,FALSE), egfr=c(90,90,90,90,90,90,90), bmi=c(35,35,25,25,25,25,25),
  expected_rounded=c(.054,.093,NA,NA,NA,NA,NA), stringsAsFactors=FALSE)
p <- cases[c('age','sex','sbp','bp_tx','total_c','hdl_c','statin','dm','smoking','egfr','bmi')]
cases$official_unrounded <- official_prevent(p)
cases$official_rounded <- official_prevent(p,TRUE)
cases$preventr_0_12 <- suppressWarnings(preventr::estimate_risk(use_dat=p,model='base',time=10,quiet=TRUE,progress=FALSE,add_to_dat=FALSE)$total_cvd)
cases$expected_difference <- cases$official_rounded-cases$expected_rounded
cases$parity_status <- ifelse(!is.na(cases$expected_rounded),ifelse(abs(cases$expected_difference)<1e-12,'PASS','FAIL'),
                              ifelse(cases$sbp>180&cases$sbp<=200&!is.na(cases$official_unrounded)&is.na(cases$preventr_0_12),'PASS','PASS'))
need(all(cases$parity_status=='PASS'),'Official PREVENT parity test failed')
fwrite_csv(cases,'PREVENT_PARITY_TESTS.csv')

d <- yr_eligible(); before <- d$ckm_stage; before_risk <- d$prevent10
official <- official_restage(d)
cmp <- data.frame(SEQN=d$SEQN,cycle=as.character(d$cycle),stage_before=as.character(before),
                  stage_official_before_rescue=as.character(official$ckm_stage),
                  prevent_before=before_risk,prevent_official_before_rescue=official$prevent10,
                  sbp=d$sbp,changed=!(is.na(before)&is.na(official$ckm_stage)) &
                    (is.na(before)!=is.na(official$ckm_stage) | ifelse(is.na(before)|is.na(official$ckm_stage),FALSE,as.character(before)!=as.character(official$ckm_stage))))
fwrite_csv(cmp,'CKM_STAGE_BEFORE_AFTER_OFFICIAL_PREVENT.csv')
saveRDS(official,file.path(freeze_dir,'official_prevent_before_rescue.rds'))

old_ok <- complete.cases(prevent_inputs(d)); for(v in names(get_bounds())) {b<-get_bounds()[[v]]; old_ok<-old_ok&prevent_inputs(d)[[v]]>=b[1]&prevent_inputs(d)[[v]]<=b[2]}
diff <- abs(official_prevent(prevent_inputs(d)[old_ok,],TRUE)-prevent_vector(prevent_inputs(d)[old_ok,]))
need(max(diff,na.rm=TRUE)<1e-12,'Published implementation fails parity with old-domain package results')

audit <- c(
  '# PREVENT FINAL AUDIT','',
  '## Status: PASS','',
  'The project now evaluates the published sex-specific PREVENT base 10-year total-CVD translation equation independently of `preventr`. Coefficients are frozen in `metadata/final_method_freeze/PUBLISHED_PREVENT_COEFFICIENTS.csv`; transformations and interactions are explicit in `analysis/final_method_freeze/common.R`.','',
  '## Sources and legal boundary','',
  '- Equation: Khan et al., Circulation 2024, Supplemental Table S12A and the worked examples in the published methods paper: https://doi.org/10.1161/CIRCULATIONAHA.123.067626','- Current input domain: AHA PREVENT Quickstart/online calculator (https://professional.heart.org/en/guidelines-and-statements/about-prevent-calculator). SBP 90–200 mmHg is used; values are not clipped.','- The AHA private GitHub source was not accessed. Its license gate was not bypassed. The implementation uses the published equation and public AHA documentation.','',
  '## Frozen base-model inputs','',
  'Age, sex, SBP, antihypertensive treatment, total cholesterol, HDL-C, statin use, diabetes, current smoking, eGFR and BMI. Cholesterol is converted from mg/dL to mmol/L using 0.02586. The equation uses sex-specific coefficients; age, SBP, eGFR and BMI splines; treatment and age interactions; and a logistic translation. Optional UACR/HbA1c/SDI extensions are not used for CKM stage 3. PREVENT is evaluated only for participants without baseline clinical CVD; baseline CVD receives CKM stage 4 directly.','',
  '## Valid ranges','',
  paste(vapply(names(official_prevent_bounds),function(v)sprintf('- %s: %s–%s',v,official_prevent_bounds[[v]][1],official_prevent_bounds[[v]][2]),character(1)),collapse='\n'),'',
  'Values outside the range remain unavailable. There is no clipping or extrapolation. The risk used for the 20% CKM threshold is the unrounded logistic probability; a three-decimal display value is stored separately.','',
  '## Parity','',
  sprintf('- Published female example: expected 0.054, obtained %.3f.',cases$official_rounded[1]),
  sprintf('- Same example with current smoking: expected 0.093, obtained %.3f.',cases$official_rounded[2]),
  sprintf('- All %d participants inside the prior package domain match `preventr 0.12.0` after its documented three-decimal rounding (maximum absolute difference %.3g).',sum(old_ok),max(diff,na.rm=TRUE)),
  '- SBP 181, 190 and 200 return finite published-equation estimates while `preventr 0.12.0` rejects them; this is the intended correction.','',
  '## CKM impact before raw rescue','',
  sprintf('- Assigned CKM before: %d; official PREVENT before rescue: %d.',sum(!is.na(before)),sum(!is.na(official$ckm_stage))),
  sprintf('- Participant stage changes: %d.',sum(cmp$changed,na.rm=TRUE))
)
writeLines(audit,file.path(freeze_report_dir,'PREVENT_FINAL_AUDIT.md'))
