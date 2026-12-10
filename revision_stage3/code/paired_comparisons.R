# Stage 3 only: derive four paired contrasts from authenticated saved estimates.
# No original script is sourced and no model/CV/replication is fitted or generated.
options(stringsAsFactors = FALSE, digits = 17)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
out <- normalizePath(args[1], mustWork = TRUE)
p <- '.'
corr <- file.path(p, 'corrections/full14_prediction_resampling_20261022')
read <- function(f, ...) read.csv(f, check.names = FALSE, na.strings = c('NA'), ...)
write <- function(z, name) write.csv(z, file.path(out, 'results', name), row.names = FALSE, na = '')
checks <- list()
check <- function(id, ok, evidence, status = 'PASS') {
  ok <- isTRUE(ok)
  checks[[length(checks)+1L]] <<- data.frame(check=id, status=if(ok) status else 'FAIL', evidence=evidence)
  if(!ok) { write(do.call(rbind,checks), 'VALIDATION.csv'); stop(id, ': ', evidence) }
}
key <- function(x) as.character(interaction(x$cycle,x$SDMVSTRA,x$SDMVPSU,drop=TRUE))
stratum <- function(x) as.character(interaction(x$cycle,x$SDMVSTRA,drop=TRUE))
scope <- read(file.path(out, 'results/LOCKED_COMPARISON_SCOPE.csv'))
samples <- readRDS(file.path(p, 'data/derived/full14_formal/FULL14_COMMON_SAMPLES.rds'))
bundle <- readRDS(file.path(corr, 'metadata/FULL14_SHARED_REPLICATE_MULTIPLIERS.rds'))
original_bundle <- readRDS(file.path(p,'metadata/full14_resampling/FULL14_SHARED_REPLICATE_MULTIPLIERS.rds'))
check('shared_original_corrected_bundle', identical(bundle,original_bundle), 'Original and corrected shared PSU multiplier bundles identical.')
check('replicate_parameters', ncol(bundle$rao_wu)==500L && ncol(bundle$fay)==80L &&
        bundle$fay_scale==1 && all(bundle$fay_rscales==1) && isTRUE(bundle$fay_mse),
      'Rao-Wu B=500; balanced Fay B=80, scale=1, all rscales=1, mse=TRUE.')
check('PSU_frame', nrow(bundle$psu)==154L && length(unique(bundle$psu$stratum_id))==75L &&
        identical(rownames(bundle$fay),as.character(bundle$psu$psu_id)), '154 cycle-nested PSU, 75 strata; matrix row names match saved PSU frame.')
for(method in c('RAO_WU','FAY')) {
  filename <- if(method=='RAO_WU') 'FULL14_ALLCAUSE_RAO_WU_REPLICATE_WEIGHTS.csv' else 'FULL14_CVD_FAY_REPLICATE_WEIGHTS.csv'
  w <- read(file.path(p, 'results/full14_resampling', filename),
            colClasses=c(stratum_id='character',psu_id='character'))
  mat <- if(method=='RAO_WU') bundle$rao_wu else bundle$fay
  ri <- match(as.character(w$psu_id), rownames(mat)); ci <- as.integer(w$replicate)
  check(paste0(method,'_saved_weights'), nrow(w)==length(mat) && !anyNA(ri) &&
          !anyDuplicated(paste(ri,ci)) && max(abs(w$replicate_multiplier-mat[cbind(ri,ci)]))<1e-12,
        'Every saved CSV replicate multiplier matches the RDS by PSU key and replicate ID.')
  if(method=='RAO_WU') {
    mh <- as.numeric(table(bundle$psu$stratum_id)[as.character(w$stratum_id)])
    groups <- interaction(w$stratum_id,w$replicate,drop=TRUE)
    counts <- tapply(w$draw_count, groups, sum)
    mh_group <- tapply(mh, groups, function(x)unique(x))
    check('Rao_Wu_draw_counts', all(w$draw_count>=0) && all(w$draw_count==floor(w$draw_count)) &&
            max(abs(w$replicate_multiplier-w$draw_count*mh/(mh-1)))<1e-12 && all(counts==mh_group-1),
          'Within-stratum m_h-1 draws and m_h/(m_h-1) multiplier relationship verified without drawing new PSUs.')
  }
}
sample_rows <- list(); fay_design_rows <- list()
foldmap <- read(file.path(p,'results/full14_formal/FULL14_PSU_CV_FOLDS.csv'))
for(nm in names(samples)) {
  x <- samples[[nm]]
  prediction <- grepl('prediction',nm); ac <- grepl('all_cause',nm)
  outcome <- if(ac) 'all_death' else 'cvd_death'
  n <- if(prediction) 15214L else 13691L
  events <- if(prediction) {if(ac) 1652L else 470L} else {if(ac) 1609L else 462L}
  check(paste0(nm,'_cohort'), nrow(x)==n && !anyDuplicated(x$SEQN) && sum(x[[outcome]])==events &&
          length(unique(key(x)))==154L && length(unique(stratum(x)))==75L,
        paste('Authenticated frozen sample: N',n,'events',events,'154 PSU, 75 strata; no sample reconstructed or changed.'))
  check(paste0(nm,'_weight'), all(is.finite(x$weight)&x$weight>0) && max(abs(x$weight-x$WTDRD1/5))<1e-10,
        'Frozen day-1 dietary weight equals WTDRD1/5 for every participant.')
  idx <- match(key(x),rownames(bundle$fay)); check(paste0(nm,'_PSU_mapping'), !anyNA(idx),'Every participant maps to the saved shared PSU bundle.')
  design <- survey::svrepdesign(data=x,weights=~weight,repweights=bundle$fay[idx,,drop=FALSE],
             type='other',combined.weights=FALSE,scale=bundle$fay_scale,rscales=bundle$fay_rscales,mse=bundle$fay_mse)
  df <- survey::degf(design)
  check(paste0(nm,'_Fay_df'), df==78L, 'Fay design reconstructed from existing weights only; survey::degf=78; no model fitting.')
  fay_design_rows[[nm]] <- data.frame(sample=nm,replicates=ncol(bundle$fay),scale=bundle$fay_scale,
      rscale_min=min(bundle$fay_rscales),rscale_max=max(bundle$fay_rscales),mse=bundle$fay_mse,
      matrix_rank=qr(bundle$fay)$rank,df=df)
  if(prediction) {
    fold <- foldmap$fold[match(x$SEQN,foldmap$SEQN)]
    cv <- readRDS(file.path(p,paste0('data/derived/full14_formal/FULL14_CV_',outcome,'.rds')))
    check(paste0(nm,'_fold'), !anyNA(fold) && identical(as.integer(fold),as.integer(cv$fold)) &&
            setequal(unique(fold),1:5) && all(tapply(fold,key(x),function(z)length(unique(z)))==1),
          'Saved full-sample CV fold assignment equals frozen map; each original PSU remains in one of five folds. Corrected replicate entry uses this map.')
  }
  sample_rows[[nm]] <- data.frame(sample=nm,N=n,events=events,strata=75,PSU=154,
      sample_identity='SHA256-authenticated frozen RDS; no participant filter or ID change',weight='WTDRD1/5')
}
write(do.call(rbind,sample_rows),'SAMPLE_AND_DESIGN_CHECKS.csv')
write(do.call(rbind,fay_design_rows),'FAY_DESIGN_PARAMETERS.csv')
std <- read(file.path(p,'results/full14_formal/FULL14_STANDARDIZATION.csv'))
pointA <- read(file.path(p,'FULL14_ASSOCIATION_POINT_ESTIMATES.csv'))
pointP <- read(file.path(p,'FULL14_PREDICTION_POINT_ESTIMATES.csv'))
raw_sources <- c(
  file.path(p,'results/full14_resampling/raw/FULL14_ALLCAUSE_ASSOCIATION_REPLICATES.csv'),
  file.path(p,'results/full14_resampling/raw/FULL14_CVD_FAY_ASSOCIATION_REPLICATES.csv'),
  file.path(corr,'results/raw/FULL14_ALLCAUSE_PREDICTION_REPLICATES_CORRECTED.csv'),
  file.path(corr,'results/raw/FULL14_CVD_FAY_PREDICTION_REPLICATES_CORRECTED.csv'))
status_sources <- sub('REPLICATES','STATUS',raw_sources)
raw_out <- list(); summaries <- list(); fay_validation <- list(); source_map <- list(); legacy <- list()
for(k in seq_len(nrow(scope))) {
  s <- scope[k,]; ac <- s$outcome=='all_death'; association <- s$analysis=='association'
  B <- if(ac) 500L else 80L
  r <- read(raw_sources[k]); st <- read(status_sources[k])
  index_col <- if(association) 'index' else 'model'
  sample_nm <- paste0(if(ac)'all_cause' else 'cvd','_',s$analysis)
  x <- samples[[sample_nm]]
  check(paste0(s$comparison_id,'_raw_family'), nrow(r)==B*(if(association)14L else 15L) &&
          !anyDuplicated(paste(r$replicate,r[[index_col]])) && all(r$status=='SUCCESS') &&
          all(r$outcome==s$outcome) && all(st$status=='SUCCESS'),
        paste('Complete saved family, unique replicate/index keys, all statuses SUCCESS; B=',B))
  a <- r[r[[index_col]]==s$first,]; b <- r[r[[index_col]]==s$second,]
  a <- a[order(a$replicate),]; b <- b[order(b$replicate),]
  check(paste0(s$comparison_id,'_paired_ids'), identical(as.integer(a$replicate),seq_len(B)) &&
          identical(a$replicate,b$replicate) && all(is.finite(a[[s$metric]])) && all(is.finite(b[[s$metric]])),
        'One finite estimate for each selected index at every identical saved replicate ID; no dropped repeats.')
  # Audit saved support against actual positive multiplier membership, using
  # counts only; no participant IDs are exported.
  mat <- if(ac)bundle$rao_wu else bundle$fay
  mult <- mat[match(key(x),rownames(mat)),,drop=FALSE]
  support <- data.frame(replicate=seq_len(B),N=colSums(mult>0),
     events=colSums((mult>0)*x[[s$outcome]]),
     PSU=apply(mult,2,function(m)length(unique(key(x)[m>0]))),
     event_PSU=apply(mult,2,function(m)length(unique(key(x)[m>0 & x[[s$outcome]]==1]))))
  sa <- if(association)st[st$index==s$first,] else st
  sb <- if(association)st[st$index==s$second,] else st
  sa<-sa[order(sa$replicate),];sb<-sb[order(sb$replicate),]
  check(paste0(s$comparison_id,'_sample_pairing'), identical(sa$replicate,sb$replicate) &&
          all(sa[,c('N','events','PSU','event_PSU')]==sb[,c('N','events','PSU','event_PSU')]) &&
          all(sa[,c('N','events','PSU','event_PSU')]==support[,c('N','events','PSU','event_PSU')]),
        'Selected indices have identical saved positive-weight support; N/events/PSU/event-PSU independently agree with frozen sample and multiplier membership.')
  if(association) {
    pp <- pointA[pointA$model=='B' & pointA$outcome_variable==s$outcome,]
    for(ii in c(s$first,s$second)) {
      aa <- pp[pp$index==ii,]; ss <- std[std$sample==sample_nm & std$index==ii,]
      check(paste0(s$comparison_id,'_scale_',ii), nrow(aa)==1L && nrow(ss)==1L &&
          abs(aa$SD-ss$SD)<1e-12 && aa$direction_multiplier==ss$direction_multiplier &&
          all(r$direction[r$index==ii]==aa$direction),
        paste('Model B; fixed full-sample directed survey SD',ss$SD,'and multiplier',ss$direction_multiplier,'match frozen constants and raw direction.'))
    }
  } else {
    pp <- pointP[pointP$outcome==s$outcome,]
    base <- r[r$model=='Base',];base<-base[order(base$replicate),]
    def <- if(ac)'60_month_Harrell' else '60_month_cause_specific_Harrell_competing_death_censored'
    check(paste0(s$comparison_id,'_prediction_definition'), all(r$c_index_definition==def) &&
        all(r$validation=='5_fold_PSU_grouped_cross_validation') &&
        max(abs(a$delta_C_index-(a$C_index-base$C_index)))<1e-12 &&
        max(abs(b$delta_C_index-(b$C_index-base$C_index)))<1e-12 &&
        max(abs((a$delta_C_index-b$delta_C_index)-(a$C_index-b$C_index)))<1e-12,
        paste(def,'; same replicate Base and validation design verified; delta-C contrast equals augmented C contrast.'))
    check(paste0(s$comparison_id,'_prediction_support'),
        all(a$N_positive==support$N) && all(b$N_positive==support$N) &&
        all(a$events==support$events) && all(b$events==support$events),
        'Saved corrected prediction metrics and statuses use identical positive-weight sample support.')
  }
  i0 <- pp[pp$index==s$first,s$metric]; j0 <- pp[pp$index==s$second,s$metric]
  check(paste0(s$comparison_id,'_scope_point'),length(i0)==1L && length(j0)==1L &&
          abs(i0-s$point_first)<1e-14 && abs(j0-s$point_second)<1e-14,
        'Full-sample point estimates exactly match the rank-only comparison lock; no recalculation of predictions or Cox coefficients.')
  D0<-i0-j0; D<-a[[s$metric]]-b[[s$metric]]
  raw_out[[k]] <- data.frame(comparison_id=s$comparison_id,outcome=s$outcome,analysis=s$analysis,
        metric=s$metric,index_i=s$first,index_j=s$second,replicate=a$replicate,
        estimate_i=a[[s$metric]],estimate_j=b[[s$metric]],paired_difference=D,
        full_sample_difference=D0,method=a$method,status_i=a$status,status_j=b$status,
        N_positive=support$N,events_positive=support$events,PSU_positive=support$PSU,
        warning_i=a$warning,warning_j=b$warning,source_path=raw_sources[k])
  if(ac) {
    ci<-as.numeric(quantile(D,c(.025,.975),type=7,names=FALSE));se<-NA_real_;variance<-NA_real_;df<-NA_real_
    method<-'Paired original-PSU Rao-Wu bootstrap percentile interval (type 7)'
  } else {
    variance <- bundle$fay_scale*sum(bundle$fay_rscales*(D-D0)^2)
    sv <- as.numeric(survey::svrVar(matrix(D,ncol=1),scale=bundle$fay_scale,
               rscales=bundle$fay_rscales,mse=bundle$fay_mse,coef=D0))
    cov <- survey::svrVar(cbind(a[[s$metric]],b[[s$metric]]),scale=bundle$fay_scale,
               rscales=bundle$fay_rscales,mse=bundle$fay_mse,coef=c(i0,j0))
    contrast_var <- as.numeric(t(c(1,-1)) %*% cov %*% c(1,-1))
    check(paste0(s$comparison_id,'_Fay_variance'),
       abs(variance-sv)<max(1e-16,abs(variance)*1e-11) &&
       abs(variance-contrast_var)<max(1e-16,abs(variance)*1e-11),
       'Manual full-point-centered paired variance agrees with survey::svrVar and covariance contrast c(1,-1).')
    df<-78;se<-sqrt(variance);ci<-D0+c(-1,1)*qt(.975,df)*se
    method<-'Balanced Fay design-based t interval (mse=TRUE; df=78)'
    fay_validation[[length(fay_validation)+1L]] <- data.frame(comparison_id=s$comparison_id,
       point_difference=D0,replicate_mean=mean(D),center_used=D0,replicates=B,
       scale=bundle$fay_scale,rscale_min=min(bundle$fay_rscales),rscale_max=max(bundle$fay_rscales),
       mse=TRUE,df=df,variance_manual=variance,variance_svrVar=sv,variance_covariance_contrast=contrast_var,
       SE=se,t_critical=qt(.975,df),CI_low=ci[1],CI_high=ci[2],status='PASS')
  }
  summaries[[k]]<-data.frame(comparison_id=s$comparison_id,outcome=s$outcome,analysis=s$analysis,
      metric=s$metric,index_i=s$first,index_j=s$second,label_i=s$first_label,label_j=s$second_label,
      point_i=i0,point_j=j0,paired_difference=D0,CI_low=ci[1],CI_high=ci[2],variance=variance,SE=se,df=df,
      attempted=B,valid_pairs=length(D),CI_method=method,includes_zero=ci[1]<=0 && ci[2]>=0,
      inference_scope='Post hoc exploratory; nominal marginal 95% interval; not selection- or multiplicity-adjusted',
      negative_means=if(association)'Index i has lower directed per-SD log HR' else 'Index i has smaller incremental C-index',
      status=if(k==1)'WARNING: inherited hPDI nuisance-convergence diagnostic; see report' else 'PASS')
  source_map[[k]]<-data.frame(comparison_id=s$comparison_id,point_source=if(association)
      file.path(p,'FULL14_ASSOCIATION_POINT_ESTIMATES.csv') else file.path(p,'FULL14_PREDICTION_POINT_ESTIMATES.csv'),
      replicate_source=raw_sources[k],status_source=status_sources[k],sample_source=file.path(p,'data/derived/full14_formal/FULL14_COMMON_SAMPLES.rds'),
      weights_source=file.path(corr,'metadata/FULL14_SHARED_REPLICATE_MULTIPLIERS.rds'),
      origin_script=if(association)file.path(p,'analysis/full14_resampling/02_association_replicates.R') else
         file.path(corr,paste0('code/',if(ac)'03_allcause' else '04_cvd','_prediction_corrected.R')))
  if(association) {
    oldfile <- file.path(p,paste0('results/full14_resampling/FULL14_',if(ac)'ALLCAUSE' else 'CVD_FAY','_PAIRED_BETA_DIFFERENCES.csv'))
    old <- read(oldfile); old<-old[(old$index_i==s$first & old$index_j==s$second) | (old$index_i==s$second & old$index_j==s$first),]
    check(paste0(s$comparison_id,'_existing_pair'),nrow(old)==1L && old$n_valid_pair==B,
          'Existing paired-beta summary locates the identical pair; its historical index order is explicitly handled.')
    sign<-if(old$index_i==s$first)1 else -1
    oldq<-if(sign==1)c(old$lower,old$median_delta_beta,old$upper) else -c(old$upper,old$median_delta_beta,old$lower)
    newq<-as.numeric(quantile(D,c(.025,.5,.975),type=7,names=FALSE))
    check(paste0(s$comparison_id,'_legacy_raw_quantile_parity'),max(abs(oldq-newq))<1e-12,
          'Raw paired quantiles reproduce saved legacy summary after orientation correction; CVD legacy quantiles NOT used as confidence limits.')
    legacy[[k]]<-data.frame(comparison_id=s$comparison_id,legacy_file=oldfile,legacy_index_i=old$index_i,
        legacy_index_j=old$index_j,orientation_multiplier=sign,max_raw_quantile_difference=max(abs(oldq-newq)),
        reused_for_CI=ac)
  }
}
raw<-do.call(rbind,raw_out);summary<-do.call(rbind,summaries)
write(raw,'PAIRED_DIFFERENCES_RAW.csv');write(summary,'PAIRED_COMPARISONS_SUMMARY.csv')
write(do.call(rbind,fay_validation),'FAY_PAIRED_VARIANCE_VALIDATION.csv')
write(do.call(rbind,source_map),'SOURCE_DATA_MAPPING.csv');write(do.call(rbind,legacy),'LEGACY_PAIR_PARITY.csv')
# Reuse the already completed exact-zero diagnostic solely to assess the
# inherited warning on the selected all-cause pair; never refit or substitute it.
diag<-read(file.path(corr,'validation/CONVERGENCE_EXACT_ZERO_DETAIL.csv'))
da<-diag[diag$index=='PHDI',];db<-diag[diag$index=='hPDI',]
da<-da[order(da$replicate),];db<-db[order(db$replicate),]
check('existing_warning_diagnostic_pair',nrow(da)==500L && nrow(db)==500L && identical(da$replicate,db$replicate) &&
      all(da$status=='SUCCESS') && all(db$status=='SUCCESS'), 'Existing diagnostic contains the selected same-replicate pair; no new refits.')
stored<-da$stored_beta-db$stored_beta; manual<-da$manual_beta-db$manual_beta
check('existing_diagnostic_stored_parity',max(abs(stored-raw$paired_difference[raw$comparison_id=='C1']))<1e-12,
      'Existing diagnostic stored coefficients match the primary raw paired differences.')
qstored<-as.numeric(quantile(stored,c(.025,.975),type=7));qmanual<-as.numeric(quantile(manual,c(.025,.975),type=7))
write(data.frame(comparison_id='C1',source=file.path(corr,'validation/CONVERGENCE_EXACT_ZERO_DETAIL.csv'),
      PHDI_existing_exact_zero_warning_replicates=sum(nchar(da$warning)>0),
      hPDI_existing_exact_zero_warning_replicates=sum(nchar(db$warning)>0),
      max_abs_pair_difference_due_to_exact_zero=max(abs(stored-manual)),
      primary_percentile_low=qstored[1],primary_percentile_high=qstored[2],
      existing_diagnostic_percentile_low=qmanual[1],existing_diagnostic_percentile_high=qmanual[2],
      primary_includes_zero=prod(sign(qstored))<0,existing_diagnostic_includes_zero=prod(sign(qmanual))<0,
      status='WARNING: nuisance warning remains in existing hPDI diagnostic; no model or frozen output changed'),
      'EXISTING_CONVERGENCE_DIAGNOSTIC_REUSE.csv')
check('C1_warning_retained',TRUE,'One hPDI exact-zero replicate retained a CKM nuisance warning in prior diagnostic; finite coefficients alone are not the validation basis. Existing diagnostic contrast checked; no warning erased.','WARNING')
write(do.call(rbind,checks),'VALIDATION.csv')
capture.output(sessionInfo(),file=file.path(out,'SESSION_INFO.txt'))
writeLines(c('No RNG draws or models run in Stage 3.','Original saved resampling seed: 20260905.',
             'Four comparisons locked from submitted full-sample point-estimate order.',
             'No P values or new FDR family computed; primary FDR unchanged.'),file.path(out,'COMPUTATION_BOUNDARY.txt'))
print(summary[,c('comparison_id','index_i','index_j','paired_difference','CI_low','CI_high','valid_pairs','includes_zero')])
