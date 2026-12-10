options(stringsAsFactors=FALSE)
suppressPackageStartupMessages({library(haven);library(dplyr)})
dir.create("results/full14_resource_rescue",recursive=TRUE,showWarnings=FALSE)

# Outcome-blind candidate only. It is not promoted to the formal FULL14 panel
# unless every preregistered resource gate passes.
bridge<-read.csv("metadata/full14_resource_rescue/FII_FNDDS_2005_2014_CROSSWALK_CANDIDATE.csv") %>%
  transmute(cycle,Food_code,FII_per_100g,source=paste0("OFFICIAL_USDA_RECONSTRUCTION:",flavonoid_method))
publisher<-read.csv("metadata/full14_sources/FII_food_code_crosswalk.csv") %>%
  transmute(Food_code=as.numeric(food_code),FII_per_100g=FII_raw_per_100g,
            source="PUBLISHER_SUPPLEMENT_EXACT_FOOD_CODE")
ids<-readRDS("results/final_method_freeze/official_prevent_rescued_eligible.rds")$SEQN
versions<-data.frame(cycle=c("2005-2006","2007-2008","2009-2010","2011-2012","2013-2014"),
 year=c(2005,2007,2009,2011,2013),suffix=c("D","E","F","G","H"))
scores<-list();coverage<-list();crosswalks<-list()
for(i in seq_len(nrow(versions))){
  vv<-versions[i,]
  cw<-bind_rows(filter(bridge,cycle==vv$cycle),publisher %>% mutate(cycle=vv$cycle)) %>%
    arrange(desc(grepl("OFFICIAL_USDA",source))) %>% distinct(Food_code,.keep_all=TRUE)
  crosswalks[[i]]<-cw
  q<-read_xpt(sprintf("data/raw/%s/DR1IFF_%s.xpt",vv$year,vv$suffix)) %>% filter(SEQN%in%ids) %>%
    transmute(SEQN,Food_code=DR1IFDCD,grams=DR1IGRMS,kcal=DR1IKCAL) %>% left_join(cw,by="Food_code")
  pp<-q %>% group_by(SEQN) %>% summarise(cycle=vv$cycle,food_lines=n(),matched_food_lines=sum(!is.na(FII_per_100g)),
    energy_coverage=sum(kcal[!is.na(FII_per_100g)],na.rm=TRUE)/sum(kcal,na.rm=TRUE),
    complete=all(!is.na(FII_per_100g)),FII=sum(FII_per_100g*grams/100,na.rm=TRUE),.groups="drop") %>%
    mutate(FII=ifelse(complete,FII,NA_real_))
  scores[[i]]<-pp
  coverage[[i]]<-pp %>% summarise(cycle=vv$cycle,N=n(),complete_N=sum(complete),complete_fraction=mean(complete),
    median_participant_energy_coverage=median(energy_coverage),min_participant_energy_coverage=min(energy_coverage)) %>%
    mutate(reported_food_line_fraction=mean(!is.na(q$FII_per_100g)),
           reported_energy_fraction=sum(q$kcal[!is.na(q$FII_per_100g)],na.rm=TRUE)/sum(q$kcal,na.rm=TRUE))
}
write.csv(bind_rows(crosswalks),"metadata/full14_resource_rescue/FII_FIVE_CYCLE_CROSSWALK_CANDIDATE_WITH_PUBLISHER_FALLBACK.csv",row.names=FALSE)
write.csv(bind_rows(scores),"results/full14_resource_rescue/FII_PARTICIPANT_SCORES_OUTCOME_BLIND_CANDIDATE.csv",row.names=FALSE)
write.csv(bind_rows(coverage),"results/full14_resource_rescue/FII_PARTICIPANT_SCORE_COVERAGE.csv",row.names=FALSE)
covtab<-bind_rows(coverage)
parity<-read.csv("results/full14_resource_rescue/FII_OFFICIAL_BRIDGE_FII_PARITY.csv")
gate<-read.csv("metadata/full14_resource_rescue/FII_OFFICIAL_BRIDGE_GATE.csv")
getthr<-function(x)gate$threshold[gate$criterion==x]
checks<-data.frame(
  criterion=c("official_validation_correlation_min","official_validation_ICC_min","participant_complete_each_cycle_min","reported_food_line_coverage_each_cycle_min","reported_energy_coverage_each_cycle_min"),
  threshold=c(getthr("official_validation_correlation_min"),getthr("official_validation_ICC_min"),getthr("participant_complete_each_cycle_min"),getthr("reported_food_line_coverage_each_cycle_min"),getthr("reported_energy_coverage_each_cycle_min")),
  observed=c(parity$correlation,parity$ICC_A1,min(covtab$complete_fraction),min(covtab$reported_food_line_fraction),min(covtab$reported_energy_fraction))
) %>% mutate(pass=observed>=threshold)
write.csv(checks,"results/full14_resource_rescue/FII_COMBINED_RESOURCE_GATE_RESULT.csv",row.names=FALSE)
print(covtab);print(checks)
