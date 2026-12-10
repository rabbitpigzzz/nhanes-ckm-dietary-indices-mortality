suppressPackageStartupMessages({library(haven); library(dplyr); library(dietaryindex)})
source("R/core.R")
dir.create("results/full14", recursive=TRUE, showWarnings=FALSE)
dir.create("metadata/full14", recursive=TRUE, showWarnings=FALSE)

base <- readRDS("results/final_method_freeze/official_prevent_rescued_eligible.rds")
stopifnot(nrow(base)==19427L, !anyDuplicated(base$SEQN), all(base$eligible))
ids <- base$SEQN
cycles <- c(`2005`="D",`2007`="E",`2009`="F",`2011`="G",`2013`="H")
codes <- c(`2005`="0506",`2007`="0708",`2009`="0910",`2011`="1112",`2013`="1314")
tot_l <- iff_l <- fpt_l <- fpi_l <- list()
for(y in names(cycles)){
  s <- cycles[[y]]; cd <- codes[[y]]
  tot <- as.data.frame(read_xpt(sprintf("data/raw/%s/DR1TOT_%s.xpt",y,s)))
  iff <- as.data.frame(read_xpt(sprintf("data/raw/%s/DR1IFF_%s.xpt",y,s)))
  fpt <- as.data.frame(read_sas(sprintf("data/raw/fped/FPED_DR1TOT_%s_sas/fped_dr1tot_%s.sas7bdat",cd,cd)))
  fpi <- as.data.frame(read_sas(sprintf("data/raw/fped/FPED_DR1IFF_%s_sas/fped_dr1iff_%s.sas7bdat",cd,cd)))
  tot <- tot[tot$SEQN %in% ids,]; iff <- iff[iff$SEQN %in% ids,]
  fpt <- fpt[fpt$SEQN %in% ids,]; fpi <- fpi[fpi$SEQN %in% ids,]
  stopifnot(!anyDuplicated(tot$SEQN),!anyDuplicated(fpt$SEQN),!anyDuplicated(paste(iff$SEQN,iff$DR1ILINE)),!anyDuplicated(paste(fpi$SEQN,fpi$DR1ILINE)))
  mi <- match(paste(iff$SEQN,iff$DR1ILINE),paste(fpi$SEQN,fpi$DR1ILINE))
  stopifnot(!anyNA(mi), all(iff$DR1IFDCD==fpi$DR1IFDCD[mi]))
  tot$cycle_start <- as.integer(y); iff$cycle_start <- as.integer(y); fpt$cycle_start <- as.integer(y); fpi$cycle_start <- as.integer(y)
  tot_l[[y]]<-tot;iff_l[[y]]<-iff;fpt_l[[y]]<-fpt;fpi_l[[y]]<-fpi
}
tot <- bind_rows(tot_l); iff <- bind_rows(iff_l); fpt <- bind_rows(fpt_l); fpi <- bind_rows(fpi_l)
stopifnot(nrow(tot)==nrow(base),nrow(fpt)==nrow(base),setequal(tot$SEQN,ids),setequal(fpt$SEQN,ids))

# Participant-level FPED and nutrient inputs.
x <- fpt %>% select(SEQN,cycle_start,starts_with("DR1T_")) %>%
  inner_join(tot %>% select(SEQN, DR1TKCAL,DR1TPROT,DR1TCARB,DR1TFIBE,DR1TTFAT,DR1TATOC,DR1TVARA,DR1TACAR,DR1TBCAR,DR1TCRYP,DR1TLYCO,DR1TLZ,DR1TVC,DR1TZINC,DR1TSELE),by="SEQN")
stopifnot(nrow(x)==nrow(base),all(x$DR1TKCAL>0))

# Line classifications are frozen before outcomes are joined.
line <- fpi %>% select(SEQN,DR1ILINE,DR1IFDCD,DESCRIPTION,starts_with("DR1I_")) %>%
  inner_join(iff %>% select(SEQN,DR1ILINE,DR1IGRMS,DR1IKCAL,DR1IFIBE,DR1ITFAT),by=c("SEQN","DR1ILINE"),suffix=c("_fped","_nhanes"))
d <- tolower(line$DESCRIPTION); fc <- sprintf("%08d",as.integer(line$DR1IFDCD))
line$is_tea_coffee <- grepl("coffee|tea,|tea ",d) & !grepl("sweetened|sugar|milk shake|smoothie",d)
line$is_ssb <- grepl("soft drink|soda|fruit drink|energy drink|sports drink|sweetened.*tea|tea.*sweetened|sweetened.*coffee|coffee.*sweetened|lemonade|punch",d) & !grepl("diet|sugar free|sugar-free|unsweetened",d)
line$is_sweet <- grepl("cake|cookie|pie|candy|chocolate|pudding|dessert|ice cream|sweet roll|doughnut|donut|pastry|brownie|frosting|syrup",d)
line$is_misc_animal <- grepl("pizza|mayonnaise|creamy .*dressing|cream dressing",d)
line$is_avocado <- grepl("avocado",d)
line$is_broccoli <- grepl("broccoli",d)
line$is_chickpea <- grepl("chickpea|chick pea|garbanzo",d)
line$is_coffee <- grepl("coffee",d)
line$is_cranberry <- grepl("cranberr",d)
line$is_fermented_dairy <- grepl("yogurt|yoghurt|kefir|buttermilk|cheese",d)
line$is_green_tea <- grepl("green tea",d)
line$is_soybean <- grepl("soybean|soy bean|tofu|soy milk|soymilk|edamame",d)

sum_if <- function(v,flag) ifelse(any(is.na(v)),NA_real_,sum(v[flag],na.rm=TRUE))
lg <- line %>% group_by(SEQN) %>% summarise(
  tea_coffee_g=sum_if(DR1IGRMS,is_tea_coffee), ssb_g=sum_if(DR1IGRMS,is_ssb), sweets_g=sum_if(DR1IGRMS,is_sweet), misc_animal_g=sum_if(DR1IGRMS,is_misc_animal),
  avocado_g=sum_if(DR1IGRMS,is_avocado),broccoli_g=sum_if(DR1IGRMS,is_broccoli),chickpea_g=sum_if(DR1IGRMS,is_chickpea),coffee_g=sum_if(DR1IGRMS,is_coffee),cranberry_g=sum_if(DR1IGRMS,is_cranberry),fermented_dairy_g=sum_if(DR1IGRMS,is_fermented_dairy),green_tea_g=sum_if(DR1IGRMS,is_green_tea),soybean_g=sum_if(DR1IGRMS,is_soybean),.groups="drop")
x <- x %>% left_join(lg,by="SEQN")

# PDI family: original 18 groups, energy-density standardized, zero plus four
# nonzero categories. Raw component definitions are retained for later fold-only fitting.
x <- x %>% mutate(
  pdi_whole_grain=DR1T_G_WHOLE, pdi_fruit=pmax(DR1T_F_TOTAL-DR1T_F_JUICE,0),
  pdi_vegetable=pmax(DR1T_V_TOTAL-DR1T_V_STARCHY_TOTAL-DR1T_V_LEGUMES,0), pdi_nuts=DR1T_PF_NUTSDS,
  pdi_legumes=DR1T_PF_LEGUMES+DR1T_PF_SOY, pdi_veg_oils=DR1T_OILS, pdi_tea_coffee=tea_coffee_g,
  pdi_fruit_juice=DR1T_F_JUICE,pdi_refined_grain=DR1T_G_REFINED,pdi_potato=DR1T_V_STARCHY_POTATO,
  pdi_ssb=ssb_g,pdi_sweets=sweets_g,pdi_animal_fat=DR1T_SOLID_FATS,pdi_dairy=DR1T_D_TOTAL,pdi_eggs=DR1T_PF_EGGS,
  pdi_fish=DR1T_PF_SEAFD_HI+DR1T_PF_SEAFD_LOW,pdi_meat=DR1T_PF_MEAT+DR1T_PF_CUREDMEAT+DR1T_PF_ORGAN+DR1T_PF_POULT,pdi_misc_animal=misc_animal_g)
pdi_cols <- grep("^pdi_",names(x),value=TRUE)
x[pdi_cols] <- lapply(x[pdi_cols],function(v)v/x$DR1TKCAL*1000)
zero_quartile_score <- function(v,sex){
  out<-rep(NA_integer_,length(v));
  for(g in unique(sex)){
    ii<-which(sex==g & !is.na(v)); pos<-ii[v[ii]>0]; out[ii[v[ii]==0]]<-1L
    if(length(pos)){q<-quantile(v[pos],c(.25,.5,.75),na.rm=TRUE,type=7);out[pos]<-2L+findInterval(v[pos],q)}
  };out
}
sex <- base$sex[match(x$SEQN,base$SEQN)]
sex_phdi <- ifelse(sex=="Female",2L,ifelse(sex=="Male",1L,NA_integer_))
stopifnot(!anyNA(sex_phdi))
pcs <- as.data.frame(lapply(x[pdi_cols],zero_quartile_score,sex=sex));names(pcs)<-sub("^pdi_","pdi_component_",names(pcs))
healthy <- paste0("pdi_component_",c("whole_grain","fruit","vegetable","nuts","legumes","veg_oils","tea_coffee"))
unhealthy <- paste0("pdi_component_",c("fruit_juice","refined_grain","potato","ssb","sweets"))
animal <- paste0("pdi_component_",c("animal_fat","dairy","eggs","fish","meat","misc_animal"))
x$PDI <- rowSums(cbind(pcs[healthy],pcs[unhealthy],6-pcs[animal]))
x$hPDI <- rowSums(cbind(pcs[healthy],6-pcs[unhealthy],6-pcs[animal]))
x$uPDI <- rowSums(cbind(6-pcs[healthy],pcs[unhealthy],6-pcs[animal]))
stopifnot(all(x$PDI>=18&x$PDI<=90),all(x$hPDI>=18&x$hPDI<=90),all(x$uPDI>=18&x$uPDI<=90))

# PHDI: published Frank/Bui 0-140 score. Conversion from FPED equivalents to
# grams uses documented USDA standard-equivalent factors; lack of the authors'
# flattened FPEID table is explicitly a WARNING in the audit.
healthy_score <- function(v,maxv,maxscore=10)pmin(maxscore,pmax(0,v/maxv*maxscore))
moderation_score <- function(v,low,high)10*pmin(1,pmax(0,(high-v)/(high-low)))
wg_target <- ifelse(sex==2,75,90)
ph <- data.frame(
  wg=x$DR1T_G_WHOLE*16, fruit=pmax(x$DR1T_F_TOTAL-x$DR1T_F_JUICE,0)*140,
  nonstarchy=pmax(x$DR1T_V_TOTAL-x$DR1T_V_STARCHY_TOTAL-x$DR1T_V_LEGUMES,0)*85,
  nuts=x$DR1T_PF_NUTSDS*14.175, nonsoy=x$DR1T_PF_LEGUMES*14.175, soy=x$DR1T_PF_SOY*14.175,
  unsat=100*x$DR1T_OILS*9/x$DR1TKCAL, starchy=x$DR1T_V_STARCHY_TOTAL*130,dairy=x$DR1T_D_TOTAL,
  redproc=(x$DR1T_PF_MEAT+x$DR1T_PF_CUREDMEAT+x$DR1T_PF_ORGAN)*28.35,poultry=x$DR1T_PF_POULT*28.35,
  eggs=x$DR1T_PF_EGGS*50,fish=(x$DR1T_PF_SEAFD_HI+x$DR1T_PF_SEAFD_LOW)*28.35,
  sat=100*x$DR1T_SOLID_FATS*9/x$DR1TKCAL,sugarjuice=100*((x$DR1T_ADD_SUGARS*4.2*4)+(x$DR1T_F_JUICE*114))/x$DR1TKCAL)
# Use the published/validated dietaryindex implementation for component
# thresholds. Inputs remain the frozen NHANES/FPED day-1 component mapping.
ph_pkg <- dietaryindex::PHDI(
  SERV_DATA=ph, RESPONDENTID=x$SEQN, GENDER=sex_phdi, TOTALKCAL_PHDI=x$DR1TKCAL,
  WGRAIN_SERV_PHDI=ph$wg, STARCHY_VEG_SERV_PHDI=ph$starchy,
  VEG_SERV_PHDI=ph$nonstarchy, FRT_SERV_PHDI=ph$fruit,
  DAIRY_SERV_PHDI=ph$dairy*245, REDPROC_MEAT_SERV_PHDI=ph$redproc,
  POULTRY_SERV_PHDI=ph$poultry, EGG_SERV_PHDI=ph$eggs,
  FISH_SERV_PHDI=ph$fish, NUTS_SERV_PHDI=ph$nuts,
  LEGUMES_SERV_PHDI=ph$nonsoy, SOY_SERV_PHDI=ph$soy,
  ADDED_FAT_UNSAT_SERV_PHDI=ph$unsat,
  ADDED_FAT_SAT_TRANS_SERV_PHDI=ph$sat,
  ADDED_SUGAR_SERV_PHDI=ph$sugarjuice
)
x$PHDI <- ph_pkg$PHDI_ALL[match(x$SEQN,ph_pkg$RESPONDENTID)]
stopifnot(all(x$PHDI>=0&x$PHDI<=140))

# CDAI: six food-only antioxidant measures, standardized in the frozen eligible population.
x$total_carotenoids <- rowSums(x[c("DR1TACAR","DR1TBCAR","DR1TCRYP","DR1TLYCO","DR1TLZ")])
cdvars<-c("DR1TVARA","DR1TVC","DR1TATOC","total_carotenoids","DR1TZINC","DR1TSELE")
x$CDAI <- rowSums(as.data.frame(lapply(x[cdvars],function(v)(v-mean(v))/sd(v))))

# DI-GM: audited 14 components. Unlike the package wrapper, total-fat percent
# is computed from daily totals, not summed line-specific percentages.
digm_in <- data.frame(SEQN=x$SEQN,sex=sex,avocado=x$avocado_g,broccoli=x$broccoli_g,chickpea=x$chickpea_g,coffee=x$coffee_g,cranberry=x$cranberry_g,fermented_dairy=x$fermented_dairy_g,fiber=x$DR1TFIBE,green_tea=x$green_tea_g,soybean=x$soybean_g,whole_grain=x$DR1T_G_WHOLE,total_fat_pct=100*x$DR1TTFAT*9/x$DR1TKCAL,processed_meat=x$DR1T_PF_CUREDMEAT,red_meat=x$DR1T_PF_MEAT,refined_grain=x$DR1T_G_REFINED)
dg <- dietaryindex::DI_GM(digm_in,digm_in$SEQN,digm_in$sex,digm_in$avocado,digm_in$broccoli,digm_in$chickpea,digm_in$coffee,digm_in$cranberry,digm_in$fermented_dairy,digm_in$fiber,digm_in$green_tea,digm_in$soybean,digm_in$whole_grain,digm_in$total_fat_pct,digm_in$processed_meat,digm_in$red_meat,digm_in$refined_grain)
x$`DI-GM` <- dg$DI_GM_TOTAL[match(x$SEQN,dg$RESPONDENTID)]
stopifnot(all(x$`DI-GM`>=0&x$`DI-GM`<=14))

# FII/FISI1 using the publisher's public 9,229-code supplementary table.
fii <- read.csv("metadata/full14_sources/FII_food_code_crosswalk.csv",check.names=FALSE)
line$fii <- fii$FII_raw_per_100g[match(as.integer(line$DR1IFDCD),as.integer(fii$food_code))]
line$fii_unmatched <- is.na(line$fii)
line$cycle_start <- iff$cycle_start[match(paste(line$SEQN,line$DR1ILINE),paste(iff$SEQN,iff$DR1ILINE))]
covtab <- line %>% group_by(cycle_start) %>% summarise(lines=n(),unmatched_lines=sum(fii_unmatched),energy=sum(DR1IKCAL),unmatched_energy=sum(DR1IKCAL[fii_unmatched]),unmatched_energy_pct=100*unmatched_energy/energy,.groups="drop")
write.csv(covtab,"metadata/full14/FII_CROSS_CYCLE_COVERAGE.csv",row.names=FALSE)
unmatched_codes<-line %>% filter(fii_unmatched) %>% group_by(cycle_start,DR1IFDCD,DESCRIPTION) %>% summarise(reported_lines=n(),participants=n_distinct(SEQN),energy_kcal=sum(DR1IKCAL),.groups="drop") %>% arrange(cycle_start,desc(energy_kcal))
write.csv(unmatched_codes,"metadata/full14/FII_UNMATCHED_CODE_AUDIT.csv",row.names=FALSE)
fis <- line %>% group_by(SEQN) %>% summarise(FII=if(any(fii_unmatched)) NA_real_ else sum(fii*DR1IGRMS/100),.groups="drop")
x$FII <- fis$FII[match(x$SEQN,fis$SEQN)]

# KDR: retain higher=more ketogenic raw direction; RCS is gated with formal models.
netcarb <- pmax(x$DR1TCARB-x$DR1TFIBE,0)
x$KDR <- (0.9*x$DR1TTFAT+0.46*x$DR1TPROT)/(0.1*x$DR1TTFAT+0.58*x$DR1TPROT+netcarb)
stopifnot(all(is.finite(x$KDR)),all(x$KDR>=0&x$KDR<=9))

# Preserve raw inputs and calculated scores independently of the outcome gate.
scores <- base[,c("SEQN","mAHEI2010","HEI2020","DASH","aMED","DII")]
for(v in c("PDI","hPDI","uPDI","PHDI","CDAI","DI-GM","FII","KDR"))scores[[v]]<-x[[v]][match(scores$SEQN,x$SEQN)]
scores$`NOVA-UPF` <- NA_real_
saveRDS(scores,"data/derived/full14_scores_gate.rds")
saveRDS(list(pdi_raw=x[c("SEQN",pdi_cols)],phdi_raw=cbind(SEQN=x$SEQN,ph),cdai_raw=x[c("SEQN",cdvars)],digm_raw=digm_in),"data/derived/full14_score_inputs.rds")

# Auditable cycle-specific code sets for description-based components.
flags<-c("is_tea_coffee","is_ssb","is_sweet","is_misc_animal","is_avocado","is_broccoli","is_chickpea","is_coffee","is_cranberry","is_fermented_dairy","is_green_tea","is_soybean")
codeaudit<-unique(line[c("cycle_start","DR1IFDCD","DESCRIPTION",flags)])
write.csv(codeaudit,"metadata/full14/CYCLE_SPECIFIC_FOOD_CODE_MAPPING.csv",row.names=FALSE)

status <- c(rep("PASS",4),rep("WARNING",4),"PASS","PASS","WARNING","FAIL","FAIL","PASS")
score_names<-c("modified AHEI-2010","HEI-2020","DASH","aMED","PDI","hPDI","uPDI","PHDI","DII","CDAI","DI-GM","NOVA-UPF","FII","KDR")
cols<-c("mAHEI2010","HEI2020","DASH","aMED","PDI","hPDI","uPDI","PHDI","DII","CDAI","DI-GM","NOVA-UPF","FII","KDR")
theomin<-c(0,0,8,0,18,18,18,0,NA,NA,0,0,NA,0);theomax<-c(100,100,40,9,90,90,90,140,NA,NA,14,100,NA,9)
compn<-c(10,13,8,9,18,18,18,14,27,6,14,1,39,3)
audit<-do.call(rbind,lapply(seq_along(cols),function(i){v<-scores[[cols[i]]];q<-if(all(is.na(v)))rep(NA,5)else quantile(v,c(0,.25,.5,.75,1),na.rm=T);data.frame(score=score_names[i],N_available=sum(!is.na(v)),missing_N=sum(is.na(v)),mean=mean(v,na.rm=T),SD=sd(v,na.rm=T),median=q[3],IQR=q[4]-q[2],min=q[1],max=q[5],theoretical_min=theomin[i],theoretical_max=theomax[i],component_count=compn[i],status=status[i],note=switch(score_names[i],PDI="Original 18-group construct; NHANES line-description mapping is reproducible but not independently validated",hPDI="Original 18-group construct; NHANES line-description mapping is reproducible but not independently validated",uPDI="Original 18-group construct; NHANES line-description mapping is reproducible but not independently validated",PHDI="Published scoring exact; food-equivalent-to-gram conversion lacks authors' flattened FPEID output",`DI-GM`="dietaryindex 2.1 score with cycle-specific description mapping; total-fat wrapper bug corrected algebraically",`NOVA-UPF`="Official NCI cross-cycle NOVA database requires approved proposal; journal supplement contains category descriptions but no food/SR code crosswalk",FII="Publisher crosswalk does not span the five older FNDDS versions: only 630 participants have complete food-code coverage; unmatched energy is 12.6%-24.0% by cycle", ""),row.names=NULL)}))
audit$mean[!is.finite(audit$mean)]<-NA;audit$SD[!is.finite(audit$SD)]<-NA
write.csv(audit,"results/full14/FULL14_SCORE_AUDIT.csv",row.names=FALSE)
