# Post hoc exploratory analysis. Run from the directory containing run_revision.R.
# Only writes to outputs/check11. First run scripts 01, 02, 06 and 08.
local({
if (!file.exists("data/analytic_full.rds")) stop("Set working directory to NHANES_MGIP_revision_R first.")
oldopt <- options(survey.lonely.psu="adjust")
on.exit(options(oldopt),add=TRUE)
suppressPackageStartupMessages({
  library(dplyr)
  library(survey)
  library(survival)
  library(splines)
  library(haven)
})
outdir <- "outputs/check11"
dir.create(outdir,showWarnings=FALSE,recursive=TRUE)
dump_csv <- function(x,name) write.csv(x,file.path(outdir,name),row.names=FALSE,na="")
df <- readRDS("data/analytic_full.rds")
stopifnot(!anyDuplicated(df$SEQN),sum(df$cc_m2,na.rm=TRUE)==7480)
mec_design <- function(x) svydesign(ids=~SDMVPSU,strata=~SDMVSTRA,weights=~wt_mec_6yr,
    nest=TRUE,data=filter(x,!is.na(wt_mec_6yr),wt_mec_6yr>0))
rhs <- "ns(RIDAGEYR,df=3) + sex + race + cycle + edu + smoking + bmi + diabetes + hypertension + base_cvd + base_cancer"
# SSOL was restricted to adults aged >=50. Immunofixation was selective.
read_ssol <- function(i){
  file <- paste0("SSOL_",LETTERS[i],".xpt")
  path <- file.path("data/raw",file)
  if(!file.exists(path)){
    dir.create("data/raw",recursive=TRUE,showWarnings=FALSE)
    url <- sprintf("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%d/DataFiles/%s",1997+2*i,file)
    temp <- tempfile(tmpdir="data/raw")
    download.file(url,temp,mode="wb")
    stopifnot("SSIMP" %in% names(read_xpt(temp,n_max=1)),file.rename(temp,path))
  }
  read_xpt(path) %>% select(SEQN,SSIMP,SSRES,SSIS,SSOL_H,SSOL_L) %>%
     mutate(across(-SEQN,~trimws(coalesce(as.character(.x),""))),
            cycle=c("1999-2000","2001-2002","2003-2004")[i],linked_ssol=TRUE)
}
ssol <- bind_rows(lapply(1:3,read_ssol))
stopifnot(!anyDuplicated(ssol$SEQN),!nrow(anti_join(ssol,df,by=c("SEQN","cycle"))))
df <- left_join(df,ssol,by=c("SEQN","cycle")) %>%
 mutate(linked_ssol=coalesce(linked_ssol,FALSE),
        spep=case_when(!linked_ssol ~ "No linked record",
            SSIS=="1" ~ "Insufficient specimen flag",
            SSIMP %in% c("","TNP") ~ "No evaluable report",
            SSOL_H!="" ~ "Conventional heavy chain recorded",
            SSIMP=="Negative" & SSIS=="" & SSOL_H=="" ~ "Explicit negative report",
            TRUE ~ "Other or equivocal report"),
        age50=cc_m2 & RIDAGEYR>=50,
        paired=age50 & linked_ssol,
        negative=paired & spep=="Explicit negative report")
stopifnot(sum(df$negative,na.rm=TRUE)==4900,all(df$SSRES[which(df$negative)]==""))
df <- mutate(df, nocancer=negative & base_cancer==0, year5=negative & fu_years_pos>5,
             joint=nocancer & year5, below5=negative & (is.na(SSMSMAX)|SSMSMAX<5))
des <- mec_design(df)
spec <- c("negative","nocancer","year5","joint","below5")
run_one <- function(label){
  des$variables$keep11 <- des$variables[[label]]
  subd <- subset(des,keep11)
  subd$variables$time11 <- subd$variables$fu_years_pos - if(label %in% c("year5","joint")) 5 else 0
  z <- subd$variables
  stopifnot(all(z$time11>0),levels(z$mg5_group)[1]=="Zero peaks")
  adj <- if(label %in% c("nocancer","joint")) sub(" + base_cancer","",rhs,fixed=TRUE) else rhs
  bind_rows(lapply(c("death_all","death_cancer"),function(y){
    f <- as.formula(paste0("Surv(time11,",y,") ~ mg5_group + ",adj))
    mod <- svycoxph(f,design=subd)
    stopifnot(mod$method=="efron",mod$n==nrow(z),all(is.finite(coef(mod))))
    k <- paste0("mg5_group",c("MGIP","MS-MGUS"))
    L <- rbind(c(1,0),c(0,1),c(-1,1))
    b <- drop(L %*% coef(mod)[k])
    se <- sqrt(diag(L %*% vcov(mod)[k,k] %*% t(L)))
    nu <- degf(subd)
    tibble(spec=label, n=nrow(z),events=mod$nevent,
      MS_MGUS_n=sum(z$mg5_group=="MS-MGUS"), MS_MGUS_events=sum(z[[y]][z$mg5_group=="MS-MGUS"]),
      outcome=y,comparison=c("MGIP vs zero","MS-MGUS vs zero","MS-MGUS vs MGIP"),
      df=nu,HR=exp(b),lo=exp(b-qt(.975,nu)*se),hi=exp(b+qt(.975,nu)*se),
      p=2*pt(-abs(b/se),nu))
  }))
}
results <- bind_rows(lapply(spec,run_one))
base11 <- filter(results,spec=="negative",comparison!="MS-MGUS vs MGIP")
stopifnot(all(base11$events==c(2493,2493,521,521)),all(base11$MS_MGUS_n==632),
          max(abs(base11$HR-c(1.05575295346,1.27327349339,1.02408863494,1.64361821454)))<1e-5)
dump_csv(results,"11_spep.csv")
print(as.data.frame(results),digits=4,row.names=FALSE)
# Compare ALL rounded cells from script 06. This does not re-impute data.
ref <- read.csv(text='
"model","term","HR","CI_low","CI_high","p_value"
"MICE m=20 All-cause M2 (N=7,797)","mg5_groupSub-LoQ only",0.82,0.67,1,0.0523
"MICE m=20 All-cause M2 (N=7,797)","mg5_groupLight-chain only",1.17,0.96,1.42,0.119
"MICE m=20 All-cause M2 (N=7,797)","mg5_groupMGIP",1.03,0.93,1.15,0.54
"MICE m=20 All-cause M2 (N=7,797)","mg5_groupMS-MGUS",1.22,1.09,1.36,0.000574
"MICE m=20 Cancer M2 (N=7,797)","mg5_groupSub-LoQ only",0.93,0.65,1.32,0.682
"MICE m=20 Cancer M2 (N=7,797)","mg5_groupLight-chain only",1.1,0.69,1.75,0.682
"MICE m=20 Cancer M2 (N=7,797)","mg5_groupMGIP",0.99,0.8,1.24,0.947
"MICE m=20 Cancer M2 (N=7,797)","mg5_groupMS-MGUS",1.55,1.18,2.06,0.00199
',stringsAsFactors=FALSE)
pmi <- "outputs/updated06/mice_pooled_m2.csv"
report <- capture.output({
 print(as.data.frame(results),digits=5,row.names=FALSE)
 if(file.exists(pmi)){
   loc <- read.csv(pmi,stringsAsFactors=FALSE)
   stopifnot(nrow(loc)==8,!anyDuplicated(loc[c("model","term")]))
   both <- merge(loc,ref,by=c("model","term"),suffixes=c("_local","_ref"))
   stopifnot(nrow(both)==8)
   dump_csv(both,"11_mice_compare.csv")
   print(both,row.names=FALSE)
   logmi <- "outputs/updated06/06_imputation_events.txt"
   if(file.exists(logmi))print(readLines(logmi))
 } else cat("Local MICE summary unavailable.\n")
 print(sessionInfo())
 if(requireNamespace("mice",quietly=TRUE)) print(packageVersion("mice"))
})
writeLines(report,file.path(outdir,"11_resumen.txt"))
cat("Saved outputs/check11/11_resumen.txt\n")
})
