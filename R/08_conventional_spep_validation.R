suppressPackageStartupMessages({
  library(dplyr)
  library(survey)
  library(survival)
  library(splines)
  library(haven)
})
options(survey.lonely.psu="adjust")
outdir <- "outputs/revision"
dir.create(outdir,showWarnings=FALSE,recursive=TRUE)
dump_csv <- function(x,name) write.csv(x,file.path(outdir,name),row.names=FALSE,na="")
df <- readRDS("data/analytic_full.rds")
stopifnot(!anyDuplicated(df$SEQN),sum(df$cc_m2,na.rm=TRUE)==7480)
mec_design <- function(x) svydesign(ids=~SDMVPSU,strata=~SDMVSTRA,weights=~wt_mec_6yr,
    nest=TRUE,data=filter(x,!is.na(wt_mec_6yr),wt_mec_6yr>0))
rhs <- "ns(RIDAGEYR,df=3) + sex + race + cycle + edu + smoking + bmi + diabetes + hypertension + base_cvd + base_cancer"
fit_domain <- function(des,label,no_cancer=FALSE){
  r <- if(no_cancer)sub(" + base_cancer","",rhs,fixed=TRUE) else rhs
  stopifnot(levels(des$variables$mg5_group)[1]=="Zero peaks")
  bind_rows(lapply(c("death_all","death_cancer"),function(y){
    f <- as.formula(paste0("Surv(fu_years_pos,",y,") ~ mg5_group + ",r))
    mod <- svycoxph(f,design=des)
    stopifnot(mod$n==nrow(des$variables))
    terms <- paste0("mg5_group",c("MGIP","MS-MGUS"))
    b <- coef(mod)[terms]
    se <- sqrt(diag(vcov(mod)))[terms]
    df_t <- degf(des)
    tibble(model=label,n=mod$n,outcome=if(y=="death_all")"D" else "C",
           events=mod$nevent,group=c("MGIP","MS-MGUS"),reference="Zero peaks",
           df=df_t,HR=exp(b),lo=exp(b-qt(.975,df_t)*se),hi=exp(b+qt(.975,df_t)*se),
           p=2*pt(-abs(b/se),df_t))
  }))
}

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
des <- mec_design(df)
domain <- subset(des,age50)
flow <- df %>% filter(age50) %>% count(cycle,spep,SSIS,name="n")
dump_csv(flow,"08_flow.csv")
dump_csv(df %>% filter(paired) %>% count(spep,SSIMP,SSIS,SSOL_H,sort=TRUE),"08_report_audit.csv")
dump_csv(df %>% filter(age50) %>% group_by(spep,mg5_group) %>%
  summarise(n=n(),deaths=sum(death_all),cancer=sum(death_cancer),.groups="drop"),"08_cross_counts.csv")
pct <- 100*prop.table(svytable(~mg5_group+spep,domain),1)
dump_csv(as.data.frame(pct),"08_row_percent_MEC.csv")
stopifnot(sum(df$age50,na.rm=TRUE)==5550,sum(df$paired,na.rm=TRUE)==5412,
          sum(df$negative,na.rm=TRUE)==4900,all(df$SSRES[which(df$negative)]==""))
res <- bind_rows(fit_domain(domain,"age50"),fit_domain(subset(des,paired),"SSOL_intersection"),
                 fit_domain(subset(des,negative),"SSIMP_negative"))
dump_csv(res,"08_cox.csv")
print(res,width=Inf)
