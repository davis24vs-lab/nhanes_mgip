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
# Use MCQ230A-C from each original questionnaire, allowing analytic_full.rds from 02.
mcq <- bind_rows(lapply(c("MCQ","MCQ_B","MCQ_C"),function(x){
 read_xpt(file.path("data/raw",paste0(x,".xpt"))) %>%
   select(SEQN,MCQ230A,MCQ230B,MCQ230C)
}))
stopifnot(!anyDuplicated(mcq$SEQN))
sites <- c("MCQ230A","MCQ230B","MCQ230C")
cv <- paste0("MCQ160",LETTERS[2:6])
df <- left_join(select(df,-any_of(sites)),mcq,by="SEQN") %>%
  mutate(hem_report=if_any(all_of(sites),~.x %in% c(11,21,24)),
         unclear=if_any(c(DIQ010,BPQ020,MCQ220),~.x %in% c(7,9)) |
          (base_cvd==0 & if_any(all_of(cv),~.x %in% c(7,9))),
         below5=cc_m2 & (is.na(SSMSMAX) | SSMSMAX<5),
         nohem=cc_m2 & !hem_report,
         joint=cc_m2 & base_cancer==0 & fu_years_pos>5,
         strict=cc_m2 & !unclear)
des <- mec_design(df)
res <- bind_rows(fit_domain(subset(des,below5),"below_5"),
    fit_domain(subset(des,nohem),"no_reported_blood_cancer"),
    fit_domain(subset(des,joint),"joint",TRUE),fit_domain(subset(des,strict),"strict"))
dump_csv(res,"09_cox.csv")
stopifnot(all(res$n==rep(c(7405,7452,6012,7408),each=4)))
print(res,width=Inf)
# Recompute S5 counts directly from the continuous peak maximum.
m <- filter(df,cc_m2)
fine <- filter(m,mg5_group=="MGIP") %>%
 mutate(band=cut(SSMSMAX,c(.015,.03,.05,.10,.20),right=FALSE)) %>%
 group_by(band) %>% summarise(n=n(),deaths=sum(death_cancer),.groups="drop")
stopifnot(all(fine$n==c(725,690,692,505)),sum(fine$deaths)==239)
dump_csv(fine,"09_S5_counts.csv")
# Only quantified peaks are ordered by concentration. A mixed non-quantified
# pattern is a flag, not a new diagnostic category.
pt <- as.matrix(m[paste0("SSMSP",c(1:9,"A","B"),"T")])
m$mixed <- rowSums(pt==10|pt==11,na.rm=TRUE)>0 &
           rowSums(pt>=1 & pt<=9,na.rm=TRUE)>0
pos <- m$mg5_group %in% c("MGIP","MS-MGUS")
stopifnot(all(m$SSMSP1C[pos]==m$SSMSMAX[pos]),all(pt[pos,1] %in% 1:9))
audit <- m %>% group_by(mg5_group) %>%
 summarise(n=n(),multiple=sum(SSMSPN>1),mixed=sum(mixed),.groups="drop")
dump_csv(audit,"09_peaks.csv")
# Test age modification for the full five-level exposure and the two
# MS-MGUS vs zero interactions within the same model.
m2 <- subset(des,cc_m2)
fit_age <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mg5_group * age_grp +",rhs)),design=m2)
omni <- regTermTest(fit_age,~mg5_group:age_grp)
k <- grep("^mg5_groupMS-MGUS:age_grp",names(coef(fit_age)))
stopifnot(length(k)==2)
wald <- function(mod,k,den){
 b <- coef(mod)[k]
 Fstat <- as.numeric(crossprod(b,solve(vcov(mod)[k,k],b)))/length(k)
 pf(Fstat,length(k),den,lower.tail=FALSE)
}
dump_csv(data.frame(test=c("global","MS-MGUS vs zero"),df1=c(omni$df,2),df2=omni$ddf,
                    p=c(omni$p,wald(fit_age,k,omni$ddf))),"09_age_interaction.csv")
flc <- subset(des,cc_m2 & !is.na(mg_flc_pure) & !is.na(egfr) & !is.na(log_flc_sum))
mf <- svycoxph(as.formula(paste("Surv(fu_years_pos,death_cancer) ~ mg_flc_pure + ns(egfr,df=3) + log_flc_sum +",rhs)),design=flc)
k <- match(paste0("mg_flc_pureMS-MGUS (",c("abnormal","normal")," renal FLC)"),names(coef(mf)))
stopifnot(!anyNA(k))
b <- unname(sum(c(1,-1)*coef(mf)[k]))
se <- sqrt(drop(c(1,-1)%*%vcov(mf)[k,k]%*%c(1,-1)))
dump_csv(data.frame(HR=exp(b),lo=exp(b-qt(.975,degf(flc))*se),hi=exp(b+qt(.975,degf(flc))*se),
 p=2*pt(-abs(b/se),degf(flc))),"09_FLC_within.csv")
writeLines(capture.output(sessionInfo()),file.path(outdir,"09_session.txt"))
