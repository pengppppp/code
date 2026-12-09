suppressWarnings(suppressPackageStartupMessages({library(data.table); library(bit64)}))
OUT <- "output/40_all_adc_panel"
demo <- readRDS("output/01_clean/demo_window.rds")
cov <- readRDS("output/01_clean/demo_cov.rds")
reac <- readRDS("output/01_clean/reac_clean.rds")
drug <- fread(file.path(OUT,"all_adc_suspect_reports.csv"), colClasses="character")
indi <- fread(file.path(OUT,"all_adc_indication.csv"), colClasses=c(primaryid="character"))
med <- fread(file.path(OUT,"all_adc_comeds.csv"), colClasses=c(primaryid="character"))
for (nm in c("demo","cov","reac")) { tb<-get(nm); tb[,primaryid:=as.character(primaryid)]; assign(nm,tb) }
ids <- demo$primaryid
drug <- unique(drug[primaryid %in% ids,.(primaryid,drug_key)])
reac <- unique(reac[primaryid %in% ids,.(primaryid,pt_key)])
cov <- merge(data.table(primaryid=ids),cov,by="primaryid",all.x=TRUE)
cov[is.na(sex)|sex=="",sex:="UNK"]; cov[is.na(reporter_occ)|reporter_occ=="",reporter_occ:="UNK"]; cov[is.na(country)|country=="",country:="UNK"]
cov[,`:=`(age_imp=ifelse(is.na(age_y),median(age_y,na.rm=TRUE),age_y),wt_imp=ifelse(is.na(wt_kg),median(wt_kg,na.rm=TRUE),wt_kg),age_miss=as.integer(is.na(age_y)),wt_miss=as.integer(is.na(wt_kg)))]
cov <- merge(cov,demo[,.(primaryid,qtr_event)],by="primaryid",all.x=TRUE)
cov[,year:=as.integer(substr(qtr_event,1,4))]; cov[,year_ctr:=year-mean(year,na.rm=TRUE)]
cov[,reporter_group:=factor(ifelse(reporter_occ %in% c("MD","PH","HP"),"health",ifelse(reporter_occ=="UNK","unknown","other")),levels=c("other","health","unknown"))]
top_ctry<-cov[, .N,by=country][order(-N)][1:15,country]; cov[,country_g:=factor(ifelse(country %in% top_ctry,country,"OTHER"))]; cov[,sex:=factor(sex,levels=c("F","M","UNK"))]
cov<-merge(cov,indi,by="primaryid",all.x=TRUE); cov[is.na(indi_group),indi_group:="unknown"]; cov[,indi_group:=factor(indi_group)]
cov<-merge(cov,med,by="primaryid",all.x=TRUE); med_vars<-c("ici","platinum","gemcitabine","corticosteroid","diabetes","nephrotoxic","volume_loss"); for(v in med_vars) cov[is.na(get(v)),(v):=0L]
cov_cols<-c("primaryid","age_imp","wt_imp","age_miss","wt_miss","sex","reporter_group","country_g","year_ctr","indi_group",med_vars)
setkey(cov,primaryid)
drug_n<-drug[,.(total_suspect_reports=uniqueN(primaryid)),by=drug_key]; tier2<-drug_n[total_suspect_reports>=100,drug_key]
cat("Tier 2:",paste(tier2,collapse=", "),"\n")
pts<-intersect(c("acute kidney injury","hyperglycaemia"),unique(reac$pt_key)); set.seed(20261207); res<-list()
for(p in pts){
 case_ids<-unique(reac[pt_key==p,primaryid]); ctrl_pool<-setdiff(ids,case_ids); ctrl_ids<-sample(ctrl_pool,min(length(ctrl_pool),20000L)); samp<-data.table(primaryid=c(case_ids,ctrl_ids),y=c(rep(1L,length(case_ids)),rep(0L,length(ctrl_ids)))); base<-merge(samp,cov[,.SD,.SDcols=cov_cols],by="primaryid",all.x=FALSE,sort=FALSE)
 for(k in tier2){
  ex<-unique(drug[drug_key==k,primaryid]); base[,exposed:=as.integer(primaryid %in% ex)]; n_exp<-sum(base$exposed[base$y==1]); if(n_exp<10) next
  fml<-as.formula(paste("y ~ exposed +",paste(setdiff(cov_cols,"primaryid"),collapse=" + "))); fit<-suppressWarnings(glm(fml,data=base,family=binomial())); co<-summary(fit)$coefficients
  res[[length(res)+1]]<-data.table(pt_key=p,drug_key=k,n_case=length(case_ids),n_ctrl=length(ctrl_ids),n_exposed_cases=n_exp,aror=exp(co["exposed","Estimate"]),aror_lci=exp(co["exposed","Estimate"]-1.96*co["exposed","Std. Error"]),aror_uci=exp(co["exposed","Estimate"]+1.96*co["exposed","Std. Error"]),aror_p=co["exposed","Pr(>|z|)"])
 }
 cat("done",p,"\n")
}
aror<-rbindlist(res); aror[,aror_q:=p.adjust(aror_p,method="BH")]; fwrite(aror,file.path(OUT,"all_adc_adjusted_pt.csv")); fwrite(drug_n,file.path(OUT,"all_adc_drug_counts.csv")); print(aror[order(pt_key,-aror)])
