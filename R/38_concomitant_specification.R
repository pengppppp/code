#!/usr/bin/env Rscript
# Concomitant-medication stress tests, active comparators, specification curve and phenotype sensitivity.
suppressWarnings(suppressMessages({library(data.table); library(bit64); library(ggplot2); library(broom)}))
source("R/00_config.R")
DIR <- file.path(OUT_DIR, "38_concomitant_specification"); dir.create(DIR, recursive=TRUE, showWarnings=FALSE)
set.seed(20261203)
# 全局统一 Haldane–Anscombe 口径：任一格为 0 时四格同时 +0.5。
haldane4 <- function(a, b, c, d) {
  z <- any(c(a, b, c, d) == 0)
  c(a, b, c, d) + if (z) 0.5 else 0
}

read_drug_file <- function(path) {
  hdr <- tolower(trimws(strsplit(readLines(path,n=1,warn=FALSE),"$",fixed=TRUE)[[1]]))
  hdr[ hdr == "dsg_drug_seq" ] <- "drug_seq"
  hdr[ hdr == "isr" ] <- "primaryid"
  cols <- c("primaryid","drug_seq","role_cod","drugname","prod_ai")
  idx <- match(cols,hdr); ok <- !is.na(idx); idx <- idx[ok]
  x <- fread(path,sep="$",header=FALSE,skip=1,select=idx,fill=TRUE,quote="",na.strings=c("","NA"),showProgress=FALSE)
  setnames(x,hdr[idx])
  for (cc in c("primaryid","drug_seq","role_cod","drugname","prod_ai"))
    if (!cc %in% names(x)) x[, (cc) := NA_character_]
  x
}

demo <- readRDS(file.path(DIR_01,"demo_clean.rds"))
drug <- readRDS(file.path(DIR_01,"drug_clean.rds"))
aux <- readRDS(file.path(DIR_01,"aux_drug_clean.rds"))
reac <- readRDS(file.path(DIR_01,"reac_clean.rds"))
cov <- readRDS(file.path(DIR_01,"demo_cov.rds"))
for (.nm in c("demo","drug","aux","reac","cov")) {
  .x <- get(.nm); if ("primaryid" %in% names(.x)) .x[,primaryid:=as.character(as.integer64(primaryid))]; assign(.nm,.x)
}
demo <- demo[grepl("^[0-9]{4}Q[1-4]$",qtr_event) & qtr_event>=START_QUARTER]
ids <- demo$primaryid; N <- length(ids)
drug <- unique(drug[primaryid %in% ids & role_cod %in% ROLE_SET,.(primaryid,drug_key)])
aux <- unique(aux[primaryid %in% ids & role_cod %in% ROLE_SET,.(primaryid,drug_key)])
reac <- unique(reac[primaryid %in% ids,.(primaryid,pt_key)])
target_ids <- unique(c(drug$primaryid,aux$primaryid))

# Co-medication dictionaries use generic ingredient names; roles C/S are retained and target-drug rows excluded.
FLAGS <- list(
  ICI=c("pembrolizumab","nivolumab","atezolizumab","durvalumab","ipilimumab","cemiplimab","avelumab","tislelizumab","sintilimab","toripalimab","retifanlimab","dostarlimab"),
  platinum=c("cisplatin","carboplatin","oxaliplatin"),
  gemcitabine="gemcitabine",
  corticosteroid=c("prednisone","prednisolone","methylprednisolone","dexamethasone","betamethasone","hydrocortisone"),
  diabetes_drug=c("insulin","metformin","glimepiride","gliclazide","glipizide","sitagliptin","empagliflozin","dapagliflozin","canagliflozin"),
  nephrotoxin=c("ibuprofen","naproxen","diclofenac","meloxicam","celecoxib","vancomycin","gentamicin","tobramycin","amikacin","amphotericin","tenofovir","acyclovir","methotrexate","tacrolimus","ciclosporin","cyclosporine","ioversol","iohexol","iopamidol"),
  GI_volume_loss=c("loperamide","bisacodyl","senna","magnesium hydroxide","polyethylene glycol","lactulose","furosemide","bumetanide","torasemide","hydrochlorothiazide","indapamide"),
  bendamustine="bendamustine", rituximab=c("rituximab","rituximab-abbs","rituximab-pvvr","rituximab-hhv1")
)
CONTROL <- c("trastuzumab","pertuzumab","margetuximab","lapatinib","tucatinib","neratinib")
rx <- paste0("\\b(",paste(unique(c(unlist(FLAGS),CONTROL)),collapse="|"),")\\b")
cache_dir <- file.path(DIR,"cache")
fp_flags <- file.path(cache_dir,"flag_rows.csv"); fp_ctrl <- file.path(cache_dir,"control_rows.csv")
if (file.exists(fp_flags) && file.exists(fp_ctrl)) {
  cat("[cache] using cached streaming extract\n")
  flags <- fread(fp_flags,colClasses="character"); controls <- fread(fp_ctrl,colClasses="character")
} else {
  files <- list.files(DATA_DIR,pattern="^DRUG.*\\.txt$",ignore.case=TRUE,recursive=TRUE,full.names=TRUE)
  files <- files[!grepl("jader",files,ignore.case=TRUE)]
  cat("[scan]",length(files),"DRUG files;",length(target_ids),"target reports\n")
  flag_rows <- list(); control_rows <- list(); k <- 0L
  for (fp in files) {
    x <- read_drug_file(fp)
    if (!nrow(x)) next
    keep <- x[primaryid %in% target_ids]
    if (nrow(keep)) {
      txt <- tolower(paste(keep$drugname,keep$prod_ai,sep=" "))
      for (nm in names(FLAGS)) {
        pat <- paste0("\\b(",paste(FLAGS[[nm]],collapse="|"),")\\b")
        hit <- grepl(pat,txt)
        if (any(hit)) flag_rows[[length(flag_rows)+1L]] <- data.table(primaryid=keep$primaryid[hit],flag=nm)
      }
    }
    ctrl <- x[grepl(paste0("\\b(",paste(CONTROL,collapse="|"),")\\b"),tolower(paste(x$drugname,x$prod_ai,sep=" ")))]
    if (nrow(ctrl)) control_rows[[length(control_rows)+1L]] <- unique(ctrl[,.(primaryid,drugname,prod_ai,role_cod)])
    k <- k+1L; if (k%%10==0) cat(" scanned",k,"\n")
  }
  flags <- if(length(flag_rows)) unique(rbindlist(flag_rows)) else data.table(primaryid=character(),flag=character())
  controls <- if(length(control_rows)) unique(rbindlist(control_rows)) else data.table(primaryid=character(),drugname=character(),prod_ai=character(),role_cod=character())
}
flags <- unique(flags); controls <- unique(controls)
controls <- controls[primaryid %in% ids]
controls <- controls[role_cod %in% ROLE_SET]
control_ids <- unique(controls$primaryid)
control_ids <- setdiff(control_ids,target_ids)
flags <- flags[primaryid %in% target_ids]
flag_wide <- dcast(flags,primaryid~flag,fun.aggregate=function(z) as.integer(length(z)>0),value.var="flag",fill=0L)

AKI <- "acute kidney injury"
STRICT <- c("acute kidney injury","renal failure","blood creatinine increased","renal tubular necrosis","nephropathy toxic","tubulointerstitial nephritis","fanconi syndrome")
METAB <- c("hyperglycaemia","diabetic ketoacidosis")
PRERENAL <- c("dehydration","hypovolaemia")
TUBULAR_ELECTRO <- c("hypokalaemia","hypophosphataemia","blood bicarbonate decreased","renal tubular necrosis","tubulointerstitial nephritis","fanconi syndrome","nephropathy toxic")
ptset <- function(pts) unique(reac[pt_key %in% pts,primaryid])
aki_ids <- ptset(AKI); strict_ids <- ptset(STRICT); metab_ids <- ptset(METAB); prerenal_ids <- ptset(PRERENAL)

# Report-level strict endpoint counts for the main panel.
base <- merge(data.table(primaryid=ids),demo[,.(primaryid,qtr_event)],by="primaryid",all.x=TRUE)
base <- merge(base,cov[,.(primaryid,age_y,sex,country)],by="primaryid",all.x=TRUE)
base[,year:=as.integer(substr(qtr_event,1,4))]
base[,age_imp:=ifelse(is.na(age_y),median(age_y,na.rm=TRUE),age_y)]
base[,age_miss:=as.integer(is.na(age_y))]
base[is.na(sex)|sex=="",sex:="UNK"]
strict_main <- merge(drug,data.table(primaryid=ids,aki=as.integer(ids%in%aki_ids),strict=as.integer(ids%in%strict_ids),metabolic=as.integer(ids%in%metab_ids)),by="primaryid")
strict_main <- merge(strict_main,flag_wide,by="primaryid",all.x=TRUE)
flag_names <- names(FLAGS)
for (nm in flag_names) {
  if (!nm %in% names(strict_main)) strict_main[, (nm) := 0L]
  else strict_main[is.na(get(nm)), (nm) := 0L]
}
fwrite(strict_main[,.(drug_key,aki,strict,metabolic)],file.path(DIR,"strict_endpoint_by_drug.csv"))
counts <- strict_main[,.(n_reports=uniqueN(primaryid),n_aki=sum(aki),n_strict=sum(strict),n_metabolic=sum(metabolic)),by=drug_key]
counts[,aki_ror:=sapply(drug_key,function(k){
  a<-counts[drug_key==k,n_aki]; n<-counts[drug_key==k,n_reports]; b<-n-a
  cc<-length(setdiff(aki_ids,strict_main[drug_key==k,primaryid])); dd<-N-a-b-cc
  if (min(a,b,cc,dd)<0) return(NA_real_)
  q <- haldane4(a,b,cc,dd)
  (q[1]*q[4])/(q[2]*q[3])
})]
fwrite(counts,file.path(DIR,"strict_endpoint_counts.csv"))

# Report-level concomitant-medication models, separately for AKI and strict renal injury.
model_base <- merge(strict_main,base[,.(primaryid,age_imp,age_miss,sex,year)],by="primaryid")
model_base[,year_ctr:=year-mean(year)]
model_rows <- list(); med_rows <- list()
for (outcome in c("aki","strict")) {
  form <- as.formula(paste(outcome,"~ drug_key +",paste(flag_names,collapse=" + "),"+ age_imp + age_miss + sex + year_ctr"))
  fit <- glm(form,data=model_base,family=binomial())
  tb <- as.data.table(tidy(fit,conf.int=TRUE,exponentiate=TRUE))
  tb$outcome <- outcome; tb$term_type <- ifelse(tb$term%in%flag_names,"concomitant",ifelse(tb$term=="drug_key","drug_reference","covariate"))
  model_rows[[length(model_rows)+1L]] <- tb
  med_rows[[length(med_rows)+1L]] <- tb[term %in% flag_names]
}
fwrite(rbindlist(model_rows),file.path(DIR,"concomitant_logistic_models.csv"))
fwrite(rbindlist(med_rows),file.path(DIR,"concomitant_medication_or.csv"))

# Drug-specific descriptive sensitivity: with/without each concomitant medication.
desc <- rbindlist(lapply(flag_names,function(nm){
  z <- model_base[,.(primaryid,drug_key,aki,strict,exposed=get(nm))]
  rbindlist(lapply(c("aki","strict"),function(oc){
    rbindlist(lapply(c(0L,1L),function(e){
      q <- z[exposed==e]; data.table(flag=nm,outcome=oc,exposed=e,n_reports=uniqueN(q$primaryid),n_events=sum(q[[oc]]),event_rate=mean(q[[oc]]))
    }))
  }))
}))
fwrite(desc,file.path(DIR,"concomitant_descriptive.csv"))

# Active-comparator 2x2 tables with Haldane correction.
signal_table <- function(dset,cset,pset,N) {
  a<-length(intersect(dset,pset)); b<-length(dset)-a; c<-length(intersect(cset,pset)); d<-N-a-b-c
  stopifnot(min(a,b,c,d)>=0)
  q <- haldane4(a,b,c,d); a2<-q[1];b2<-q[2];c2<-q[3];d2<-q[4]
  r<-(a2*d2)/(b2*c2); se<-sqrt(1/a2+1/b2+1/c2+1/d2)
  data.table(a=a,b=b,c=c,d=d,ror=r,ror_lci=exp(log(r)-1.96*se),ror_uci=exp(log(r)+1.96*se))
}
active <- list(); k<-0L
for (dk in drug[,unique(drug_key)]) {
  dset<-drug[drug_key==dk,primaryid]
  for (cmp in c("all_HER2_non_ADC","pooled_non_ADC_background")) {
    cset<-if(cmp=="all_HER2_non_ADC") control_ids else setdiff(ids,target_ids)
    k<-k+1L; active[[k]]<-cbind(data.table(drug_key=dk,comparator=cmp),signal_table(dset,cset,aki_ids,length(union(dset,cset))))
  }
}
# Target-matched HER2 comparison pools the two HER2 ADCs against non-ADC HER2 agents.
her2_adc_ids<-drug[drug_key%in%c("TDXD","TDM1"),primaryid]
active[[length(active)+1L]]<-cbind(data.table(drug_key="TDXD+TDM1",comparator="all_HER2_non_ADC"),signal_table(her2_adc_ids,control_ids,aki_ids,length(union(her2_adc_ids,control_ids))))
fwrite(rbindlist(active),file.path(DIR,"active_comparator_signals.csv"))

# Specification curve: role, calendar window, background and endpoint definition.
spec <- list(); sid<-0L
raw_all <- rbindlist(list(
  readRDS(file.path(DIR_01,"drug_clean.rds"))[,.(primaryid,role_cod,drug_key)],
  readRDS(file.path(DIR_01,"aux_drug_clean.rds"))[,.(primaryid,role_cod,drug_key)]
))
raw_all <- unique(raw_all[primaryid%in%ids])
raw_all[, primaryid := as.character(as.integer64(primaryid))]
for (start in c("2013Q1","2019Q1","2022Q1")) {
  win_ids<-demo[qtr_event>=start,primaryid]; Nw<-length(win_ids)
  for (roles in list(c("PS"),c("PS","SS"))) {
    dd<-unique(raw_all[role_cod%in%roles & primaryid%in%win_ids,.(primaryid,drug_key)])
    any_adc_ids<-unique(dd$primaryid)
    for (bg in c("all_reports","other_ADCs","non_ADC")) {
      for (idx in c("EV","POLA")) {
        dset<-dd[drug_key==idx,primaryid]
        cset<-if(bg=="all_reports") setdiff(win_ids,dset) else if(bg=="other_ADCs") setdiff(any_adc_ids,dset) else setdiff(win_ids,any_adc_ids)
        for (ep in c("acute_kidney_injury","strict_renal_injury","hyperglycaemia","diabetic_ketoacidosis")) {
          pset<-switch(ep,acute_kidney_injury=aki_ids,strict_renal_injury=strict_ids,hyperglycaemia=ptset("hyperglycaemia"),diabetic_ketoacidosis=ptset("diabetic ketoacidosis"))
          sid<-sid+1L
          spec[[sid]]<-cbind(data.table(scenario=sid,start_quarter=start,roles=paste(roles,collapse="+"),background=bg,index_drug=idx,endpoint=ep,N_background=Nw),signal_table(dset,cset,pset,length(union(dset,cset))))
        }
      }
    }
  }
}
spec<-rbindlist(spec); spec[,significant:=a>=3 & ror_lci>1]
# Numeric conversion is essential: a*d with N~6.1e6 overflows int32 and yields NA chi2.
for (cc in c("a","b","c","d")) spec[, (cc) := as.numeric(get(cc))]
spec[, N_sc := a+b+c+d]
spec[, chi2_obs := (a*d-b*c)^2 * N_sc / ((a+b)*(c+d)*(a+c)*(b+d))]
spec[, p_value := pchisq(chi2_obs, 1, lower.tail=FALSE)]
spec[, q_value := p.adjust(p_value, method="BH")]
spec[, significant_bh := a>=3 & q_value<0.05]
# 144 scenarios are highly correlated (shared reports/endpoints), so BH alone is
# liberal. Add a family-wise max-chi2 null: under the null of fixed margins,
# a ~ Hypergeometric(N, a+b, a+c). Draw one null table per scenario per permutation,
# take the max chi2 across all scenarios, and use its 95th percentile as a critical
# value. This is a max-T correction that respects the multiplicity of the curve.
set.seed(20261205)
n_perm_spec <- 1000
max_chi2 <- numeric(n_perm_spec)
m_margin <- spec$a + spec$b   # row 1 total (drug reports)
n_margin <- spec$c + spec$d   # row 2 total
k_margin <- spec$a + spec$c   # col 1 total (event reports)
for (pp in seq_len(n_perm_spec)) {
  a_sim <- rhyper(rep(1, nrow(spec)), m = as.integer(m_margin),
                  n = as.integer(n_margin), k = as.integer(k_margin))
  aa <- pmax(a_sim, 0.5)
  bb <- pmax(m_margin - a_sim, 0.5)
  cc <- pmax(k_margin - a_sim, 0.5)
  dd <- pmax(n_margin - (k_margin - a_sim), 0.5)
  chi2_sim <- (aa*dd - bb*cc)^2 * (aa+bb+cc+dd) / ((aa+bb)*(cc+dd)*(aa+cc)*(bb+dd))
  max_chi2[pp] <- max(chi2_sim, na.rm = TRUE)
}
crit_chi2 <- as.numeric(quantile(max_chi2, 0.95))
spec[, significant_fwe := a>=3 & chi2_obs >= crit_chi2]
cat(sprintf("[spec] BH sig=%d, FWE max-chi2 critical value (95th pct of %d perms) = %.3f, FWE sig=%d\n",
            sum(spec$significant_bh, na.rm=TRUE), n_perm_spec, crit_chi2,
            sum(spec$significant_fwe, na.rm=TRUE)))
fwrite(spec,file.path(DIR,"specification_curve.csv"))
writeLines(c("# Specification curve multiplicity control",
  sprintf("- %d correlated scenarios; BH q<0.05 kept for continuity.", nrow(spec)),
  sprintf("- Family-wise max-chi2 permutation threshold: %.3f (95th pct, %d draws, hypergeometric null at fixed margins).", crit_chi2, n_perm_spec),
  sprintf("- Significant scenarios: BH=%d, FWE=%d.", sum(spec$significant_bh, na.rm=TRUE), sum(spec$significant_fwe, na.rm=TRUE))),
  file.path(DIR,"specification_multiplicity.md"))
ggplot(spec,aes(x=scenario,y=ror,color=significant))+geom_hline(yintercept=1,linetype="dashed")+geom_point(size=1)+scale_y_log10()+facet_wrap(~index_drug+endpoint,scales="free_y")+labs(x="Specification",y="ROR")+theme_minimal()
ggsave(file.path(DIR,"specification_curve.png"),width=12,height=7,dpi=200)

# EV mutually exclusive co-reporting phenotypes.
ev_ids<-drug[drug_key=="EV",primaryid]
evtab<-data.table(primaryid=ev_ids,metabolic=as.integer(ev_ids%in%metab_ids),aki=as.integer(ev_ids%in%aki_ids),prerenal=as.integer(ev_ids%in%prerenal_ids),strict=as.integer(ev_ids%in%strict_ids))
evtab[,phenotype:=apply(.SD,1,function(z){nm<-names(z)[z==1];if(length(nm))paste(nm,collapse="+")else"none"}),.SDcols=c("metabolic","aki","prerenal","strict")]
evsum<-evtab[,.N,by=phenotype][,percent:=100*N/length(ev_ids)][order(-N)]
fwrite(evsum,file.path(DIR,"EV_coreporting_phenotypes.csv"))

# T-DM1 tubular/electrolyte sensitivity: isolated hypokalaemia versus >=2 tubular/electrolyte terms.
tdm_ids<-drug[drug_key=="TDM1",primaryid]
td_pt<-reac[primaryid%in%tdm_ids & pt_key%in%TUBULAR_ELECTRO,.(primaryid,pt_key)]
td_n<-td_pt[,.(n_tubular_terms=uniqueN(pt_key)),by=primaryid]
td<-data.table(primaryid=tdm_ids); td<-merge(td,td_n,by="primaryid",all.x=TRUE); td[is.na(n_tubular_terms),n_tubular_terms:=0L]
td[,group:=ifelse(n_tubular_terms>=2,"multiple_tubular_electrolyte",ifelse(n_tubular_terms==1 & primaryid%in%td_pt[pt_key=="hypokalaemia",primaryid],"isolated_hypokalaemia","other"))]
td[,aki:=as.integer(primaryid%in%aki_ids)]; td[,strict:=as.integer(primaryid%in%strict_ids)]
td[,diarrhoea_vomiting:=as.integer(primaryid%in%ptset(c("diarrhoea","vomiting")))]
tdsum<-td[,.N,by=group][,`:=`(n_aki=td[group==.BY$group,sum(aki)],n_strict=td[group==.BY$group,sum(strict)],n_diarrhoea_vomiting=td[group==.BY$group,sum(diarrhoea_vomiting)]),by=group]
fwrite(tdsum,file.path(DIR,"TDM1_tubular_sensitivity.csv"))

saveRDS(list(flags=flags,controls=controls,target_ids=target_ids),file.path(DIR,"concomitant_inputs.rds"))
summary<-list(N_main=N,n_target_reports=length(target_ids),n_flag_rows=nrow(flags),n_control_reports=length(control_ids),
              n_specification_scenarios=nrow(spec),n_significant_specifications=sum(spec$significant),
              significant_by_index=spec[,.(total=.N,significant=sum(significant)),by=index_drug],
              specification_sign_range=list(min=min(spec$ror),max=max(spec$ror)),
              EV_phenotypes=evsum,TDM1=tdsum)
saveRDS(summary,file.path(DIR,"analysis_summary.rds"))
cat("[done]",capture.output(summary),sep="\n")
