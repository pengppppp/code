suppressWarnings(suppressPackageStartupMessages({library(data.table);library(bit64)}))
OUT<-"output/40_all_adc_panel"
drug_all<-fread(file.path(OUT,"all_adc_suspect_reports.csv"),colClasses="character")
reac_all<-fread(file.path(OUT,"all_adc_renal_events.csv"),colClasses="character")
ALL_DRUGS<-fread(file.path(OUT,"adc_universe.csv"))
PT_AXIS<-list(prerenal=c("dehydration","hypovolaemia"),tubular=c("tubulointerstitial nephritis","fanconi syndrome","nephropathy toxic","renal tubular necrosis","hypophosphataemia","hypokalaemia","blood bicarbonate decreased"),metabolic=c("hyperglycaemia","diabetic ketoacidosis"),undifferentiated=c("acute kidney injury","renal impairment","renal failure","blood creatinine increased"))
renal_keys<-unique(unlist(PT_AXIS));reac<-readRDS("output/01_clean/reac_clean.rds");reac[,primaryid:=as.character(primaryid)];demo<-readRDS("output/01_clean/demo_clean.rds");demo[,primaryid:=as.character(primaryid)];ids<-demo[grepl("^[0-9]{4}Q[1-4]$",qtr_event)&qtr_event>="2013Q1",primaryid]
reac<-unique(reac[primaryid%in%ids&pt_key%in%renal_keys,.(primaryid,pt_key)]);pt_total<-reac[,.(N=.N),by=pt_key];N<-length(ids)
drug_ps<-unique(drug_all[role_cod=="PS"&primaryid%in%ids,.(primaryid,drug_key)]);drug_n<-drug_ps[,.(total_ps_reports=uniqueN(primaryid)),by=drug_key]
a<-reac_all[drug_ps,on="primaryid",allow.cartesian=TRUE][!is.na(pt_key),.(a=uniqueN(primaryid)),by=.(drug_key,pt_key)]
grid<-CJ(drug_key=ALL_DRUGS$dkey,pt_key=renal_keys);grid<-merge(grid,drug_n,by="drug_key",all.x=TRUE);grid<-merge(grid,a,by=c("drug_key","pt_key"),all.x=TRUE);grid[is.na(a),a:=0L];grid[,b:=total_ps_reports-a];grid<-merge(grid,pt_total,by="pt_key",all.x=TRUE);grid[is.na(N),N:=0L];setnames(grid,"N","c");grid[,d:=N-a-b-c];grid[,c:=as.numeric(c)];grid[,d:=as.numeric(d)]
grid[,aa:=a+ifelse(a==0,0.5,0)];grid[,bb:=b+ifelse(b==0,0.5,0)];grid[,cc:=c+ifelse(c==0,0.5,0)];grid[,dd:=d+ifelse(d==0,0.5,0)];grid[,ror:=aa*dd/(bb*cc)];grid[,se_log_ror:=sqrt(1/aa+1/bb+1/cc+1/dd)];grid[,ror_lci:=exp(log(ror)-1.96*se_log_ror)];grid[,ror_uci:=exp(log(ror)+1.96*se_log_ror)];grid[,signal:=a>=3&ror_lci>1]
grid<-merge(grid,ALL_DRUGS[,.(drug_key=dkey,generic,brand,payload,payload_class)],by="drug_key",all.x=TRUE);fwrite(grid,file.path(OUT,"all_adc_pt_signals_ps_only.csv"));print(grid[drug_key%in%c("EV","BV","TV","GO","IO","TDM1","SG")&pt_key%in%c("acute kidney injury","hyperglycaemia","diabetic ketoacidosis","hypokalaemia","dehydration")][order(drug_key,pt_key)])
