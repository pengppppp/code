suppressWarnings(suppressPackageStartupMessages({library(data.table); library(bit64)}))
OUT <- "output/40_all_adc_panel"
drug_all <- fread(file.path(OUT,"all_adc_suspect_reports.csv"), colClasses="character")
reac_all <- fread(file.path(OUT,"all_adc_renal_events.csv"), colClasses="character")
ALL_DRUGS <- data.table(
  dkey=c("GO","BV","TDM1","IO","POLA","EV","TDXD","SG","BEL","LONC","TV","MIRV","DATODXD","TELI","PIV"),
  generic=c("gemtuzumab ozogamicin","brentuximab vedotin","trastuzumab emtansine","inotuzumab ozogamicin","polatuzumab vedotin","enfortumab vedotin","trastuzumab deruxtecan","sacituzumab govitecan","belantamab mafodotin","loncastuximab tesirine","tisotumab vedotin","mirvetuximab soravtansine","datopotamab deruxtecan","telisotuzumab vedotin","pivekimab sunirine"),
  brand=c("mylotarg","adcetris","kadcyla","besponsa","polivy","padcev","enhertu","trodelvy","blenrep","zynlonta","tivdak","elahere","datroway","emrelis","decnupaz"),
  payload=c("calicheamicin","MMAE","DM1","calicheamicin","MMAE","MMAE","DXd","SN-38","MMAF","PBD","MMAE","DM4","DXd","MMAE","IGN"),
  payload_class=c("calicheamicin","MMAE","DM1","calicheamicin","MMAE","MMAE","topoI","topoI","MMAF","PBD","MMAE","DM4","topoI","MMAE","IGN"),
  target=c("CD33","TNFRSF8","ERBB2","CD22","CD79B","NECTIN4","ERBB2","TACSTD2","BCMA","CD19","F3","FOLR1","TROP2","MET","CD123"),
  indication=c("AML","lymphoma","breast","ALL","lymphoma","urothelial","breast/NSCLC","breast/urothelial","myeloma","lymphoma","cervical","ovarian","breast/NSCLC","NSCLC","BPDCN"),
  approval=c("2017-09","2011-08","2013-02","2017-08","2019-06","2019-12","2019-12","2020-04","2025-10","2021-04","2021-09","2022-11","2025-01","2025-05","2026-05"))
PT_AXIS <- list(prerenal=c("dehydration","hypovolaemia"), tubular=c("tubulointerstitial nephritis","fanconi syndrome","nephropathy toxic","renal tubular necrosis","hypophosphataemia","hypokalaemia","blood bicarbonate decreased"), metabolic=c("hyperglycaemia","diabetic ketoacidosis"), undifferentiated=c("acute kidney injury","renal impairment","renal failure","blood creatinine increased"))
renal_keys <- unique(unlist(PT_AXIS))
reac <- readRDS("output/01_clean/reac_clean.rds")
reac[, primaryid := as.character(primaryid)]
demo <- readRDS("output/01_clean/demo_clean.rds")
demo[, primaryid := as.character(primaryid)]
ids <- demo[grepl("^[0-9]{4}Q[1-4]$",qtr_event) & qtr_event>="2013Q1", primaryid]
reac <- unique(reac[primaryid %in% ids & pt_key %in% renal_keys, .(primaryid,pt_key)])
pt_total <- reac[, .N, by=pt_key]
N <- length(ids)
drug_n <- drug_all[, .(total_suspect_reports=uniqueN(primaryid)), by=drug_key]
a <- reac_all[drug_all,on="primaryid",allow.cartesian=TRUE][!is.na(pt_key),.(a=uniqueN(primaryid)),by=.(drug_key,pt_key)]
grid <- CJ(drug_key=ALL_DRUGS$dkey,pt_key=renal_keys)
grid <- merge(grid,drug_n,by="drug_key",all.x=TRUE)
grid <- merge(grid,a,by=c("drug_key","pt_key"),all.x=TRUE)
grid[is.na(a),a:=0L]
grid[,b:=total_suspect_reports-a]
grid <- merge(grid,pt_total,by="pt_key",all.x=TRUE); grid[is.na(N),N:=0L]; setnames(grid,"N","c")
grid[,d:=N-a-b-c]
grid[,c:=as.numeric(c)]; grid[,d:=as.numeric(d)]
grid[,aa:=a+ifelse(a==0,0.5,0)]
grid[,bb:=b+ifelse(b==0,0.5,0)]
grid[,cc:=c+ifelse(c==0,0.5,0)]
grid[,dd:=d+ifelse(d==0,0.5,0)]
grid[,ror:=aa*dd/(bb*cc)]
grid[,se_log_ror:=sqrt(1/aa+1/bb+1/cc+1/dd)]
grid[,ror_lci:=exp(log(ror)-1.96*se_log_ror)]
grid[,ror_uci:=exp(log(ror)+1.96*se_log_ror)]
grid[,prr:=((a+0.5)/(a+b+1))/((c+0.5)/(c+d+1))]
grid[,chi2:=(N*(a*d-b*c)^2)/((a+b)*(c+d)*(a+c)*(b+d))]
grid[,signal:=a>=3 & ror_lci>1]
grid <- merge(grid,ALL_DRUGS[,.(drug_key=dkey,generic,brand,payload,payload_class,target,indication,approval)],by="drug_key",all.x=TRUE)
fwrite(grid,file.path(OUT,"all_adc_pt_signals.csv"))
axis_map <- data.table(pt_key=unlist(PT_AXIS),axis=rep(names(PT_AXIS),lengths(PT_AXIS)))
axis_counts <- merge(grid[,.(drug_key,pt_key,a,total_suspect_reports)],axis_map,by="pt_key",all.x=TRUE)
axis_counts <- axis_counts[,.(reports=sum(a),n_pt_with_reports=sum(a>0)),by=.(drug_key,axis)]
axis_wide <- dcast(axis_counts,drug_key~axis,value.var=c("reports","n_pt_with_reports"),fill=0)
fwrite(axis_wide,file.path(OUT,"all_adc_axis_counts.csv"))
fwrite(ALL_DRUGS,file.path(OUT,"adc_universe.csv"))
fwrite(drug_n,file.path(OUT,"all_adc_drug_counts.csv"))
cat("Done N",N,"rows",nrow(grid),"\n")
print(drug_n[order(-total_suspect_reports)])
