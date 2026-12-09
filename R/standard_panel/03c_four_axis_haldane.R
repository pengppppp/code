suppressWarnings(suppressPackageStartupMessages({library(data.table); library(bit64)}))
OUT <- "output/40_all_adc_panel"
sig <- fread(file.path(OUT,"all_adc_pt_signals.csv"))
uni <- fread(file.path(OUT,"adc_universe.csv"))
axis_map <- data.table(
  pt_key=c("dehydration","hypovolaemia","tubulointerstitial nephritis","fanconi syndrome","nephropathy toxic","renal tubular necrosis","hypophosphataemia","hypokalaemia","blood bicarbonate decreased","hyperglycaemia","diabetic ketoacidosis","acute kidney injury","renal impairment","renal failure","blood creatinine increased"),
  axis=c(rep("prerenal",2),rep("tubular",7),rep("metabolic",2),rep("undifferentiated",4))
)
s <- merge(sig,axis_map,by="pt_key",all.x=TRUE)
counts <- s[,.(renal_core=sum(a),n_axes=uniqueN(axis[a>0])),by=drug_key]
eligible <- counts[renal_core>=30 & n_axes>=2,drug_key]
cat("Tier 3 drugs:",paste(eligible,collapse=", "),"\n")
sc <- s[drug_key %in% eligible,.(score=mean(log2(ror)),n_pt=.N,n_zero=sum(a==0)),by=.(drug_key,axis)]
wide <- dcast(sc,drug_key~axis,value.var="score")
meta <- merge(wide,uni[,.(drug_key=dkey,generic,brand,payload,payload_class,target,indication,approval)],by="drug_key")
axes <- c("prerenal","tubular","metabolic","undifferentiated")
stopifnot(!anyNA(meta[,..axes]))
D <- as.matrix(dist(meta[,..axes])); rownames(D)<-colnames(D)<-meta$drug_key
n<-nrow(D); ss_total<-sum(D^2)/(2*n)
perm_r2<-function(labels){ssw<-0;for(g in unique(labels)){idx<-which(labels==g);if(length(idx)>1)ssw<-ssw+sum(D[idx,idx]^2)/(2*length(idx))};1-ssw/ss_total}
factors<-c("payload_class","target","indication","approval"); set.seed(20261207); res<-list()
for(f in factors){obs<-perm_r2(meta[[f]]);null<-replicate(10000,perm_r2(sample(meta[[f]])));res[[f]]<-data.table(factor=f,r2=obs,p_perm=mean(null>=obs),n_levels=uniqueN(meta[[f]]),n_axes=4,zero_handling="Haldane-Anscombe 0.5 per zero cell")}
jk<-sapply(seq_len(n),function(i){keep<-seq_len(n)!=i;dd<-D[keep,keep];mm<-meta[keep];sst<-sum(dd^2)/(2*sum(keep));ssw<-0;for(g in unique(mm$payload_class)){idx<-which(mm$payload_class==g);if(length(idx)>1)ssw<-ssw+sum(dd[idx,idx]^2)/(2*length(idx))};1-ssw/sst})
res[["payload_class"]]$ci_lo<-min(jk);res[["payload_class"]]$ci_hi<-max(jk)
out<-rbindlist(res,fill=TRUE);fwrite(out,file.path(OUT,"tier3_variance_partition_four_axis.csv"));fwrite(meta,file.path(OUT,"tier3_axis_scores_four_axis.csv"));fwrite(sc,file.path(OUT,"tier3_axis_scores_long_four_axis.csv"));print(out);print(meta)
