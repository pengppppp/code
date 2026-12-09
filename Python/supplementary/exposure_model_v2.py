# -*- coding: utf-8 -*-
"""
暴露指数 v2: 用真实药理学参数重建(解决v1二值特征无变异度问题)
参数来源: ChEMBL实测payload LogP/MW/IC50 + 文献DAR/linker
暴露指数 = f(logP, DAR, cleavability, linker稳定性)  -- 连续, 每药不同
重新检验: 暴露指数 vs 分子靶点, 对三轴分数的解释力
"""
import os,sys,json,itertools
import numpy as np
from scipy.stats import spearmanr, pearsonr
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import LeaveOneOut
from sklearn.metrics import mean_absolute_error

RES="output/20_pharmacology"; OUT="output/05_variance"
props=json.load(open(os.path.join(RES,"payload_properties.json")))

# ADC -> payload + 文献DAR + linker剪裂性 + 膜通透性(由logP代理)
# DAR来源: FDA labels/综述 (EV~4, TV~4, BV~4, SG~7.6, TDM1~4, TDXD~8, DatoDXD~4, MIRV~3.4)
ADC={
 "EV":    ("MMAE",4,1,"cleavable"),
 "TV":    ("MMAE",4,1,"cleavable"),
 "BV":    ("MMAE",4,1,"cleavable"),
 "SG":    ("SN-38",7.6,1,"cleavable"),
 "TDM1":  ("DM1",4,0,"noncleavable"),
 "TDXD":  ("DXd",8,1,"cleavable"),
 "DATODXD":("DXd",4,1,"cleavable"),
 "MIRV":  ("DM4",3.4,1,"cleavable"),  # DM4 logP用DM1近似
}
# DM4无SMILES -> 用DM1的logP(结构近似), 标注
props["DM4"]={"LogP":props["DM1"]["LogP"],"MW":props["DM1"]["MW"],
              "IC50_nM_median":props["DM1"].get("IC50_nM_median"),"_note":"approximated by DM1"}

# 读轴分数
import csv
ax=list(csv.DictReader(open(os.path.join(OUT,"axis_scores.csv"),encoding="utf-8")))
scores={}
for r in ax:
    scores.setdefault(r["drug_key"],{})[r["axis"]]=float(r["score"])

# 构建特征表
rows=[]
for d,(pay,dar,cleav,linker) in ADC.items():
    p=props.get(pay,{})
    logp=p.get("LogP",np.nan)
    ic50=p.get("IC50_nM_median",np.nan)
    rows.append({"drug":d,"payload":pay,"DAR":dar,"cleavable":cleav,
                 "logP":logp,"logIC50":np.log10(ic50) if ic50 and ic50>0 else np.nan,
                 "MW":p.get("MW",np.nan),
                 "exposure_index":cleav*(0.4*dar/8 + 0.4*(logp+0.5)/4.5 if np.isfinite(logp) else 0)})
import math
rows=[r for r in rows if math.isfinite(r["exposure_index"])]
print(f"[data] {len(rows)} drugs with exposure index",flush=True)
for r in rows:
    s=scores.get(r["drug"],{})
    r["metabolic"]=s.get("metabolic",np.nan); r["tubular"]=s.get("tubular",np.nan)
    r["prerenal"]=s.get("prerenal",np.nan)
    r["renal"]=np.nanmean([s.get("metabolic",np.nan),s.get("tubular",np.nan),s.get("prerenal",np.nan)])
print(f"{'drug':10s} {'payload':7s} {'DAR':>4s} {'logP':>6s} {'exp':>6s} {'renal':>7s} {'met':>7s}")
for r in sorted(rows,key=lambda x:-x["exposure_index"]):
    print(f"{r['drug']:10s} {r['payload']:7s} {r['DAR']:4.1f} {r['logP']:6.2f} {r['exposure_index']:6.3f} {r['renal']:7.3f} {r['metabolic']:7.3f}")

results={}
# 核心: 暴露指数 vs 肾轴分数
for ycol in ["renal","metabolic","tubular","prerenal"]:
    y=np.array([r[ycol] for r in rows]); x=np.array([r["exposure_index"] for r in rows])
    ok=np.isfinite(y)&np.isfinite(x)
    rho,p=spearmanr(x[ok],y[ok])
    # 对比: payload靶点二值
    tgt=np.array([1 if r["payload"] in ("SN-38","DXd") else 0 for r in rows])
    rho_t,pt=spearmanr(tgt[ok],y[ok])
    # LOOCV线性回归
    loo_pred=[]
    for i in range(len(rows)):
        tr=[j for j in range(len(rows)) if j!=i]
        lr=LinearRegression().fit(x[tr,None],y[tr]); loo_pred.append(lr.predict(x[i:i+1,None])[0])
    mae=mean_absolute_error(y,loo_pred)
    results[ycol]={"rho_exposure":float(rho),"p_exposure":float(p),
                   "rho_target":float(rho_t),"p_target":float(pt),"loo_mae":float(mae)}
    print(f"[{ycol}] exposure rho={rho:.3f} p={p:.4f} | target rho={rho_t:.3f} p={pt:.4f} | LOO MAE={mae:.3f}",flush=True)

# 单参数相关: logP, DAR, IC50
uni={}
for feat in ["logP","DAR","logIC50","MW"]:
    x=np.array([r[feat] for r in rows]); y=np.array([r["renal"] for r in rows])
    ok=np.isfinite(x)&np.isfinite(y)
    if ok.sum()<4: continue
    rho,p=spearmanr(x[ok],y[ok]); uni[feat]={"rho":float(rho),"p":float(p),"n":int(ok.sum())}
    print(f"[uni {feat}] rho={rho:.3f} p={p:.4f} n={ok.sum()}",flush=True)
results["univariate"]=uni
results["drug_table"]=rows
json.dump(results,open(os.path.join(RES,"exposure_model_v2_results.json"),"w"),indent=2,ensure_ascii=False)
print("[done]",flush=True)
