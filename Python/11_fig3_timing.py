import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

OUT="output/40_all_adc_panel"; FIG="output/figures"; os.makedirs(FIG,exist_ok=True)
plt.rcParams.update({"font.family":"Arial","font.size":8,"axes.linewidth":0.7,
    "axes.spines.top":False,"axes.spines.right":False,
    "xtick.major.width":0.7,"ytick.major.width":0.7,"xtick.major.size":3,"ytick.major.size":3,
    "xtick.direction":"out","ytick.direction":"out",
    "figure.dpi":300,"savefig.dpi":500,"pdf.fonttype":42,"ps.fonttype":42})

COLORS={"MMAE":"#0072B2","topoI":"#E69F00","calicheamicin":"#C9A227","DM1":"#956CB4",
        "DM4":"#D65F5F","MMAF":"#6ACC65","PBD":"#82C6E2","IGN":"#8C8C8C"}
CLASS_LABEL={"MMAE":"MMAE","topoI":"Topo-I","calicheamicin":"Calicheamicin","DM1":"DM1","DM4":"DM4","MMAF":"MMAF","PBD":"PBD","IGN":"Other"}

uni=pd.read_csv(os.path.join(OUT,"adc_universe.csv"))
tto=pd.read_csv("output/02_signals/tto_by_drug_renalPT.csv")
death=pd.read_csv("output/11_outcome/renal_death.csv")

# merge payload class
pc=uni.set_index("dkey")["payload_class"].to_dict()
tto["pc"]=tto.drug_key.map(pc)
death["pc"]=death.drug_key.map(pc)

def lab(ax,s):
    ax.text(-0.06,1.06,s,transform=ax.transAxes,fontsize=11,fontweight="bold",va="bottom",ha="left")

fig,axes=plt.subplots(1,2,figsize=(7.2,6.8),gridspec_kw={"width_ratios":[1,1.35],"wspace":0.55})

# ---- (a) median time-to-onset by drug ----
axa=axes[0]
t=tto.sort_values("median_days",ascending=True)
y=np.arange(len(t))
for i,(_,r) in enumerate(t.iterrows()):
    c=COLORS.get(r.pc,"#8C8C8C")
    axa.errorbar(r.median_days,i,xerr=[[r.median_days-r.q1],[r.q3-r.median_days]],
                 fmt="o",markersize=4,color=c,ecolor=c,elinewidth=1.2,capsize=2.5,zorder=3)
axa.set_yticks(y)
labels=[f"{r.drug_key}  ({int(r.n_reports)})" for _,r in t.iterrows()]
axa.set_yticklabels(labels,fontsize=7.5)
axa.set_xscale("log")
axa.set_xlim(2,500)
axa.set_xticks([5,10,20,50,100,200])
axa.get_xaxis().set_major_formatter(plt.ScalarFormatter())
axa.set_xlabel("Median reported time to onset (days, log scale)",fontsize=8)
axa.axvline(105,color="#D64545",linestyle="--",linewidth=0.8,zorder=1)
axa.text(112,len(t)-0.15,"T-DM1 105 d",fontsize=7.2,color="#D64545",va="center")
lab(axa,"a")

# ---- (b) death ROR within PTs (significant pairs only) ----
axb=axes[1]
d=death[(death.death_ror_vs_other_drugs_in_pt>2)&(death.ror_lci>1)&(death.n_death_in_pair>=5)].copy()
d=d.sort_values("death_ror_vs_other_drugs_in_pt",ascending=True)
# short PT label
short={"acute kidney injury":"AKI","diabetic ketoacidosis":"DKA","hypophosphataemia":"Hypophosphat.",
       "renal failure":"Renal failure","renal impairment":"Renal impair.",
       "blood creatinine increased":"High creatinine","hyperglycaemia":"Hyperglycaemia",
       "dehydration":"Dehydration","hypokalaemia":"Hypokalaemia"}
d["label"]=d.apply(lambda r:f"{r.drug_key}–{short.get(r.pt_key,r.pt_key)}",axis=1)
y=np.arange(len(d))
d=d.reset_index(drop=True)
for i,r in d.iterrows():
    c=COLORS.get(r.pc,"#8C8C8C")
    axb.errorbar(r.death_ror_vs_other_drugs_in_pt,i,
                 xerr=[[r.death_ror_vs_other_drugs_in_pt-r.ror_lci],[r.ror_uci-r.death_ror_vs_other_drugs_in_pt]],
                 fmt="o",markersize=4,color=c,ecolor=c,elinewidth=1.0,capsize=2,zorder=3)
axb.set_yticks(y); axb.set_yticklabels(d.label,fontsize=7.5)
axb.axvline(1,color="black",linestyle="--",linewidth=0.7,zorder=1)
axb.set_xscale("log")
axb.set_xlim(0.55,75)
axb.set_xlabel("Death reporting odds ratio (within same PT)",fontsize=8)
lab(axb,"b")

from matplotlib.lines import Line2D
used=[c for c in ["MMAE","topoI","calicheamicin","DM1","DM4","MMAF"] if c in set(t.pc.dropna())|set(d.pc.dropna())]
handles=[Line2D([],[],marker="o",linestyle="none",markersize=4.5,color=COLORS[c],label=CLASS_LABEL[c]) for c in used]
fig.legend(handles=handles,loc="lower center",ncol=len(handles),frameon=False,fontsize=7.5,
           bbox_to_anchor=(0.5,-0.015),handletextpad=0.3,columnspacing=1.2,title="Payload class",
           title_fontsize=8)
fig.savefig(os.path.join(FIG,"Figure_3_timing.png"),bbox_inches="tight",pad_inches=0.08)
fig.savefig(os.path.join(FIG,"Figure_3_timing.pdf"),bbox_inches="tight",pad_inches=0.08)
plt.close(fig)
print("Figure 3 timing saved")
