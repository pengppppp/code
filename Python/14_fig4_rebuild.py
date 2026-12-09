# -*- coding: utf-8 -*-
"""Figure 4 - comparative evidence, native redraw.
(a) PERMANOVA pseudo-R2, (b,c) adjusted reporting OR forests, (d) cross-database
ROR comparison as a log-scale dot plot (bars on a log axis are not used).
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT = "output/40_all_adc_panel"
DEST = "output/figures"
plt.rcParams.update({"font.family": "Arial", "font.size": 8,
    "axes.linewidth": 0.7, "axes.spines.top": False, "axes.spines.right": False,
    "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "xtick.major.size": 3, "ytick.major.size": 3,
    "xtick.direction": "out", "ytick.direction": "out",
    "figure.dpi": 300, "savefig.dpi": 600, "pdf.fonttype": 42, "ps.fonttype": 42})

var = pd.read_csv(os.path.join(OUT, "tier3_variance_partition_four_axis.csv"))
adj = pd.read_csv(os.path.join(OUT, "all_adc_adjusted_pt.csv"))
sig = pd.read_csv(os.path.join(OUT, "all_adc_pt_signals.csv"))
ps = pd.read_csv(os.path.join(OUT, "all_adc_pt_signals_ps_only.csv"))
jad = pd.read_csv("output/04_jader/jader_drug_pt_signals.csv")

SHORT = {"acute kidney injury": "AKI", "hyperglycaemia": "Hyperglycaemia",
         "diabetic ketoacidosis": "DKA", "renal failure": "Renal failure",
         "renal impairment": "Renal impairment", "hypokalaemia": "Hypokalaemia",
         "dehydration": "Dehydration", "hypophosphataemia": "Hypophosphataemia",
         "blood creatinine increased": "High creatinine"}

fig = plt.figure(figsize=(7.2, 5.6))
gs = fig.add_gridspec(2, 2, hspace=0.62, wspace=0.52)

# ---- (a) variance partition ----
axa = fig.add_subplot(gs[0, 0])
fac = ["payload_class", "target", "indication", "approval"]
vv = var.set_index("factor").loc[fac].reset_index()
cols = ["#0072B2" if f == "payload_class" else "#B4B4B4" for f in fac]
axa.bar(np.arange(len(vv)), vv.r2, color=cols, edgecolor="#333333", linewidth=0.5, width=0.66)
for i, r in enumerate(vv.itertuples()):
    axa.text(i, r.r2 + 0.025, f"{r.r2:.2f}", ha="center", va="bottom", fontsize=7.2)
    axa.text(i, r.r2 + 0.115, f"p = {r.p_perm:.3f}", ha="center", va="bottom", fontsize=7.0,
             color="#444444")
axa.set_xticks(np.arange(len(vv)))
axa.set_xticklabels(["Payload\nclass", "Target", "Indication", "Approval"], fontsize=7.5)
axa.set_ylim(0, 1.18)
axa.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
axa.set_ylabel("Pseudo-$R^2$ (four phenotype axes)", fontsize=7.5)
axa.text(-0.30, 1.02, "a", transform=axa.transAxes, fontsize=11, fontweight="bold", va="bottom")

# ---- (b,c) adjusted OR ----
for k, (pt, letter) in enumerate([("acute kidney injury", "b"), ("hyperglycaemia", "c")]):
    ax = fig.add_subplot(gs[0, 1]) if k == 0 else fig.add_subplot(gs[1, 0])
    a = adj[(adj.pt_key == pt) & (adj.n_exposed_cases >= 10) & (adj.aror_uci < 1000)].copy()
    a = a.sort_values("aror").reset_index(drop=True)
    y = np.arange(len(a))
    ax.hlines(y, a.aror_lci, a.aror_uci, color="#444444", lw=1.0, zorder=2)
    ax.plot(a.aror, y, "o", ms=3.8, color="#0072B2", zorder=3)
    ax.axvline(1, color="black", ls=(0, (3, 2)), lw=0.7, zorder=1)
    ax.set_yticks(y)
    ax.set_yticklabels(a.drug_key, fontsize=7.5)
    ax.set_ylim(-0.7, len(a) - 0.3)
    ax.set_xscale("log")
    ax.set_xlabel(f"Adjusted reporting OR, {SHORT[pt]} (95% CI)", fontsize=7.8)
    ax.text(-0.42, 1.03, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom")

# ---- (d) cross-database comparison, dot plot on log scale ----
axd = fig.add_subplot(gs[1, 1])
rows = []
for pt, short in [("acute kidney injury", "AKI"), ("hyperglycaemia", "Hyperglycaemia"),
                  ("diabetic ketoacidosis", "DKA")]:
    s = sig[(sig.drug_key == "EV") & (sig.pt_key == pt)]
    p = ps[(ps.drug_key == "EV") & (ps.pt_key == pt)]
    j = jad[(jad.drug_key == "EV") & (jad.pt_key == pt)]
    if len(s) == 0 or len(p) == 0 or len(j) == 0:
        continue
    rows.append((short, float(s.iloc[0].ror), float(p.iloc[0].ror), float(j.iloc[0].ror)))
labs = [r[0] for r in rows]
x = np.arange(len(rows))
series = [("FAERS PS+SS", 1, "#0072B2", "o"), ("FAERS PS-only", 2, "#E69F00", "s"),
          ("JADER", 3, "#8C8C8C", "^")]
offs = {1: -0.22, 2: 0.0, 3: 0.22}
for name, idx, col, mk in series:
    vals = [r[idx] for r in rows]
    axd.scatter(x + offs[idx], vals, s=30, color=col, marker=mk, edgecolor="white",
                linewidth=0.5, zorder=3, label=name)
axd.set_yscale("log")
axd.set_xticks(x)
axd.set_xticklabels(labs, fontsize=7.5)
axd.set_xlim(-0.6, len(rows) - 0.4)
axd.set_ylim(0.4, 90)
axd.set_yticks([1, 3, 10, 30])
axd.set_yticklabels(["1", "3", "10", "30"])
axd.axhline(1, color="black", ls=(0, (3, 2)), lw=0.7, zorder=1)
axd.set_ylabel("Reporting odds ratio (log scale)", fontsize=7.5)
axd.text(-0.30, 1.03, "d", transform=axd.transAxes, fontsize=11, fontweight="bold", va="bottom")
axd.legend(frameon=False, fontsize=7.2, loc="upper left", handletextpad=0.3,
           borderpad=0.15, labelspacing=0.3)

fig.savefig(os.path.join(DEST, "Figure_4.png"), bbox_inches="tight", pad_inches=0.10)
fig.savefig(os.path.join(DEST, "Figure_4.pdf"), bbox_inches="tight", pad_inches=0.10)
plt.close(fig)
print("Figure 4 rebuilt")
