# -*- coding: utf-8 -*-
"""Figure 5 - cross-database triangulation (FAERS vs JADER), native redraw."""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import spearmanr

DEST = "output/figures"
plt.rcParams.update({"font.family": "Arial", "font.size": 8,
    "axes.linewidth": 0.7, "axes.spines.top": False, "axes.spines.right": False,
    "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "xtick.major.size": 3, "ytick.major.size": 3,
    "xtick.direction": "out", "ytick.direction": "out",
    "figure.dpi": 300, "savefig.dpi": 600, "pdf.fonttype": 42, "ps.fonttype": 42})

db = pd.read_csv("output/04_jader/faers_vs_jader_comparison.csv")
q = db[(db.faers_a >= 3) & (db.jader_a >= 3)].copy()
rho, pval = spearmanr(q.faers_ror, q.jader_ror)
q["cls"] = np.where(q.pt_key == "acute kidney injury", "AKI",
                    np.where(q.pt_key.isin(["hyperglycaemia", "diabetic ketoacidosis"]),
                             "Metabolic", "Other renal PT"))
ccol = {"AKI": "#4878CF", "Metabolic": "#D65F5F", "Other renal PT": "#9E9E9E"}
cmark = {"AKI": "o", "Metabolic": "s", "Other renal PT": "^"}

fig = plt.figure(figsize=(7.2, 4.6))
gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.0], wspace=0.62)

# ---- (a) concordance ----
axa = fig.add_subplot(gs[0, 0])
lims = [0.08, 40]
axa.plot(lims, lims, ls=(0, (4, 3)), color="#666666", lw=0.8, zorder=1)
for cls in ["AKI", "Metabolic", "Other renal PT"]:
    d = q[q.cls == cls]
    axa.scatter(d.faers_ror, d.jader_ror, s=26, color=ccol[cls], marker=cmark[cls],
                edgecolor="white", linewidth=0.5, zorder=3, label=cls)
axa.set_xscale("log")
axa.set_yscale("log")
axa.set_xlim(lims)
axa.set_ylim(lims)
axa.set_xticks([0.1, 0.3, 1, 3, 10, 30])
axa.set_yticks([0.1, 0.3, 1, 3, 10, 30])
axa.set_xticklabels(["0.1", "0.3", "1", "3", "10", "30"])
axa.set_yticklabels(["0.1", "0.3", "1", "3", "10", "30"])
axa.set_xlabel("FAERS reporting odds ratio", fontsize=8)
axa.set_ylabel("JADER reporting odds ratio", fontsize=8)
axa.text(-0.16, 1.03, "a", transform=axa.transAxes, fontsize=11, fontweight="bold", va="bottom")
axa.text(0.97, 0.06, f"Spearman $\\rho$ = {rho:.3f}\np = {pval:.3f}\nn = {len(q)} drug\u2013PT pairs",
         transform=axa.transAxes, fontsize=7.2, ha="right", va="bottom", linespacing=1.4,
         color="#333333")
axa.legend(frameon=False, loc="upper left", fontsize=7.2, handletextpad=0.4,
           borderpad=0.2, labelspacing=0.35, title="Phenotype class", title_fontsize=7.2)

# ---- (b) pooled hierarchical estimate ----
pool = pd.read_csv("output/36_evidence_synthesis/pooled_drug_pt_effects.csv")
pool = pool[(pool.faers_a >= 3) & (pool.jader_a >= 3)].copy()
pool = pool.sort_values("pooled_log_ror", ascending=True).reset_index(drop=True)
axb = fig.add_subplot(gs[0, 1])
y = np.arange(len(pool))
axb.hlines(y, pool.pooled_log_ror_lo, pool.pooled_log_ror_hi, color="#0072B2", lw=1.0, zorder=2)
axb.plot(pool.pooled_log_ror, y, "o", ms=3.6, color="#0072B2", zorder=3)
axb.axvline(0, color="black", ls=(0, (3, 2)), lw=0.7, zorder=1)
axb.set_yticks(y)
short = {"acute kidney injury": "AKI", "hyperglycaemia": "Hyperglycaemia",
         "diabetic ketoacidosis": "DKA", "dehydration": "Dehydration",
         "hypokalaemia": "Hypokalaemia", "renal failure": "Renal failure",
         "renal impairment": "Renal impairment", "hypophosphataemia": "Hypophosphataemia",
         "blood creatinine increased": "High creatinine", "tubulointerstitial nephritis": "TIN"}
axb.set_yticklabels([f"{r.drug_key}\u2013{short.get(r.pt_key, r.pt_key)}" for r in pool.itertuples()],
                    fontsize=7.2)
axb.set_xlabel("Pooled log ROR (95% credible interval)", fontsize=8)
axb.set_ylim(-0.8, len(pool) - 0.2)
axb.text(-0.42, 1.03, "b", transform=axb.transAxes, fontsize=11, fontweight="bold", va="bottom")
for s in ("left", "bottom"):
    axb.spines[s].set_linewidth(0.7)

fig.savefig(os.path.join(DEST, "Figure_5.png"), bbox_inches="tight", pad_inches=0.10)
fig.savefig(os.path.join(DEST, "Figure_5.pdf"), bbox_inches="tight", pad_inches=0.10)
plt.close(fig)
print("Figure 5 rebuilt; n pairs", len(q), "rho", round(rho, 4), "pooled rows", len(pool))
