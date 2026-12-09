# -*- coding: utf-8 -*-
"""Figure 2 final-size native redraw (6.5 in, all labels >=7 pt)."""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch

OUT = "output/40_all_adc_panel"
DEST = "output/figures"
plt.rcParams.update({"font.family": "Arial", "font.size": 7.5,
    "axes.labelsize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "legend.fontsize": 7, "axes.linewidth": 0.7,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "xtick.major.size": 3, "ytick.major.size": 3,
    "xtick.direction": "out", "ytick.direction": "out",
    "figure.dpi": 300, "savefig.dpi": 600, "pdf.fonttype": 42, "ps.fonttype": 42})
COLORS = {"MMAE": "#0072B2", "topoI": "#E69F00", "DM1": "#956CB4", "DM4": "#D65F5F",
          "MMAF": "#6ACC65", "calicheamicin": "#C9A227", "PBD": "#82C6E2", "IGN": "#8C8C8C"}
CLAB = {"MMAE": "MMAE", "topoI": "Topo-I", "DM1": "DM1", "DM4": "DM4",
        "MMAF": "MMAF", "calicheamicin": "Calicheamicin", "PBD": "PBD", "IGN": "Other"}
uni = pd.read_csv(os.path.join(OUT, "adc_universe.csv"))
sig = pd.read_csv(os.path.join(OUT, "all_adc_pt_signals.csv"))
counts = pd.read_csv(os.path.join(OUT, "all_adc_drug_counts.csv"))
axis = pd.read_csv(os.path.join(OUT, "tier3_axis_scores_four_axis.csv"))
rec = uni.merge(counts, left_on="dkey", right_on="drug_key").sort_values("total_suspect_reports", ascending=False).reset_index(drop=True)
TIER3 = ["BV", "EV", "POLA", "TV", "TDXD", "SG", "IO", "GO", "TDM1"]
CLASS_ORDER = ["MMAE", "topoI", "calicheamicin", "DM1"]
ALL_CLASS_ORDER = ["MMAE", "topoI", "DM1", "DM4", "MMAF", "PBD", "calicheamicin", "IGN"]
rec3 = rec[rec.dkey.isin(TIER3)].copy()
rec3["rank"] = rec3.payload_class.map({c: i for i, c in enumerate(CLASS_ORDER)})
rec3 = rec3.sort_values(["rank", "total_suspect_reports"], ascending=[True, False])
order3 = rec3.dkey.tolist()
rec_all = rec.copy()
rec_all["rank_all"] = rec_all.payload_class.map({c: i for i, c in enumerate(ALL_CLASS_ORDER)})
rec_all = rec_all.sort_values(["rank_all", "total_suspect_reports"], ascending=[True, False])
order_all = rec_all.dkey.tolist()
PT_AXES = [("Prerenal", ["dehydration", "hypovolaemia"]),
           ("Tubular", ["tubulointerstitial nephritis", "fanconi syndrome", "nephropathy toxic",
                        "renal tubular necrosis", "hypophosphataemia", "hypokalaemia",
                        "blood bicarbonate decreased"]),
           ("Metabolic", ["hyperglycaemia", "diabetic ketoacidosis"]),
           ("Undiff.", ["acute kidney injury", "renal impairment", "renal failure",
                        "blood creatinine increased"])]
SHORT = {"dehydration": "Dehydration", "hypovolaemia": "Hypovolaemia",
         "tubulointerstitial nephritis": "TIN", "fanconi syndrome": "Fanconi",
         "nephropathy toxic": "Nephrotox.", "renal tubular necrosis": "Tub. necrosis",
         "hypophosphataemia": "Hypophosph.", "hypokalaemia": "Hypokalaemia",
         "blood bicarbonate decreased": "Low HCO3", "hyperglycaemia": "Hyperglycaemia",
         "diabetic ketoacidosis": "DKA", "acute kidney injury": "AKI",
         "renal impairment": "Renal impair.", "renal failure": "Renal failure",
         "blood creatinine increased": "High creatinine"}
pts = [p for _, g in PT_AXES for p in g]

def lab(ax, s, dx=-0.22, dy=1.03):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")

fig = plt.figure(figsize=(6.5, 7.6))
gs = fig.add_gridspec(2, 2, width_ratios=[1.45, 4.45], height_ratios=[1.0, 0.66],
                      hspace=0.52, wspace=0.42, left=0.085, right=0.935, top=0.92, bottom=0.22)

# a counts
axa = fig.add_subplot(gs[0, 0]); y = np.arange(len(rec))
for i in range(len(rec)):
    if rec.dkey[i] in TIER3:
        axa.axhspan(i - 0.5, i + 0.5, color="#EEEEEE", zorder=0)
axa.barh(y, rec.total_suspect_reports, color=[COLORS.get(c, "#8C8C8C") for c in rec.payload_class],
         edgecolor="none", height=0.68, zorder=2)
axa.set_yticks(y); axa.set_yticklabels(rec.dkey, fontsize=7)
axa.invert_yaxis(); axa.set_xlim(0, 7200); axa.set_xticks([0, 3000, 6000])
axa.set_xlabel("Drug–report records", fontsize=7.5)
axa.axvline(100, color="#333333", ls=(0, (3, 2)), lw=0.8)
axa.text(180, -0.72, "Tier 2 cut-off\n(100 records)", fontsize=7, va="bottom", ha="left")
axa.set_ylim(len(rec) - 0.5, -1.65)
lab(axa, "a", dx=-0.42)

# b heatmap
axb = fig.add_subplot(gs[0, 1])
mat = sig.pivot(index="drug_key", columns="pt_key", values="ror").reindex(index=order_all, columns=pts)
cnt = sig.pivot(index="drug_key", columns="pt_key", values="a").reindex(index=order_all, columns=pts)
sgl = sig.pivot(index="drug_key", columns="pt_key", values="signal").reindex(index=order_all, columns=pts)
lv = np.clip(np.log2(mat.fillna(1).to_numpy()), -3, 3)
im = axb.imshow(lv, aspect="auto", cmap="RdBu_r", vmin=-3, vmax=3, origin="upper")
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        n = cnt.iloc[i, j]
        if pd.isna(n) or n < 3:
            axb.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor="#E9E9E9", edgecolor="white", linewidth=0.6, zorder=2))
            axb.text(j, i, "–", ha="center", va="center", fontsize=7, color="#999999", zorder=3)
        else:
            r = mat.iloc[i, j]
            mark = "*" if bool(sgl.iloc[i, j]) else ""
            axb.text(j, i, (f"{r:.1f}" if r < 10 else f"{r:.0f}") + mark, ha="center", va="center",
                     fontsize=7, color="white" if abs(lv[i, j]) > 1.35 else "#111111", zorder=3)
cum = 0
for _, g in PT_AXES:
    cum += len(g)
    if cum < len(pts):
        axb.vlines(cum - 0.5, -0.5, len(order_all) - 0.5, color="white", lw=2.0, zorder=5)
prev = None
for i, r in enumerate(rec_all.itertuples()):
    if prev is not None and r.payload_class != prev:
        axb.axhline(i - 0.5, color="white", lw=2.0, zorder=5)
    prev = r.payload_class
axb.set_yticks(np.arange(len(order_all))); yl = axb.set_yticklabels(order_all, fontsize=7.5, fontweight="bold")
for i, r in enumerate(rec_all.itertuples()): yl[i].set_color(COLORS.get(r.payload_class, "#000000"))
axb.set_xticks(np.arange(len(pts))); axb.set_xticklabels([SHORT[p] for p in pts], rotation=45, ha="right", fontsize=7)
axb.tick_params(length=0)
axb.set_xticks(np.arange(-0.5, len(pts), 1), minor=True)
axb.set_yticks(np.arange(-0.5, len(order_all), 1), minor=True)
axb.grid(which="minor", color="white", linewidth=0.55)
axb.tick_params(which="minor", bottom=False, left=False)
for s in axb.spines.values(): s.set_visible(False)
# group headers above heatmap
centers = []; cum = 0
for name, g in PT_AXES:
    centers.append((name, cum + (len(g) - 1) / 2)); cum += len(g)
axb.set_ylim(len(order_all) - 0.5, -1.05)
for name, x in centers:
    axb.text(x, -0.72, name, ha="center", va="bottom", fontsize=7.5, fontweight="bold", clip_on=False)
    axb.plot([x - 0.35, x + 0.35], [-0.60, -0.60], color="#222222", lw=0.6, clip_on=False)
cb = fig.colorbar(im, ax=axb, fraction=0.028, pad=0.025)
cb.set_label("log2(ROR)", fontsize=7); cb.set_ticks([-3, 0, 3]); cb.set_ticklabels(["≤−3", "0", "≥3"]); cb.ax.tick_params(labelsize=7)
lab(axb, "b", dx=-0.10)

# c four-axis heatmap, full width
axc = fig.add_subplot(gs[1, :])
keys = ["prerenal", "tubular", "metabolic", "undifferentiated"]
t3 = axis.set_index("drug_key").loc[order3]
v = t3[keys].to_numpy()
from matplotlib.colors import TwoSlopeNorm
norm = TwoSlopeNorm(vmin=-3, vcenter=0, vmax=6)
im2 = axc.imshow(v, aspect="auto", cmap="RdBu_r", norm=norm, origin="upper")
for i in range(v.shape[0]):
    for j in range(v.shape[1]):
        axc.text(j, i, f"{v[i,j]:.1f}", ha="center", va="center", fontsize=7.5,
                 color="white" if norm(v[i,j]) < 0.18 or norm(v[i,j]) > 0.86 else "#111111")
axc.set_yticks(np.arange(len(order3))); yl2 = axc.set_yticklabels(order3, fontsize=7.5, fontweight="bold")
for i, r in enumerate(rec3.itertuples()): yl2[i].set_color(COLORS.get(r.payload_class, "#000000"))
axc.set_xticks(range(4)); axc.set_xticklabels(["Prerenal", "Tubular", "Metabolic", "Undiff."], fontsize=7.5)
axc.tick_params(length=0)
for s in axc.spines.values(): s.set_visible(False)
cb2 = fig.colorbar(im2, ax=axc, fraction=0.022, pad=0.025)
cb2.set_label("Mean log2(ROR)", fontsize=7); cb2.set_ticks([-3, 0, 3, 6]); cb2.ax.tick_params(labelsize=7)
lab(axc, "c", dx=-0.10)

# global keys
handles = [Patch(facecolor=COLORS[c], label=CLAB[c]) for c in ALL_CLASS_ORDER]
fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.085, 0.055), ncol=4,
           frameon=False, title="Payload class", title_fontsize=7.5)
fig.text(0.085, 0.015, "Grey + dash: <3 reports (not tested). Asterisk: ROR lower 95% CI >1. Panel c shows the nine Tier 3 drugs.",
         fontsize=7, color="#444444")
fig.savefig(os.path.join(DEST, "Figure_2.png"), dpi=600, facecolor="white")
fig.savefig(os.path.join(DEST, "Figure_2.pdf"), facecolor="white")
plt.close(fig)
print("Figure 2 final saved", mat.shape)
