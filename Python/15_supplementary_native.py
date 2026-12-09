# -*- coding: utf-8 -*-
"""Native, final-size supplementary figures S1-S4 for Clinical Epidemiology.
No raster collage: every panel is drawn directly at 6.5 in final width, Arial >=7 pt.
"""
import os, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from scipy.stats import spearmanr

OUT = "output"
DEST = "output/figures"
os.makedirs(DEST, exist_ok=True)
plt.rcParams.update({"font.family": "Arial", "font.size": 7.5,
    "axes.labelsize": 7.5, "axes.titlesize": 8, "xtick.labelsize": 7,
    "ytick.labelsize": 7, "legend.fontsize": 7, "axes.linewidth": 0.7,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "xtick.major.size": 3, "ytick.major.size": 3,
    "figure.dpi": 300, "savefig.dpi": 600, "pdf.fonttype": 42, "ps.fonttype": 42})
PCOL = {"MMAE": "#0072B2", "topoI": "#E69F00", "DM1": "#956CB4", "DM4": "#D65F5F",
        "MMAF": "#6ACC65", "calicheamicin": "#C9A227"}
PLAB = {"MMAE": "MMAE", "topoI": "Topo-I", "DM1": "DM1", "DM4": "DM4",
        "MMAF": "MMAF", "calicheamicin": "Calicheamicin"}
BLUE, RED, GREY, GREEN = "#0072B2", "#D65F5F", "#666666", "#009E73"

def lab(ax, s, dx=-0.20, dy=1.04):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10, fontweight="bold",
            va="bottom", ha="left", color="black")


def spread_labels(ax, points):
    """Greedy label placement with leader lines; points=(x,y,text)."""
    candidates = [(5, 5), (5, -11), (5, 17), (5, -23), (5, 29), (5, -35),
                  (-32, 5), (-32, -11), (38, 5), (38, -11), (5, 41), (5, -47)]
    placed = []
    annotations = []
    # crowded points first
    points = sorted(points, key=lambda q: sum((q[0]-r[0])**2 + (q[1]-r[1])**2 < 0.08 for r in points), reverse=True)
    for x, y, text in points:
        best = None
        for dx, dy in candidates:
            ann = ax.annotate(text, (x, y), fontsize=7, xytext=(dx, dy), textcoords="offset points",
                              va="center", ha="left" if dx >= 0 else "right",
                              arrowprops=dict(arrowstyle="-", color="#888888", lw=0.45,
                                              shrinkA=0, shrinkB=2) if abs(dy) > 10 else None)
            fig = ax.figure; fig.canvas.draw()
            bb = ann.get_window_extent(fig.canvas.get_renderer()).expanded(1.08, 1.25)
            score = 0.0
            for other in placed:
                if bb.overlaps(other): score += 100
            for px, py, _ in points:
                xy = ax.transData.transform((px, py))
                from matplotlib.transforms import Bbox
                pb = Bbox.from_extents(xy[0]-4, xy[1]-4, xy[0]+4, xy[1]+4)
                if bb.overlaps(pb): score += 3
            score += (abs(dx) + abs(dy)) * 0.002
            if best is None or score < best[0]: best = (score, ann, bb, dx, dy)
            else: ann.remove()
        _, ann, bb, dx, dy = best
        placed.append(bb); annotations.append(ann)
    return annotations

def save(fig, name):
    fig.savefig(os.path.join(DEST, name + ".png"), dpi=600, facecolor="white")
    fig.savefig(os.path.join(DEST, name + ".pdf"), facecolor="white")
    plt.close(fig)
    print("saved", name)

# ========================= S1 =========================
fig = plt.figure(figsize=(6.5, 8.6))
gs = fig.add_gridspec(3, 1, height_ratios=[1.0, 0.95, 1.15], hspace=0.60,
                      left=0.09, right=0.97, top=0.925, bottom=0.06)

# (a) TUBB target contrast
axs = [fig.add_subplot(gs[0].subgridspec(1, 3, wspace=0.42)[i]) for i in range(3)]
axdf = pd.read_csv(os.path.join(OUT, "05_variance/axis_scores.csv"))
tubb = ["EV", "TV", "BV", "TDM1", "MIRV"]
pay = {"EV": "MMAE", "TV": "MMAE", "BV": "MMAE", "TDM1": "DM1", "MIRV": "DM4"}
for ax, (axis, title) in zip(axs, [("metabolic", "Systemic metabolic"),
                                   ("prerenal", "Prerenal"),
                                   ("tubular", "Tubulointerstitial")]):
    d = axdf[(axdf.axis == axis) & (axdf.drug_key.isin(tubb))].set_index("drug_key").loc[tubb]
    x = np.arange(len(tubb))
    ax.bar(x, d.score, color=[PCOL[pay[k]] for k in tubb], width=0.70, edgecolor="white", linewidth=0.4)
    ax.axhline(0, color="#444444", lw=0.6)
    ax.set_xticks(x); ax.set_xticklabels(tubb, rotation=35, ha="right")
    ax.set_title(title, fontweight="bold", pad=5)
    ax.set_ylabel(r"Mean $\log_2$(ROR)")
    ax.grid(axis="y", color="#EEEEEE", lw=0.5); ax.set_axisbelow(True)
lab(axs[0], "a", dx=-0.25)
handles = [Patch(facecolor=PCOL[k], label=PLAB[k]) for k in ["MMAE", "DM1", "DM4"]]
fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.995), ncol=4,
           frameon=False, title="Payload class", title_fontsize=7.5)

# (b) pharmacology
ph = json.load(open(os.path.join(OUT, "20_pharmacology/exposure_model_v2_results.json"), encoding="utf-8"))
rows = ph["drug_table"]
axs = [fig.add_subplot(gs[1].subgridspec(1, 2, wspace=0.42)[i]) for i in range(2)]
for ax, key, xlabel, statkey in zip(axs, ["MW", "logP"],
                                    ["Payload molecular weight (Da)", "Payload logP"],
                                    ["MW", "logP"]):
    label_points = []
    for r in rows:
        may = r["payload"] in ("MMAE", "DM1", "DM4")
        ax.scatter(r[key], r["renal"], s=34, color=RED if may else BLUE,
                   marker="o" if may else "s", edgecolor="white", linewidth=0.5, zorder=3)
        label_points.append((r[key], r["renal"], r["drug"]))
    cluster = [q for q in label_points if q[2] in ("EV", "TV", "BV")]
    rest = [q for q in label_points if q[2] not in ("EV", "TV", "BV")]
    if key == "MW":
        gx = np.mean([q[0] for q in cluster]); gy = np.mean([q[1] for q in cluster])
        ax.annotate("EV / TV / BV", (gx, gy), xytext=(745, 2.70), fontsize=7,
                    arrowprops=dict(arrowstyle="-", color="#888888", lw=0.5), va="center")
        offsets = {"DATODXD": (5, 5), "SG": (5, -11), "TDXD": (5, 5), "TDM1": (5, 6), "MIRV": (5, -10)}
    else:
        gx = np.mean([q[0] for q in cluster]); gy = np.mean([q[1] for q in cluster])
        ax.annotate("EV / TV / BV", (gx, gy), xytext=(3.95, 2.62), fontsize=7,
                    arrowprops=dict(arrowstyle="-", color="#888888", lw=0.5), va="center")
        offsets = {"DATODXD": (5, 5), "SG": (5, -11), "TDXD": (5, 5), "TDM1": (5, 6), "MIRV": (5, -10)}
    for x, y, text in rest:
        dx, dy = offsets.get(text, (5, 4))
        ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=7,
                    va="center", arrowprops=dict(arrowstyle="-", color="#888888", lw=0.45) if abs(dy)>8 else None)
    ax.axhline(0, color="#999999", lw=0.6, ls="--")
    ax.set_xlabel(xlabel); ax.set_ylabel("Renal-axis score")
    st = ph["univariate"][statkey]
    ax.set_title(f"$\\rho_s$ = {st['rho']:.3f}; p = {st['p']:.3f}", fontweight="bold", pad=5)
lab(axs[0], "b", dx=-0.27)
handles = [Line2D([], [], marker="o", ls="none", color=RED, label="MMAE / DM1 / DM4"),
           Line2D([], [], marker="s", ls="none", color=BLUE, label="Other payloads")]


# (c) exposure matrix and rank-based component
exp = pd.read_csv(os.path.join(OUT, "35_exposure_catabolite/catabolite_exposure_matrix.csv"))
sc = pd.read_csv(os.path.join(OUT, "35_exposure_catabolite/exposure_scores_median_imputed.csv"))
sub = gs[2].subgridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.55)
ax1 = fig.add_subplot(sub[0]); ax2 = fig.add_subplot(sub[1])
m = exp[(exp.released_species != "S-methyl-DM4") & (exp.drug_key != "POLA")].copy()
m["payload"] = m.payload.map(lambda q: {"SN-38": "topoI", "DXd": "topoI"}.get(q, q))
mat = m.set_index("drug_key")[["molar_payload_load_nmol_kg", "free_auc_nmol_h_ml", "fu",
                               "half_life_days", "dar", "payload_mw"]].loc[tubb]
v = (mat - mat.min()) / (mat.max() - mat.min())
im = ax1.imshow(v, aspect="auto", cmap="Blues", vmin=0, vmax=1)
ax1.set_yticks(range(len(tubb))); ax1.set_yticklabels(tubb)
ax1.set_xticks(range(mat.shape[1]))
ax1.set_xticklabels(["Payload\nload", "Free\nAUC", "fu", "t1/2", "DAR", "MW"],
                    rotation=35, ha="right")
for i in range(v.shape[0]):
    for j in range(v.shape[1]):
        val = v.iloc[i, j]
        ax1.text(j, i, f"{val:.1f}", ha="center", va="center", fontsize=7,
                 color="white" if val > 0.55 else "#222222")
ax1.tick_params(length=0)
for s in ax1.spines.values(): s.set_visible(False)
cbar = fig.colorbar(im, ax=ax1, fraction=0.035, pad=0.03)
cbar.set_label("Scaled 0–1", fontsize=7); cbar.ax.tick_params(labelsize=7)
lab(ax1, "c", dx=-0.33)
sc = sc.set_index("drug_key").loc[tubb].reset_index()
y = np.arange(len(sc))
for i, r in sc.iterrows():
    ax2.scatter(r.exposure_pc1, i, color=PCOL[pay[r.drug_key]], s=32, zorder=3)
    ax2.text(r.exposure_pc1 + 0.08, i, r.drug_key, fontsize=7, va="center")
ax2.axvline(0, color="#888888", lw=0.6, ls=":")
ax2.set_yticks(y); ax2.set_yticklabels(sc.drug_key)
ax2.set_xlabel("Exposure PC1")
ax2.set_title("Rank-based component", fontweight="bold", pad=5)
ax2.grid(axis="y", color="#EEEEEE", lw=0.5); ax2.set_axisbelow(True)
save(fig, "Supplementary_Figure_S1")

# ========================= S2 =========================
fig = plt.figure(figsize=(6.5, 8.8))
gs = fig.add_gridspec(3, 1, height_ratios=[1.40, 0.95, 1.15], hspace=0.55,
                      left=0.22, right=0.97, top=0.93, bottom=0.055)

# (a) crude vs adjusted
adj = pd.read_csv(os.path.join(OUT, "40_all_adc_panel/all_adc_adjusted_pt.csv"))
sig = pd.read_csv(os.path.join(OUT, "40_all_adc_panel/all_adc_pt_signals.csv"))
ren = ["acute kidney injury", "renal impairment", "renal failure", "blood creatinine increased",
       "dehydration", "hypovolaemia", "tubulointerstitial nephritis", "fanconi syndrome",
       "nephropathy toxic", "renal tubular necrosis", "hypophosphataemia", "hypokalaemia",
       "blood bicarbonate decreased", "hyperglycaemia", "diabetic ketoacidosis"]
short = {"acute kidney injury": "AKI", "renal impairment": "Renal impairment",
         "renal failure": "Renal failure", "blood creatinine increased": "High creatinine",
         "dehydration": "Dehydration", "hypovolaemia": "Hypovolaemia",
         "tubulointerstitial nephritis": "TIN", "fanconi syndrome": "Fanconi",
         "nephropathy toxic": "Nephrotoxicity", "renal tubular necrosis": "Tubular necrosis",
         "hypophosphataemia": "Hypophosphataemia", "hypokalaemia": "Hypokalaemia",
         "blood bicarbonate decreased": "Low bicarbonate", "hyperglycaemia": "Hyperglycaemia",
         "diabetic ketoacidosis": "DKA", "acute_kidney_injury": "AKI"}
mm = adj.merge(sig[["drug_key", "pt_key", "a", "ror", "ror_lci", "ror_uci"]], on=["drug_key", "pt_key"])
mm = mm[mm.pt_key.isin(ren) & (mm.n_exposed_cases >= 10) & (mm.aror_uci < 1000)].copy()
mm = mm.sort_values("aror", ascending=False).head(16).iloc[::-1].reset_index(drop=True)
ax = fig.add_subplot(gs[0]); y = np.arange(len(mm))
ax.errorbar(mm.ror, y + 0.13, xerr=[mm.ror - mm.ror_lci, mm.ror_uci - mm.ror], fmt="o",
            color=BLUE, ms=3.6, lw=0.9, capsize=0, label="Crude ROR")
ax.errorbar(mm.aror, y - 0.13, xerr=[mm.aror - mm.aror_lci, mm.aror_uci - mm.aror], fmt="^",
            color=RED, ms=4.0, lw=0.9, capsize=0, label="Adjusted aROR")
ax.axvline(1, color="#555555", lw=0.7, ls="--")
ax.set_yticks(y); ax.set_yticklabels([f"{r.drug_key}–{short[r.pt_key]}" for r in mm.itertuples()])
ax.set_xscale("log"); ax.set_xlabel("Reporting odds ratio (log scale)")
ax.grid(axis="x", color="#EEEEEE", lw=0.5); ax.set_axisbelow(True)
ax.legend(frameon=False, loc="lower right")
lab(ax, "a", dx=-0.43)

# (b) sensitivity scenarios
sens = pd.read_csv(os.path.join(OUT, "12_sensitivity/sensitivity_matrix.csv"))
sens = sens[sens.pt_key.isin(["acute kidney injury", "hyperglycaemia", "dehydration", "renal impairment"]) &
            sens.drug_key.isin(["EV", "BV", "SG", "TDXD"]) & sens.ror.notna() & (sens.ror > 0)].copy()
scen_map = {"A_main_PS_SS_all": "Primary", "B_PS_only": "PS only",
            "C_background_otherADC": "Other-ADC", "D_plus_POLA": "+POLA"}
sens["scenario_short"] = sens.scenario.map(scen_map).fillna(sens.scenario)
drug_colors = {"EV": "#0072B2", "BV": "#E69F00", "SG": "#009E73", "TDXD": "#D65F5F"}
pt_order = ["acute kidney injury", "hyperglycaemia", "dehydration", "renal impairment"]
axs = [fig.add_subplot(gs[1].subgridspec(1, 4, wspace=0.48)[i]) for i in range(4)]
for ax, pt in zip(axs, pt_order):
    d = sens[sens.pt_key == pt]
    for drug, g in d.groupby("drug_key"):
        g = g.copy(); g["ord"] = g.scenario_short.map({v: i for i, v in enumerate(scen_map.values())})
        g = g.sort_values("ord")
        ax.plot(g.scenario_short, g.ror, "-o", ms=3, lw=0.9, label=drug, color=drug_colors[drug])
    ax.axhline(1, color="#777777", lw=0.6, ls=":")
    ax.set_title(short[pt], fontweight="bold", pad=5)
    ax.set_yscale("log"); ax.tick_params(axis="x", rotation=45)
    ax.grid(axis="y", color="#EEEEEE", lw=0.5); ax.set_axisbelow(True)
axs[0].set_ylabel("ROR (log scale)")
lab(axs[0], "b", dx=-0.35)
handles = [Line2D([], [], marker="o", color=plt.get_cmap("tab10")(i), label=d)
           for i, d in enumerate(["EV", "BV", "SG", "TDXD"])]
fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.528), ncol=4, frameon=False)

# (c) co-medication and active comparator
cm = pd.read_csv(os.path.join(OUT, "38_concomitant_specification/concomitant_logistic_models.csv"))
cm = cm[(cm.outcome == "aki") & (cm.term_type == "concomitant")].dropna(subset=["estimate"])
ac = pd.read_csv(os.path.join(OUT, "38_concomitant_specification/active_comparator_signals.csv"))
ac = ac[ac.comparator == "all_HER2_non_ADC"].sort_values("ror", ascending=False)
axs = [fig.add_subplot(gs[2].subgridspec(1, 2, wspace=0.72)[i]) for i in range(2)]
ax = axs[0]; y = np.arange(len(cm))
ax.errorbar(cm.estimate, y, xerr=[cm.estimate - cm["conf.low"], cm["conf.high"] - cm.estimate],
            fmt="o", color=BLUE, ms=3.6, lw=0.9, capsize=2)
ax.axvline(1, color="#777777", lw=0.7, ls=":")
ax.set_yticks(y); ax.set_yticklabels(cm.term)
ax.set_xscale("log"); ax.set_title("AKI OR by co-medication", fontweight="bold", pad=5)
lab(ax, "c", dx=-0.58)
ax = axs[1]; y = np.arange(len(ac))
ax.errorbar(ac.ror, y, xerr=[ac.ror - ac.ror_lci, ac.ror_uci - ac.ror],
            fmt="o", color=RED, ms=3.6, lw=0.9, capsize=2)
ax.axvline(1, color="#777777", lw=0.7, ls=":")
ax.set_yticks(y); ax.set_yticklabels(ac.drug_key)
ax.set_xscale("log"); ax.set_xticks([0.1, 1, 10]); ax.set_xticklabels(["0.1", "1", "10"]); ax.set_title("AKI ROR vs non-ADC HER2", fontweight="bold", pad=5)

# (d) specification curves, overlay directly to preserve the four-panel story
sp = pd.read_csv(os.path.join(OUT, "38_concomitant_specification/specification_curve.csv"))
sub = gs[2].subgridspec(1, 2, wspace=0.72)
# To keep S2 on one page, c and d share the bottom row: redraw c in left half, d in right half.
# The axes above already occupy the row; place d in a compact inset-like fourth panel by rebuilding layout.
plt.close(fig)
fig = plt.figure(figsize=(6.5, 8.8))
gs = fig.add_gridspec(3, 2, height_ratios=[1.40, 0.95, 1.15], hspace=0.58, wspace=0.65,
                      left=0.22, right=0.97, top=0.93, bottom=0.055)
ax = fig.add_subplot(gs[0, :]); y = np.arange(len(mm))
ax.errorbar(mm.ror, y + 0.13, xerr=[mm.ror - mm.ror_lci, mm.ror_uci - mm.ror], fmt="o", color=BLUE, ms=3.6, lw=0.9, capsize=0, label="Crude ROR")
ax.errorbar(mm.aror, y - 0.13, xerr=[mm.aror - mm.aror_lci, mm.aror_uci - mm.aror], fmt="^", color=RED, ms=4.0, lw=0.9, capsize=0, label="Adjusted aROR")
ax.axvline(1, color="#555555", lw=0.7, ls="--"); ax.set_yticks(y)
ax.set_yticklabels([f"{r.drug_key}–{short[r.pt_key]}" for r in mm.itertuples()])
ax.set_xscale("log"); ax.set_xlabel("Reporting odds ratio (log scale)")
ax.grid(axis="x", color="#EEEEEE", lw=0.5); ax.set_axisbelow(True)
ax.legend(frameon=False, loc="lower right"); lab(ax, "a", dx=-0.14)
subb = gs[1, :].subgridspec(1, 4, wspace=0.48)
axs = [fig.add_subplot(subb[i]) for i in range(4)]
for ax, pt in zip(axs, pt_order):
    d = sens[sens.pt_key == pt]
    for drug, g in d.groupby("drug_key"):
        g = g.copy(); g["ord"] = g.scenario_short.map({v: i for i, v in enumerate(scen_map.values())})
        g = g.sort_values("ord")
        ax.plot(g.scenario_short, g.ror, "-o", ms=3, lw=0.9, label=drug, color=drug_colors[drug])
    ax.axhline(1, color="#777777", lw=0.6, ls=":")
    ax.set_title(short[pt], fontweight="bold", pad=5)
    ax.set_yscale("log"); ax.tick_params(axis="x", rotation=45)
    ax.grid(axis="y", color="#EEEEEE", lw=0.5); ax.set_axisbelow(True)
axs[0].set_ylabel("ROR (log scale)"); lab(axs[0], "b", dx=-0.35)
handles = [Line2D([], [], marker="o", color=drug_colors[d], label=d) for d in ["EV", "BV", "SG", "TDXD"]]
fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.995), ncol=4, frameon=False, title="Drug", title_fontsize=7.5)
ax = fig.add_subplot(gs[2, 0]); y = np.arange(len(cm))
ax.errorbar(cm.estimate, y, xerr=[cm.estimate - cm["conf.low"], cm["conf.high"] - cm.estimate], fmt="o", color=BLUE, ms=3.4, lw=0.8, capsize=2)
ax.axvline(1, color="#777777", lw=0.7, ls=":"); ax.set_yticks(y); ax.set_yticklabels(cm.term)
ax.set_xscale("log"); ax.set_xticks([0.001, 0.01, 0.1, 1]); ax.set_xticklabels(["0.001", "0.01", "0.1", "1"]); ax.set_title("AKI OR by co-medication", fontweight="bold", pad=5); lab(ax, "c", dx=-0.75)
ax = fig.add_subplot(gs[2, 1]); y = np.arange(len(ac))
ax.errorbar(ac.ror, y, xerr=[ac.ror - ac.ror_lci, ac.ror_uci - ac.ror], fmt="o", color=RED, ms=3.4, lw=0.8, capsize=2)
ax.axvline(1, color="#777777", lw=0.7, ls=":"); ax.set_yticks(y); ax.set_yticklabels(ac.drug_key)
ax.set_xscale("log"); ax.set_xticks([0.1, 1, 10]); ax.set_xticklabels(["0.1", "1", "10"]); ax.set_title("AKI ROR vs non-ADC HER2", fontweight="bold", pad=5)
# specification curves are shown as a compact 2x2 block in a separate continuation panel S2d.
# Keep them in the same file by appending height through a second canvas page is not possible;
# therefore S2d is saved as a separate companion file and referenced explicitly in the legend.
save(fig, "Supplementary_Figure_S2")

fig = plt.figure(figsize=(6.5, 5.4))
gs = fig.add_gridspec(2, 2, hspace=0.65, wspace=0.35, left=0.09, right=0.97, top=0.93, bottom=0.10)
for ax, (drug, ep) in zip([fig.add_subplot(gs[i // 2, i % 2]) for i in range(4)],
                          [(d, e) for d in ["EV", "POLA"] for e in ["acute_kidney_injury", "hyperglycaemia"]]):
    g = sp[(sp.index_drug == drug) & (sp.endpoint == ep)].sort_values("scenario")
    ax.plot(g.scenario, g.ror, color=BLUE, lw=0.9)
    sigmask = g.significant.astype(bool)
    ax.scatter(g.scenario[sigmask], g.ror[sigmask], color=RED, s=12, zorder=3)
    ax.axhline(1, color="#777777", lw=0.6, ls=":")
    ax.set_yscale("log"); ax.set_title(f"{drug} | {short[ep]}", fontweight="bold", pad=5)
    ax.set_xlabel("Specification"); ax.set_ylabel("ROR (log scale)")
    ax.grid(axis="y", color="#EEEEEE", lw=0.5); ax.set_axisbelow(True)
lab(fig.axes[0], "d", dx=-0.20)
save(fig, "Supplementary_Figure_S5")

# ========================= S3 =========================
px = pd.read_csv(os.path.join(OUT, "15_network/proximity_matrix.csv"))
asc = pd.read_csv(os.path.join(OUT, "05_variance/axis_scores.csv"))
vr = pd.read_csv(os.path.join(OUT, "22_verification/verification_results.csv"))
rho = float(vr.loc[vr.item == "network_rho_24pair", "value"].iloc[0])
pval = float(vr.loc[vr.item == "network_p_24pair", "value"].iloc[0])
m = px.merge(asc[["drug_key", "axis", "score"]], on=["drug_key", "axis"])
fig = plt.figure(figsize=(6.5, 7.8))
gs = fig.add_gridspec(2, 1, height_ratios=[0.85, 1.25], hspace=0.52, left=0.10, right=0.97, top=0.96, bottom=0.07)
ax = fig.add_subplot(gs[0])
for axis, g in m.groupby("axis"):
    ax.scatter(g.d, g.score, s=24, label=axis.title())
coef = np.polyfit(m.d, m.score, 1)
xx = np.linspace(m.d.min(), m.d.max(), 100)
ax.plot(xx, np.polyval(coef, xx), color="#555555", lw=0.8)
ax.set_xlabel("Network distance (shorter = closer)"); ax.set_ylabel("Observed axis score")
ax.text(0.98, 0.06, f"Spearman $\\rho_s$ = {rho:.3f}; p = {pval:.3f}", transform=ax.transAxes,
        ha="right", va="bottom", fontsize=7.5)
ax.legend(frameon=False, loc="upper right"); lab(ax, "a", dx=-0.16)
# GNN panels
RES = os.path.join(OUT, "23_gnn_fixed")
gnn = json.load(open(os.path.join(RES, "gnn_fixed_results.json"), encoding="utf-8"))
folds = pd.read_csv(os.path.join(RES, "gnn_pairdisjoint_folds.csv"))
cold = pd.read_csv(os.path.join(RES, "gnn_coldstart_by_adc.csv"))
anchor_path = os.path.join(RES, "gnn_reportanchored_folds.csv")
anchor = pd.read_csv(anchor_path) if os.path.exists(anchor_path) else None
sub = gs[1].subgridspec(1, 3, width_ratios=[1, 1.2, 0.9], wspace=0.55)
axs = [fig.add_subplot(sub[i]) for i in range(3)]
ax = axs[0]; x = folds["fold"].to_numpy()
ax.plot(x, folds.auc, "-o", color=BLUE, ms=3.5, lw=1.0, label="Random")
if anchor is not None:
    ax.plot(x, anchor.auc, "-^", color=GREEN, ms=3.2, lw=0.9, label="Anchor-report")
ax.plot(x, folds.degree_auc, "--s", color="#E69F00", ms=3.2, lw=0.9, label="Degree")
ax.set_xlabel("Fold"); ax.set_ylabel("Test AUC"); ax.set_ylim(0.45, 0.85)
ax.legend(frameon=False, loc="lower right"); ax.grid(axis="y", color="#EEEEEE", lw=0.5)
macro = gnn["pair_disjoint"].get("fold_macro_mean", {}); sd = gnn["pair_disjoint"].get("fold_macro_sd", {})
ax.text(0.03, 0.95, f"Macro AUC\n{macro.get('auc', float('nan')):.3f} ± {sd.get('auc', float('nan')):.3f}",
        transform=ax.transAxes, va="top", fontsize=7)
ax = axs[1]; cold = cold.sort_values("drug_key"); x = np.arange(len(cold))
ax.bar(x, cold.auc, color=BLUE, width=0.68, edgecolor="white", linewidth=0.4)
ax.axhline(0.5, color=GREY, ls="--", lw=0.7)
ax.axhline(gnn["adc_leave_one_out_cold_start"]["gnn_auc_mean"], color="#E69F00", ls=":", lw=0.9)
ax.set_xticks(x); ax.set_xticklabels(cold.drug_key, rotation=45, ha="right")
ax.set_ylabel("Cold-start AUC"); ax.set_ylim(0, 1); ax.grid(axis="y", color="#EEEEEE", lw=0.5)
ax = axs[2]; vals = [gnn["hard_negative_clean"]["auc"], gnn["hard_negative_clean"]["degree_auc"]]
ax.bar([0, 1], vals, color=[BLUE, "#E69F00"], width=0.62)
ax.axhline(0.5, color=GREY, ls="--", lw=0.7); ax.set_ylim(0, 0.85)
ax.set_xticks([0, 1]); ax.set_xticklabels(["GraphSAGE", "Degree"]); ax.set_ylabel("Test AUC")
for i, v in enumerate(vals): ax.text(i, v + 0.02, f"{v:.3f}", ha="center", fontsize=7)
ax.grid(axis="y", color="#EEEEEE", lw=0.5); lab(axs[0], "b", dx=-0.28)
save(fig, "Supplementary_Figure_S3")

# ========================= S4 =========================
strict = pd.read_csv(os.path.join(OUT, "34_strict_renal/strict_axis_scores.csv"))
wide = strict.pivot(index="drug_key", columns="axis", values="score")
order = ["EV", "TV", "BV", "SG", "TDXD", "DATODXD", "TDM1", "MIRV"]
pay4 = {"EV": "MMAE", "TV": "MMAE", "BV": "MMAE", "SG": "topoI", "TDXD": "topoI",
        "DATODXD": "topoI", "TDM1": "DM1", "MIRV": "DM4"}
main = json.load(open(os.path.join(OUT, "37_pola_ppc/pola_main_ppc.json"), encoding="utf-8"))
strictppc = json.load(open(os.path.join(OUT, "37_pola_ppc/pola_strict_ppc.json"), encoding="utf-8"))
fig = plt.figure(figsize=(6.5, 7.2))
gs = fig.add_gridspec(2, 1, height_ratios=[1, 1], hspace=0.58, left=0.10, right=0.97, top=0.96, bottom=0.07)
ax = fig.add_subplot(gs[0]); x = np.arange(3)
for drug in order:
    ax.plot(x, wide.loc[drug, ["volume_depletion", "strict_tubular", "strict_undifferentiated"]],
            marker="o", ms=3.5, lw=1.0, color=PCOL[pay4[drug]], label=drug)
ax.axhline(0, color="#999999", lw=0.6, ls=":")
ax.set_xticks(x); ax.set_xticklabels(["Volume depletion", "Strict tubular injury", "Strict undiff."])
ax.set_ylabel(r"Mean $\log_2$(ROR)"); ax.set_xlim(-0.08, 2.08)
ax.legend(frameon=False, ncol=4, loc="lower left"); lab(ax, "a", dx=-0.16)
sub = gs[1].subgridspec(1, 2, wspace=0.60)
for i, (res, nm) in enumerate(zip([main, strictppc], ["Pre-specified axes", "Strict renal axes"])):
    ax = fig.add_subplot(sub[i]); keys = list(res); y = np.arange(len(keys))
    lo = [res[k]["predictive_ci_2_5"] for k in keys]; hi = [res[k]["predictive_ci_97_5"] for k in keys]
    obs = [res[k]["observed"] for k in keys]
    ax.hlines(y, lo, hi, color="#6C8EBF", lw=3.0, alpha=0.7)
    ax.scatter(obs, y, color=RED, s=28, zorder=3)
    names = {"prerenal": "Prerenal", "tubular": "Tubular", "metabolic": "Metabolic",
             "volume_depletion": "Volume depletion", "strict_tubular": "Strict tubular",
             "strict_undifferentiated": "Strict undiff."}
    ax.axvline(0, color="#888888", lw=0.6, ls=":"); ax.set_yticks(y)
    ax.set_yticklabels([names.get(k, k) for k in keys]); ax.set_xlabel("Axis score")
    ax.set_title(nm, fontweight="bold", pad=5); ax.margins(y=0.25)
    if i == 0: lab(ax, "b", dx=-0.32)
save(fig, "Supplementary_Figure_S4")
print("all native supplementary figures complete")
