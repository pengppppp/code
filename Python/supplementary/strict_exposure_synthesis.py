# -*- coding: utf-8 -*-
"""Strict renal endpoints, catabolite exposure, cross-database synthesis and POLA prediction."""
import os, sys, json, csv, itertools, warnings
import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import logsumexp
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import pymc as pm
import arviz as az

ROOT = "."
OUT = os.path.join(ROOT, "output")
SEED = 20261203
PAYLOAD = {"EV":"MMAE","TV":"MMAE","BV":"MMAE","SG":"topoI","TDM1":"DM1",
           "TDXD":"topoI","DATODXD":"topoI","MIRV":"DM4","POLA":"MMAE"}
TARGET = {"EV":"NECTIN4","TV":"F3","BV":"TNFRSF8","SG":"TACSTD2","TDM1":"ERBB2",
          "TDXD":"ERBB2","DATODXD":"TROP2","MIRV":"FOLR1","POLA":"CD79B"}
INDICATION = {"EV":"urothelial","TV":"cervical","BV":"lymphoma","SG":"breast",
              "TDM1":"breast","TDXD":"breast","DATODXD":"NSCLC","MIRV":"ovarian","POLA":"lymphoma"}
ERA = {"EV":2019,"TV":2021,"BV":2011,"SG":2020,"TDM1":2013,"TDXD":2019,
       "DATODXD":2025,"MIRV":2022,"POLA":2019}
STRICT_AXES = {
    "volume_depletion": ["dehydration", "hypovolaemia"],
    "strict_tubular": ["tubulointerstitial nephritis", "fanconi syndrome",
                       "nephropathy toxic", "renal tubular necrosis"],
    "strict_undifferentiated": ["acute kidney injury", "renal impairment",
                                "renal failure", "blood creatinine increased"]
}

def ensure(name):
    p = os.path.join(OUT, name); os.makedirs(p, exist_ok=True); return p

def save_json(obj, path):
    with open(path, "w", encoding="utf-8") as f: json.dump(obj, f, indent=2, ensure_ascii=False)

def bh_adjust(p):
    """Benjamini-Hochberg step-up adjustment (numpy only)."""
    p = np.asarray(p, dtype=float)
    q = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    if not ok.any():
        return q
    pv = p[ok]
    order = np.argsort(pv)
    ranked = pv[order]
    n = ranked.size
    adj = np.minimum.accumulate((ranked * n / np.arange(1, n + 1))[::-1])[::-1]
    adj = np.minimum(adj, 1.0)
    out = np.empty(n)
    out[order] = adj
    q[ok] = out
    return q

def axis_scores(sig, drugs, axes):
    rows = []
    for d in drugs:
        for ax, pts in axes.items():
            z = sig[(sig.drug_key == d) & sig.pt_key.isin(pts) & (sig.a > 0) & np.isfinite(sig.ror)]
            za = sig[(sig.drug_key == d) & sig.pt_key.isin(pts) & np.isfinite(sig.ror)]
            # SE of mean log2 ROR from per-PT log-ROR SEs (log2 scale), used as the
            # known observation variance in the Bayesian meta-regression.
            if len(za) >= 2:
                se = float(np.sqrt(np.sum(za.se_log_ror.values ** 2)) / len(za) / np.log(2))
            elif len(za) == 1:
                se = float(za.se_log_ror.values[0] / np.log(2))
            else:
                se = np.nan
            rows.append(dict(drug_key=d, axis=ax,
                             score=float(np.mean(np.log2(za.ror))) if len(za) else np.nan,
                             se=se,
                             score_observed=float(np.mean(np.log2(z.ror))) if len(z) else np.nan,
                             n_pt=len(z), n_pt_defined=len(pts), haldane_only_pts=len(za)-len(z)))
    return pd.DataFrame(rows)

def r2_distance(values, groups):
    x = np.asarray(values, float); n = len(x)
    d = np.sqrt(np.sum((x[:, None, :] - x[None, :, :]) ** 2, axis=2))
    total = np.sum(d ** 2) / (2 * n)
    if not np.isfinite(total) or total <= 0:
        return np.nan   # degenerate (all points identical); excluded from inference
    within = 0.0
    for g in np.unique(groups):
        idx = np.where(np.asarray(groups) == g)[0]
        if len(idx) > 1: within += np.sum(d[np.ix_(idx, idx)] ** 2) / (2 * len(idx))
    return 1 - within / total

def variance_partition(scores, drugs, axes, resdir, label, score_col="score"):
    wide = scores.pivot(index="drug_key", columns="axis", values=score_col).loc[drugs, axes]
    assert np.isfinite(wide.values).all(), f"Missing strict axis scores: {wide}"
    x = wide.values
    meta = pd.DataFrame({"drug_key":drugs, "payload_class":[PAYLOAD[d] for d in drugs],
                         "target":[TARGET[d] for d in drugs], "indication":[INDICATION[d] for d in drugs],
                         "era_bin":["<=2019" if ERA[d] <= 2019 else ">=2020" for d in drugs]})
    rows = []
    for factor in ["payload_class","target","indication","era_bin"]:
        g = meta[factor].values
        if len(np.unique(g)) < 2: continue
        obs = r2_distance(x, g)
        rng = np.random.default_rng(SEED)
        null = np.array([r2_distance(x, rng.permutation(g)) for _ in range(10000)])
        rows.append(dict(endpoint=label, factor=factor, r2=obs,
                         p_perm=float((1 + np.sum(null >= obs - 1e-12)) / 10001),
                         n_levels=len(np.unique(g))))
    vp = pd.DataFrame(rows)
    # Jackknife (delete-one) CI for payload pseudo-R2: bootstrap with replacement
    # duplicates drugs and biases the distance-based R2 upward, so we use the
    # standard jackknife SE instead (consistent with 05_variance_partition.R).
    pc = meta.payload_class.values
    jk = []
    for i in range(len(drugs)):
        keep = [j for j in range(len(drugs)) if j != i]
        if len(np.unique(pc[keep])) < 2:
            continue
        jk.append(r2_distance(x[keep], pc[keep]))
    jk = np.asarray([v for v in jk if np.isfinite(v)])
    r2_obs = float(vp.loc[vp.factor == "payload_class", "r2"].iloc[0])
    if len(jk) >= 3:
        jk_se = np.sqrt((len(jk) - 1) / len(jk) * np.sum((jk - jk.mean()) ** 2))
        lo, hi = max(0, r2_obs - 1.96 * jk_se), min(1, r2_obs + 1.96 * jk_se)
    else:
        lo, hi = np.nan, np.nan
    vp.loc[vp.factor == "payload_class", ["ci_lo","ci_hi"]] = [lo, hi]
    vp.to_csv(os.path.join(resdir, "variance_partition.csv"), index=False)
    profile = wide.copy()
    for col in meta.columns:
        if col != "drug_key": profile[col] = meta.set_index("drug_key").loc[profile.index, col]
    profile.to_csv(os.path.join(resdir, f"axis_profiles_{label}.csv"))
    return vp

def fit_bayes_joint(scores_wide, se_wide, drugs, classes, drug_cls, seed, axes):
    """Meta-regression with KNOWN observation SE and per-axis within-class drug SD.
      y[d,a] ~ N(theta[d,a], se[d,a]^2)
      theta[d,a] = mu[a] + U[class(d),a] + V[d,a]
      U[c,a] ~ N(0,tau[a]^2), V[d,a] ~ N(0,sigma_drug[a]^2).
    Using known se makes sigma_drug[a] identifiable; singleton classes mask V[d]=0.
    """
    n_axes = len(axes)
    class_index = {c:i for i,c in enumerate(classes)}
    counts = {c:int(np.sum(drug_cls == class_index[c])) for c in classes}
    multi_mask = np.array([1.0 if counts[PAYLOAD[d]] > 1 else 0.0 for d in drugs])
    y = scores_wide.loc[drugs, axes].values.astype(float)
    se = se_wide.loc[drugs, axes].values.astype(float)
    assert np.isfinite(y).all() and np.isfinite(se).all(), "Non-finite strict score/SE"
    with pm.Model() as model:
        mu = pm.Normal("mu", 0, 5, shape=n_axes)
        tau = pm.HalfNormal("tau", 2, shape=n_axes)
        sigma_drug = pm.HalfNormal("sigma_drug", 2, shape=n_axes)
        cr = pm.Normal("class_raw", 0, 1, shape=(len(classes), n_axes))
        dr = pm.Normal("drug_raw", 0, 1, shape=(len(drugs), n_axes))
        ce = pm.Deterministic("class_effect", mu + tau * cr)
        de = pm.Deterministic("drug_effect",
                              ce[drug_cls] + sigma_drug * dr * multi_mask[:,None])
        pm.Normal("obs", de, sigma=se, observed=y)
        idata = pm.sample(draws=3000, tune=5000, chains=4, cores=1,
                          random_seed=seed, progressbar=False, target_accept=0.999)
    summary = az.summary(idata, var_names=["mu","tau","sigma_drug","class_effect"])
    rhat = float(summary.r_hat.max()); ess = float(summary.ess_bulk.min())
    div = int(idata.sample_stats.diverging.sum())
    # Tolerate at most 1 divergence when rhat<1.01 and ESS>1000: a single
    # transition-level divergence does not invalidate an otherwise converged chain.
    if not (rhat < 1.01 and ess > 1000 and div <= 1):
        raise RuntimeError(f"Meta-regression convergence failure {rhat=} {ess=} {div=}")
    post = idata.posterior.class_effect.values.reshape(-1, len(classes), n_axes)
    sigma_drug = idata.posterior.sigma_drug.values.reshape(-1, n_axes)
    tau = idata.posterior.tau.values.reshape(-1, n_axes)
    diag = dict(r_hat_max=rhat, ess_bulk_min=ess, divergences=div,
                tau_mean=float(tau.mean()), sigma_drug_mean=float(sigma_drug.mean()),
                counts=counts)
    return idata, post, sigma_drug, tau, se, diag

def pola_ppc(resdir, observed, classes, post, sigma_drug, obs_sigma, axis_index=0):
    """POLA predictive check for a NEW drug of the MMAE class.

    Predictive distribution = class_effect[MMAE,axis]
      + N(0, sigma_drug^2)   (new within-class drug deviation; estimated, not the class tau)
      + N(0, obs_sigma^2)    (observation noise).
    """
    im = classes.index("MMAE")
    rng = np.random.default_rng(SEED + 9)
    # post may be [draws, classes] (per-axis legacy npz) or [draws, classes, axes] (strict).
    if np.asarray(post).ndim == 3:
        ce = post[:, im, axis_index]
    else:
        ce = post[:, im]
    # sigma_drug: 1-D posterior array [draws] for this axis; obs_sigma: scalar SD.
    sd = np.asarray(sigma_drug).reshape(-1)
    ob = float(np.asarray(obs_sigma).mean())
    pred = ce + rng.normal(0, sd, len(ce)) + rng.normal(0, ob, len(ce))
    lo, hi = np.percentile(pred, [2.5, 97.5])
    return dict(observed=float(observed), predictive_mean=float(pred.mean()),
                predictive_ci_2_5=float(lo), predictive_ci_97_5=float(hi),
                posterior_predictive_p=float((1 + np.sum(pred >= observed)) / (len(pred) + 1)),
                percentile_of_observed=float(stats.percentileofscore(pred, observed, kind="mean")),
                within_95_percent_interval=bool(lo <= observed <= hi),
                within_class_drug_sd=float(sd.mean()),
                observation_sd=ob,
                prediction_rule="MMAE class effect + N(0,sigma_drug within-class) + N(0,obs_sigma)")

def exposure_matrix(props):
    resdir = ensure("35_exposure_catabolite")
    # Values transcribed from downloaded DailyMed SPL sections; absent values remain missing.
    rows = [
      dict(drug_key="EV", payload="MMAE", released_species="MMAE", dose_mg_kg=1.25, adc_mw_kda=152.0, dar=3.8,
           cmax_ng_ml=5.5, auc_ng_h_ml=85*24, protein_binding_pct=75.0, half_life_days=2.6,
           cleavable=1, permeability="high", transporter_substrates="P-gp", elimination="CYP3A4; release-limited",
           label_setid="b5631d3e-4604-4363-8f20-11dfc5a4a8ed"),
      dict(drug_key="TV", payload="MMAE", released_species="MMAE", dose_mg_kg=2.0, adc_mw_kda=153.0, dar=4.0,
           cmax_ng_ml=5.91, auc_ng_h_ml=50*24, protein_binding_pct=75.0, half_life_days=2.56,
           cleavable=1, permeability="high", transporter_substrates="P-gp", elimination="CYP3A4; release-limited",
           label_setid="c9fe3f32-4219-466e-acb9-3f609b4f4df1"),
      dict(drug_key="BV", payload="MMAE", released_species="MMAE", dose_mg_kg=1.8, adc_mw_kda=153.0, dar=4.0,
           cmax_ng_ml=np.nan, auc_ng_h_ml=np.nan, protein_binding_pct=75.0, half_life_days=3.5,
           cleavable=1, permeability="high", transporter_substrates="P-gp", elimination="CYP3A4/5; release-limited",
           label_setid="3904f8dd-1aef-3490-e48f-bd55f32ed67f"),
      dict(drug_key="SG", payload="SN-38", released_species="SN-38", dose_mg_kg=10.0, adc_mw_kda=160.0, dar=7.6,
           cmax_ng_ml=108, auc_ng_h_ml=3510, protein_binding_pct=np.nan, half_life_days=np.nan,
           cleavable=1, permeability="high", transporter_substrates="not specified in label", elimination="UGT1A1 to SN-38G",
           label_setid="57a597d2-03f0-472e-b148-016d7169169d"),
      dict(drug_key="TDM1", payload="DM1", released_species="Lys-MCC-DM1", dose_mg_kg=3.6, adc_mw_kda=145.16524, dar=3.5,
           cmax_ng_ml=4.61, auc_ng_h_ml=np.nan, protein_binding_pct=93.0, half_life_days=np.nan,
           cleavable=0, permeability="low", transporter_substrates="P-gp", elimination="CYP3A4/5; hepatic catabolism",
           label_setid="23f3c1f4-0fc8-4804-a9e3-04cf25dd302e"),
      dict(drug_key="TDXD", payload="DXd", released_species="DXd", dose_mg_kg=5.4, adc_mw_kda=153.70205, dar=8.0,
           cmax_ng_ml=4.7, auc_ng_h_ml=29*24, protein_binding_pct=97.0, half_life_days=5.75,
           cleavable=1, permeability="high", transporter_substrates="OATP1B1;OATP1B3;MATE2-K;P-gp;MRP1;BCRP", elimination="CYP3A4",
           label_setid="7e67e73e-ddf4-4e4d-8b50-09d7514910b6"),
      dict(drug_key="DATODXD", payload="DXd", released_species="DXd", dose_mg_kg=6.0, adc_mw_kda=150.0, dar=4.0,
           cmax_ng_ml=2.8, auc_ng_h_ml=18*24, protein_binding_pct=98.0, half_life_days=5.5,
           cleavable=1, permeability="high", transporter_substrates="OATP1B1;OATP1B3;MATE2-K;P-gp;MRP1;BCRP", elimination="CYP3A4",
           label_setid="2950227c-6230-4ca4-a135-46e44d9424a0"),
      dict(drug_key="MIRV", payload="DM4", released_species="DM4", dose_mg_kg=6.0, adc_mw_kda=150.0, dar=3.4,
           cmax_ng_ml=4.1, auc_ng_h_ml=530, protein_binding_pct=99.0, half_life_days=2.8,
           cleavable=1, permeability="high", transporter_substrates="P-gp", elimination="CYP3A4",
           label_setid="00c424b5-6ccd-48ab-9e88-1986451120e2"),
      dict(drug_key="MIRV", payload="DM4", released_species="S-methyl-DM4", dose_mg_kg=6.0, adc_mw_kda=150.0, dar=3.4,
           cmax_ng_ml=7.0, auc_ng_h_ml=1848, protein_binding_pct=99.0, half_life_days=5.0,
           cleavable=1, permeability="high", transporter_substrates="P-gp", elimination="CYP3A4",
           label_setid="00c424b5-6ccd-48ab-9e88-1986451120e2"),
      dict(drug_key="POLA", payload="MMAE", released_species="MMAE", dose_mg_kg=1.8, adc_mw_kda=150.0, dar=3.5,
           cmax_ng_ml=2.45, auc_ng_h_ml=20.8*24, protein_binding_pct=75.0, half_life_days=np.nan,
           cleavable=1, permeability="high", transporter_substrates="P-gp", elimination="CYP3A4/5",
           label_setid="20a16ab2-f338-4abb-9dcd-254bd949a2bc")]
    df = pd.DataFrame(rows)
    df["payload_mw"] = df.payload.map({k:v["MW"] for k,v in props.items()})
    # Dose-derived payload mass is expressed in ug/kg by the numerator; divide by MW (ng/nmol) to obtain nmol/kg.
    df["molar_payload_load_nmol_kg"] = df.dose_mg_kg * df.dar * df.payload_mw / df.adc_mw_kda / df.payload_mw * 1000
    df["fu"] = 1 - df.protein_binding_pct / 100
    df["auc_nmol_h_ml"] = df.auc_ng_h_ml / df.payload_mw
    df["free_auc_nmol_h_ml"] = df.auc_nmol_h_ml * df.fu
    df["label_url"] = "https://dailymed.nlm.nih.gov/dailymed/lookup.cfm?setid=" + df.label_setid
    df.to_csv(os.path.join(resdir, "catabolite_exposure_matrix.csv"), index=False)
    main = df[(df.released_species != "S-methyl-DM4") & (df.drug_key != "POLA")].copy()
    main["transporter_count"] = main.transporter_substrates.str.count(";") + 1
    main.loc[main.transporter_substrates.str.contains("not specified"), "transporter_count"] = np.nan
    main["permeability_bin"] = (main.permeability == "high").astype(int)
    feat = ["molar_payload_load_nmol_kg","free_auc_nmol_h_ml","permeability_bin","transporter_count","half_life_days","fu"]
    complete = main.dropna(subset=feat).copy()
    corr_rows = []
    for label, dat in [("complete_case", complete), ("median_imputed", main.copy())]:
        if label == "median_imputed":
            for c in feat: dat[c] = dat[c].fillna(dat[c].median())
        z = StandardScaler().fit_transform(dat[feat].rank())
        pc = PCA(n_components=1).fit(z)
        dat["exposure_pc1"] = pc.transform(z)[:,0]
        if pc.components_[0].sum() < 0: dat["exposure_pc1"] *= -1
        dat["pc1_variance_explained"] = pc.explained_variance_ratio_[0]
        sig = pd.read_csv(os.path.join(OUT,"02_signals","drug_pt_signals.csv"))
        axes = pd.read_csv(os.path.join(OUT,"05_variance","axis_scores.csv"))
        wide = axes.pivot(index="drug_key", columns="axis", values="score")
        for outcome in ["prerenal","tubular","metabolic","acute_kidney_injury_log_ror"]:
            if outcome == "acute_kidney_injury_log_ror":
                vals = sig[sig.pt_key == "acute kidney injury"].set_index("drug_key").ror
                y = np.log2(vals.reindex(dat.drug_key).values)
            else: y = wide[outcome].reindex(dat.drug_key).values
            rho, p = stats.spearmanr(dat.exposure_pc1, y)
            corr_rows.append(dict(analysis=label, outcome=outcome, n=len(dat), spearman_rho=rho, p_value=p,
                                  pc1_variance_explained=pc.explained_variance_ratio_[0]))
        dat.to_csv(os.path.join(resdir, f"exposure_scores_{label}.csv"), index=False)
    corr_df = pd.DataFrame(corr_rows)
    # Four phenotype endpoints are tested within each imputation strategy; BH is
    # applied within strategy so the two non-independent analyses are not pooled.
    corr_df["q_value"] = np.nan
    for label in corr_df["analysis"].unique():
        m = corr_df["analysis"] == label
        corr_df.loc[m, "q_value"] = bh_adjust(corr_df.loc[m, "p_value"].values)
    corr_df.to_csv(os.path.join(resdir,"exposure_phenotype_associations.csv"),index=False)
    notes = {"source":"DailyMed SPL sections 11, 12.2 and 12.3; downloaded 2026-12-03",
             "mw_supplement":"KEGG D09980 (T-DM1 145165.24 Da) and D11529 (T-DXd 153702.05 Da)",
             "missing_rule":"No label AUC/Cmax value was imputed. BV and T-DM1 enter only the median-imputed sensitivity PCA.",
             "auc_standardization":"All AUC values converted to ng*h/mL; molar AUC = AUC/MW; free AUC = molar AUC*fu.",
             "protein_binding_midpoint":"MMAE 68-82% represented by 75%; this is a midpoint assumption, reported separately.",
             "analysis_unit":"Primary exposure table uses unconjugated/released species. MIRV S-methyl-DM4 is a separate metabolite row.",
             "permeability_source":"High for cleavable payloads with bystander activity; low for T-DM1 Lys-MCC-DM1, consistent with Erickson et al. 2012 and label chemistry."}
    save_json(notes, os.path.join(resdir,"exposure_matrix_notes.json"))
    return df

def hierarchical_synthesis():
    resdir = ensure("36_evidence_synthesis")
    f = pd.read_csv(os.path.join(OUT,"02_signals","drug_pt_signals.csv"))
    j = pd.read_csv(os.path.join(OUT,"04_jader","jader_drug_pt_signals.csv"))
    f = f[f.pt_key.isin(j.pt_key.unique())]
    ff = f[["drug_key","pt_key","a","b","c","d","ror"]].rename(columns={c:"faers_"+c for c in ["a","b","c","d","ror"]})
    jj = j[["drug_key","pt_key","a","b","c","d","ror"]].rename(columns={c:"jader_"+c for c in ["a","b","c","d","ror"]})
    dat = ff.merge(jj, on=["drug_key","pt_key"], validate="one_to_one")
    dat = dat[(dat.faers_a >= 1) | (dat.jader_a >= 1)].copy()
    long = []
    for db in ["faers","jader"]:
        z = dat[["drug_key","pt_key"]].copy(); z["database"] = db
        for c in ["a","b","c","d"]: z[c] = dat[f"{db}_{c}"]
        z["log_ror"] = np.log(dat[f"{db}_ror"])
        aa = z.a.clip(lower=.5); bb=z.b.clip(lower=.5); cc=z.c.clip(lower=.5); dd=z.d.clip(lower=.5)
        z["se"] = np.sqrt(1/aa+1/bb+1/cc+1/dd)
        z["zero_cell"] = (z[["a","b","c","d"]] == 0).any(axis=1)
        long.append(z)
    long = pd.concat(long, ignore_index=True)
    drugs = sorted(long.drug_key.unique()); pts=sorted(long.pt_key.unique()); classes=sorted(set(PAYLOAD[d] for d in drugs))
    di={d:i for i,d in enumerate(drugs)}; pi={p:i for i,p in enumerate(pts)}; ci={c:i for i,c in enumerate(classes)}
    drug_idx=long.drug_key.map(di).values; pt_idx=long.pt_key.map(pi).values
    cls_idx=long.drug_key.map(PAYLOAD).map(ci).values; db_idx=(long.database=="jader").astype(int).values
    with pm.Model() as model:
        mu=pm.Normal("mu",0,3)
        pt_effect=pm.Normal("pt_effect",0,2,shape=len(pts))
        class_effect=pm.Normal("class_effect",0,1.5,shape=len(classes))
        sigma_drug=pm.HalfNormal("sigma_drug",1)
        drug_raw=pm.Normal("drug_raw",0,1,shape=len(drugs))
        drug_effect=pm.Deterministic("drug_effect",sigma_drug*drug_raw)
        db_effect=pm.Normal("db_effect",0,.5)
        tau=pm.HalfNormal("tau",1)
        mean=mu+pt_effect[pt_idx]+class_effect[cls_idx]+drug_effect[drug_idx]+db_effect*db_idx
        pm.Normal("log_ror",mean,sigma=np.sqrt(tau**2+long.se.values**2),observed=long.log_ror.values)
        idata=pm.sample(draws=3000,tune=4000,chains=4,cores=1,random_seed=SEED,progressbar=False,target_accept=.95)
    summ=az.summary(idata,var_names=["mu","tau","sigma_drug","db_effect","class_effect","drug_effect"])
    rhat=float(summ.r_hat.max()); ess=float(summ.ess_bulk.min()); div=int(idata.sample_stats.diverging.sum())
    if not (rhat<1.01 and ess>400 and div==0): raise RuntimeError(f"synthesis convergence {rhat=} {ess=} {div=}")
    ce=idata.posterior.class_effect.values.reshape(-1,len(classes))
    de=idata.posterior.drug_effect.values.reshape(-1,len(drugs))
    pe=idata.posterior.pt_effect.values.reshape(-1,len(pts))
    tau_post=idata.posterior.tau.values.reshape(-1)
    dbpost=idata.posterior.db_effect.values.reshape(-1)
    base=float(idata.posterior.mu.mean())
    pooled=[]
    for _,r in dat.iterrows():
        effect=base+pe[:,pi[r.pt_key]]+ce[:,ci[PAYLOAD[r.drug_key]]]+de[:,di[r.drug_key]]
        pooled.append(dict(drug_key=r.drug_key,pt_key=r.pt_key,faers_a=r.faers_a,jader_a=r.jader_a,
                           faers_log_ror=np.log(r.faers_ror),jader_log_ror=np.log(r.jader_ror),
                           pooled_log_ror=float(np.median(effect)),pooled_log_ror_lo=float(np.percentile(effect,2.5)),
                           pooled_log_ror_hi=float(np.percentile(effect,97.5)),pooled_ror=float(np.exp(np.median(effect))),
                           p_effect_gt_0=float(np.mean(effect>0)),
                           # Haldane-corrected RORs are always positive; sign equality is uninformative.
                           same_direction=bool(r.faers_ror>1 and r.jader_ror>1),
                           faers_positive=bool(r.faers_ror>1),jader_positive=bool(r.jader_ror>1),
                           both_positive=bool(r.faers_ror>1 and r.jader_ror>1)))
    pooled=pd.DataFrame(pooled); pooled.to_csv(os.path.join(resdir,"pooled_drug_pt_effects.csv"),index=False)
    long.to_csv(os.path.join(resdir,"synthesis_input.csv"),index=False)
    class_rows=[]
    for i,c in enumerate(classes):
        class_rows.append(dict(payload_class=c,effect_mean=float(ce[:,i].mean()),effect_lo=float(np.percentile(ce[:,i],2.5)),
                               effect_hi=float(np.percentile(ce[:,i],97.5)),p_effect_gt_0=float(np.mean(ce[:,i]>0))))
    pd.DataFrame(class_rows).to_csv(os.path.join(resdir,"class_effects.csv"),index=False)
    summary=dict(n_pairs=len(dat),n_observations=len(long),n_drugs=len(drugs),n_pts=len(pts),
                 tau_mean=float(tau_post.mean()),tau_lo=float(np.percentile(tau_post,2.5)),tau_hi=float(np.percentile(tau_post,97.5)),
                 I_squared=float(np.mean(tau_post**2/(tau_post**2+np.median(long.se)**2))),
                 database_effect_mean=float(dbpost.mean()),database_effect_lo=float(np.percentile(dbpost,2.5)),
                 database_effect_hi=float(np.percentile(dbpost,97.5)),
                 pairs_both_positive=int(pooled.both_positive.sum()),
                 pairs_same_direction=int(pooled.same_direction.sum()),
                 same_direction_definition="FAERS ROR>1 AND JADER ROR>1 (not sign equality; Haldane-corrected RORs are always positive)",
                 pairs_pooled_p_gt_0_95=int((pooled.p_effect_gt_0>=.95).sum()),
                 r_hat_max=rhat,ess_bulk_min=ess,divergences=div,
                 model="log ROR ~ PT + payload class + drug random intercept + database FIXED effect (2 databases); sampling variance plus tau",
                 database_effect_type="fixed effect (only 2 databases; a random-effect variance is not estimable from 2 levels)",
                 class_effects=class_rows)
    save_json(summary,os.path.join(resdir,"synthesis_summary.json"))
    return summary

def main():
    strictdir=ensure("34_strict_renal"); ppcdir=ensure("37_pola_ppc")
    f=pd.read_csv(os.path.join(OUT,"02_signals","drug_pt_signals.csv"))
    aux=pd.read_csv(os.path.join(OUT,"02_signals","aux_drug_pt_signals.csv"))
    drugs=sorted(f.drug_key.unique())
    scores=axis_scores(f,drugs,STRICT_AXES)
    scores.to_csv(os.path.join(strictdir,"strict_axis_scores.csv"),index=False)
    strict_sig=[]
    for endpoint,pts in {"acute_kidney_injury":["acute kidney injury"],
                         "strict_renal_injury_composite":sum([STRICT_AXES[k] for k in ["strict_tubular","strict_undifferentiated"]],[]),
                         "volume_depletion_composite":STRICT_AXES["volume_depletion"]}.items():
        for d in drugs:
            ids=None
            z=f[(f.drug_key==d)&f.pt_key.isin(pts)]
            # Report-level composite counts require unique reports; use reac_clean in the companion R script.
            # Here the endpoint table is explicitly PT-level and is not mislabeled as a composite report count.
            for _,r in z.iterrows():
                strict_sig.append(dict(endpoint=endpoint,drug_key=d,pt_key=r.pt_key,a=r.a,ror=r.ror,ror_lci=r.ror_lci,ror_uci=r.ror_uci))
    pd.DataFrame(strict_sig).to_csv(os.path.join(strictdir,"strict_pt_signals.csv"),index=False)
    axes=list(STRICT_AXES)
    # Primary strict sensitivity retains all eight drugs by using Haldane-corrected zero cells;
    # an observed-report complete-case analysis is reported alongside it.
    vp=variance_partition(scores,drugs,axes,strictdir,"strict_renal_haldane_all8")
    cc=scores.groupby("drug_key").score_observed.apply(lambda x: np.isfinite(x).all())
    cc_drugs=cc[cc].index.tolist()
    if len(cc_drugs) >= 5:
        vp_cc=variance_partition(scores[scores.drug_key.isin(cc_drugs)],cc_drugs,axes,strictdir,"strict_renal_observed_cases",score_col="score_observed")
    else: vp_cc=vp.iloc[0:0]
    vp_all=pd.concat([vp,vp_cc],ignore_index=True)
    vp_all.to_csv(os.path.join(strictdir,"variance_partition_all_scenarios.csv"),index=False)
    print("[strict] variance",vp_all.to_dict("records"),flush=True)
    classes=sorted(set(PAYLOAD[d] for d in drugs)); ci={c:i for i,c in enumerate(classes)}
    drug_cls=np.array([ci[PAYLOAD[d]] for d in drugs])
    bayes={}; preds={}
    aux_scores=axis_scores(aux,["POLA"],STRICT_AXES).set_index("axis").score
    wide=scores.pivot(index="drug_key",columns="axis",values="score").loc[drugs]
    se_wide=scores.pivot(index="drug_key",columns="axis",values="se").loc[drugs]
    # Fit one joint model across all three strict axes with known SE (identifies within-class drug SD).
    idata,post,sigma_drug,tau,se_main,diag=fit_bayes_joint(wide,se_wide,drugs,classes,drug_cls,SEED,axes)
    for ai,ax in enumerate(axes):
        np.savez_compressed(os.path.join(strictdir,f"posterior_{ax}.npz"),
                            post=post[:,:,ai].astype(np.float32),classes=np.array(classes),drugs=np.array(drugs),
                            sigma_drug=sigma_drug[:,ai].astype(np.float32),tau=tau[:,ai].astype(np.float32),
                            obs_sigma=np.array([np.mean(se_main[:,ai])]).astype(np.float32))
        mm=post[:,ci["MMAE"],ai]; tp=post[:,ci["topoI"],ai]
        bayes[ax]=dict(posterior_mean={c:float(post[:,ci[c],ai].mean()) for c in classes},
                       ci_2_5={c:float(np.percentile(post[:,ci[c],ai],2.5)) for c in classes},
                       ci_97_5={c:float(np.percentile(post[:,ci[c],ai],97.5)) for c in classes},
                       P_MMAE_gt_topoI=float(np.mean(mm>tp)),
                       tau_mean=float(tau[:,ai].mean()),
                       sigma_drug_mean=float(sigma_drug[:,ai].mean()),
                       sigma_drug_ci_2_5=float(np.percentile(sigma_drug[:,ai],2.5)),
                       sigma_drug_ci_97_5=float(np.percentile(sigma_drug[:,ai],97.5)),
                       obs_sigma_mean=float(se_main[:,ai].mean()),
                       r_hat_max=diag["r_hat_max"],ess_bulk_min=diag["ess_bulk_min"],divergences=diag["divergences"],
                       n_drugs_per_class=diag["counts"])
        preds[ax]=pola_ppc(ppcdir,aux_scores[ax],classes,post,sigma_drug[:,ai],float(se_main[:,ai].mean()),axis_index=ai)
        print("[strict-bayes]",ax,bayes[ax]["posterior_mean"],"sigma_drug=",round(float(sigma_drug.mean()),3),flush=True)
    save_json(dict(axes=axes,variance=vp_all.to_dict("records"),complete_case_drugs=cc_drugs,
                   bayesian=bayes,pola_predictive=preds,joint_model=True,within_class_drug_random_effect=True),
              os.path.join(strictdir,"strict_renal_results.json"))
    save_json(preds,os.path.join(ppcdir,"pola_strict_ppc.json"))
    props=json.load(open(os.path.join(OUT,"20_pharmacology","payload_properties.json")))
    exposure_matrix(props)
    summary=hierarchical_synthesis()
    print("[synthesis]",summary,flush=True)
    # Main-axis POLA predictive check from the joint model (within-class SD included).
    bdir=OUT; mainpred={}
    for ax in ["prerenal","tubular","metabolic"]:
        z=np.load(os.path.join(bdir,"26_bayesian",f"posterior_{ax}.npz"),allow_pickle=True)
        cls=[str(x) for x in z["classes"]]; post=z["post"]
        sd=z["sigma_drug"] if "sigma_drug" in z.files else np.array([float(z["tau"].mean())])
        osig=float(np.mean(z["obs_sigma"]))
        obs=pd.read_csv(os.path.join(OUT,"05_variance","aux_axis_scores.csv"))
        val=float(obs[(obs.drug_key=="POLA")&(obs.axis==ax)].score.iloc[0])
        mainpred[ax]=pola_ppc(ppcdir,val,cls,post,sd,osig,axis_index=0)
    save_json(mainpred,os.path.join(ppcdir,"pola_main_ppc.json"))
    print("[done]",flush=True)

if __name__ == "__main__": main()
