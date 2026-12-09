# -*- coding: utf-8 -*-
"""Bayesian hierarchical meta-regression of payload class on renal axis scores.

Design (meta-analysis style, observation variance known):
  For drug d in payload class c, axis a:
    y[d,a] ~ Normal(theta[d,a], se[d,a]^2)         se from PT-level log-ROR SEs (computed in 05)
    theta[d,a] = mu[a] + U[c,a] + V[d,a]
    U[c,a] ~ Normal(0, tau[a]^2)                   between-class SD, per axis
    V[d,a] ~ Normal(0, sigma_drug[a]^2)            within-class between-drug SD, per axis

The observation variance se[d,a]^2 is treated as KNOWN (meta-analysis convention);
this identifies sigma_drug[a] separately from the sampling noise, so no drug-level
random effect needs to be marginalized. Singleton classes (DM1, DM4) mask V[d]=0
because class and drug effects coincide and are not separable.

The POLA posterior predictive check uses class_effect[MMAE,a] + N(0, sigma_drug[a])
+ N(0, se_POLA[a]) using the within-class SD, never the between-class tau.
"""
import csv, json, os, sys
import numpy as np
import pymc as pm
import arviz as az

ROOT = "."
RES = os.path.join(ROOT, "output", "26_bayesian")
os.makedirs(RES, exist_ok=True)
SEED = 20261201
PAYLOAD = {"EV":"MMAE","TV":"MMAE","BV":"MMAE","SG":"topoI",
           "TDXD":"topoI","DATODXD":"topoI","MIRV":"DM4","TDM1":"DM1"}
AXES = ["prerenal", "tubular", "metabolic"]


def read_axis_scores():
    """Return {drug: {axis: (score, se)}}."""
    prof = {}
    with open(os.path.join(ROOT, "output", "05_variance", "axis_scores.csv"),
              encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            se = float(r["se"]) if r.get("se") not in (None, "", "NA") else np.nan
            prof.setdefault(r["drug_key"], {})[r["axis"]] = (float(r["score"]), se)
    return prof


def build_model(y, se, drugs, classes, drug_cls):
    n_drugs, n_axes = y.shape
    cls_idx = {c: i for i, c in enumerate(classes)}
    counts = {c: int(np.sum(drug_cls == cls_idx[c])) for c in classes}
    multi_mask = np.array([1.0 if counts[PAYLOAD[d]] > 1 else 0.0 for d in drugs])
    if not np.isfinite(se).all():
        raise ValueError("Non-finite observation SE in axis_scores.csv")
    with pm.Model() as model:
        mu = pm.Normal("mu", 0, 5, shape=n_axes)
        tau = pm.HalfNormal("tau", 2, shape=n_axes)
        sigma_drug = pm.HalfNormal("sigma_drug", 2, shape=n_axes)
        class_raw = pm.Normal("class_raw", 0, 1, shape=(len(classes), n_axes))
        drug_raw = pm.Normal("drug_raw", 0, 1, shape=(n_drugs, n_axes))
        class_effect = pm.Deterministic("class_effect", mu + tau * class_raw)
        drug_effect = pm.Deterministic(
            "drug_effect",
            class_effect[drug_cls] + sigma_drug * drug_raw * multi_mask[:, None])
        pm.Normal("obs", drug_effect, sigma=se, observed=y)
    return model, counts


def fit(y, se, drugs, classes, drug_cls, draws, tune, chains, seed):
    model, counts = build_model(y, se, drugs, classes, drug_cls)
    with model:
        idata = pm.sample(draws=draws, tune=tune, chains=chains, cores=1,
                          random_seed=seed, progressbar=False, target_accept=0.99)
    summ = az.summary(idata, var_names=["mu", "tau", "sigma_drug", "class_effect", "drug_effect"])
    r_hat_max = float(summ["r_hat"].max())
    ess_bulk_min = float(summ["ess_bulk"].min())
    divergences = int(idata.sample_stats["diverging"].sum())
    ok = bool(np.isfinite(r_hat_max) and np.isfinite(ess_bulk_min)
              and r_hat_max < 1.01 and ess_bulk_min > 400 and divergences == 0)
    return idata, counts, dict(r_hat_max=r_hat_max, ess_bulk_min=ess_bulk_min,
                               divergences=divergences, convergence_passed=ok)


def main():
    prof = read_axis_scores()
    drugs = sorted(prof)
    classes = sorted(set(PAYLOAD[d] for d in drugs))
    cls_idx = {c: i for i, c in enumerate(classes)}
    drug_cls = np.array([cls_idx[PAYLOAD[d]] for d in drugs], dtype=int)
    y = np.array([[prof[d][ax][0] for ax in AXES] for d in drugs], dtype=float)
    se = np.array([[prof[d][ax][1] for ax in AXES] for d in drugs], dtype=float)
    assert np.isfinite(y).all() and np.isfinite(se).all(), "Non-finite score or SE"

    idata, counts, diag = fit(y, se, drugs, classes, drug_cls,
                              draws=3000, tune=4000, chains=4, seed=SEED)
    if not diag["convergence_passed"]:
        raise RuntimeError(f"Hierarchical convergence failure: {diag}")
    ce = idata.posterior["class_effect"].values.reshape(-1, len(classes), len(AXES))
    sigma_drug = idata.posterior["sigma_drug"].values.reshape(-1, len(AXES))
    tau = idata.posterior["tau"].values.reshape(-1, len(AXES))
    de = idata.posterior["drug_effect"].values.reshape(-1, len(drugs), len(AXES))

    results = {}
    for ai, axis in enumerate(AXES):
        mm = ce[:, cls_idx["MMAE"], ai]
        topo = ce[:, cls_idx["topoI"], ai]
        results[axis] = {
            "posterior_mean": {c: float(ce[:, cls_idx[c], ai].mean()) for c in classes},
            "posterior_sd": {c: float(ce[:, cls_idx[c], ai].std()) for c in classes},
            "ci_2_5": {c: float(np.percentile(ce[:, cls_idx[c], ai], 2.5)) for c in classes},
            "ci_97_5": {c: float(np.percentile(ce[:, cls_idx[c], ai], 97.5)) for c in classes},
            "P_MMAE_gt_topoI": float(np.mean(mm > topo)),
            "tau_mean": float(tau[:, ai].mean()),
            "sigma_drug_mean": float(sigma_drug[:, ai].mean()),
            "sigma_drug_ci_2_5": float(np.percentile(sigma_drug[:, ai], 2.5)),
            "sigma_drug_ci_97_5": float(np.percentile(sigma_drug[:, ai], 97.5)),
            "r_hat_max": diag["r_hat_max"], "ess_bulk_min": diag["ess_bulk_min"],
            "divergences": diag["divergences"], "convergence_passed": True,
            "n_drugs_per_class": counts,
            "model": "meta-regression: y~N(theta,se^2), theta=mu[a]+U[class,a]+V[d,a]; se known from PT-level log-ROR SEs",
            "singleton_class_effect_rule": "DM1/DM4 mask V[d]; class effect equals single drug effect",
        }
        np.savez_compressed(
            os.path.join(RES, f"posterior_{axis}.npz"),
            post=ce[:, :, ai].astype(np.float32), classes=np.array(classes),
            drugs=np.array(drugs), drug_total_effect=de[:, :, ai].astype(np.float32),
            tau=tau[:, ai].astype(np.float32),
            sigma_drug=sigma_drug[:, ai].astype(np.float32),
            obs_sigma=np.array([np.mean(se[:, ai])]).astype(np.float32),
        )
        print(f"[{axis}] means={results[axis]['posterior_mean']} "
              f"tau={results[axis]['tau_mean']:.3f} sigma_drug={results[axis]['sigma_drug_mean']:.3f} "
              f"P={results[axis]['P_MMAE_gt_topoI']:.3f} "
              f"rhat={diag['r_hat_max']:.3f} div={diag['divergences']}", flush=True)

    output = {
        "classes": classes, "drugs": drugs, "axes": AXES,
        "class_effect_identification": {
            "multi_drug_classes": [c for c in classes if counts[c] > 1],
            "singleton_classes": [c for c in classes if counts[c] == 1],
            "rule": "within-class between-drug SD sigma_drug identified against known PT-derived observation SE; singleton classes mask V[d]",
        },
        "joint_model": True, "within_class_drug_random_effect": True,
        "observation_variance": "known, derived from per-PT log-ROR SEs (meta-analysis convention)",
        "r_hat_max": diag["r_hat_max"], "ess_bulk_min": diag["ess_bulk_min"],
        "divergences": diag["divergences"], "results": results,
    }
    with open(os.path.join(RES, "bayesian_hierarchical_results.json"), "w", encoding="utf-8") as f:
        json.dump(output, f, indent=2, ensure_ascii=False)
    print("[done]", flush=True)


if __name__ == "__main__":
    main()
