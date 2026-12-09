# -*- coding: utf-8 -*-
"""
贝叶斯模型平均 BMA (BIC 近似权重)
候选模型(预测三轴分数):
  M1: exposure (cleavable+permeable 二值)
  M2: payload molecular target (TUBB/TOP1)
  M3: exposure + target
  M4: DAR
  M5: null (仅截距)

本脚本只报告 BIC 近似模型权重与变量包含概率; 不生成或声称加权预测。
"""
import csv
import json
import os
import sys
import numpy as np
from scipy.special import logsumexp

ROOT = "."
RES = os.path.join(ROOT, "output", "28_bma")
os.makedirs(RES, exist_ok=True)


def bic_logbf(X, y):
    """OLS BIC approximation; k includes regression coefficients and variance."""
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    rss = float(((y - X @ beta) ** 2).sum())
    n = len(y)
    k = X.shape[1] + 1  # regression coefficients + residual variance
    bic = n * np.log(rss / n) + k * np.log(n)
    return -0.5 * bic, bic, beta, rss, k


def approximate_weights(log_scores, null_prior_odds=1.0):
    """Normalize BIC scores with null prior odds against each non-null model."""
    names = list(log_scores)
    log_prior = np.array([np.log(null_prior_odds) if n == "M5_null" else 0.0
                          for n in names], dtype=float)
    log_weight = np.array([log_scores[n] for n in names], dtype=float) + log_prior
    return np.exp(log_weight - logsumexp(log_weight))


def main():
    ax = {}
    with open(os.path.join(ROOT, "output", "05_variance", "axis_scores.csv"),
              encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            ax.setdefault(r["drug_key"], {})[r["axis"]] = float(r["score"])
    EXP = {"EV": (1, 1, 4), "TV": (1, 1, 4), "BV": (1, 1, 4), "SG": (1, 1, 7.6),
           "TDM1": (0, 0, 4), "TDXD": (1, 1, 8), "DATODXD": (1, 1, 4), "MIRV": (1, 1, 3.4)}
    TARGET = {"EV": "TUBB", "TV": "TUBB", "BV": "TUBB", "SG": "TOP1", "TDM1": "TUBB",
              "TDXD": "TOP1", "DATODXD": "TOP1", "MIRV": "TUBB"}
    drugs = sorted(ax)
    n = len(drugs)
    y = np.array([np.mean([ax[d][a] for a in ["prerenal", "tubular", "metabolic"]])
                  for d in drugs])
    exposure = np.array([EXP[d][0] for d in drugs], float)
    target = np.array([1 if TARGET[d] == "TOP1" else 0 for d in drugs], float)
    dar = np.array([EXP[d][2] for d in drugs], float)

    models = {
        "M1_exposure": np.column_stack([np.ones(n), exposure]),
        "M2_target": np.column_stack([np.ones(n), target]),
        "M3_exposure_target": np.column_stack([np.ones(n), exposure, target]),
        "M4_DAR": np.column_stack([np.ones(n), dar]),
        "M5_null": np.ones((n, 1)),
    }

    results = {}
    outcomes = [("renal_mean", y)] + [
        (a, np.array([ax[d][a] for d in drugs]))
        for a in ["prerenal", "tubular", "metabolic"]
    ]
    for axis_name, yy in outcomes:
        log_scores, bics, ks = {}, {}, {}
        for name, X in models.items():
            lb, bic, _beta, _rss, k = bic_logbf(X, yy)
            log_scores[name] = lb
            bics[name] = bic
            ks[name] = k
        post = approximate_weights(log_scores, null_prior_odds=1.0)
        incl = {
            "exposure": sum(post[i] for i, m in enumerate(models) if "exposure" in m),
            "target": sum(post[i] for i, m in enumerate(models) if "target" in m),
            "DAR": sum(post[i] for i, m in enumerate(models) if "DAR" in m),
        }
        sensitivity = {}
        for odds in [0.5, 1.0, 2.0]:
            w = approximate_weights(log_scores, null_prior_odds=odds)
            sensitivity[str(odds)] = {
                "null_prior_odds": odds,
                "bic_approximate_weight": {m: float(w[i]) for i, m in enumerate(models)},
                "bic_approximate_inclusion_probability": {
                    "exposure": float(sum(w[i] for i, m in enumerate(models) if "exposure" in m)),
                    "target": float(sum(w[i] for i, m in enumerate(models) if "target" in m)),
                    "DAR": float(sum(w[i] for i, m in enumerate(models) if "DAR" in m)),
                },
                "best_model": list(models.keys())[int(np.argmax(w))],
            }
        results[axis_name] = {
            "bic_approximate_weight": {m: float(post[i]) for i, m in enumerate(models)},
            "bic": {m: float(bics[m]) for m in models},
            "n_parameters_including_variance": {m: int(ks[m]) for m in models},
            "bic_approximate_inclusion_probability": {k: float(v) for k, v in incl.items()},
            "null_prior_odds": 1.0,
            "null_prior_odds_sensitivity": sensitivity,
            "best_model": list(models.keys())[int(np.argmax(post))],
        }
        print(f"[{axis_name}] best={results[axis_name]['best_model']} "
              f"weight={max(post):.3f} | inclusion exp={incl['exposure']:.3f} "
              f"tgt={incl['target']:.3f} DAR={incl['DAR']:.3f}", flush=True)

    output = {
        "method": "BIC-approximate Bayesian model weights; no weighted predictions computed",
        "n_drugs": n,
        "variance_parameter_counted_in_k": True,
        "weighted_predictions_implemented": False,
        "results": results,
    }
    with open(os.path.join(RES, "bma_results.json"), "w", encoding="utf-8") as f:
        json.dump(output, f, indent=2, ensure_ascii=False)
    print("[done]", flush=True)


if __name__ == "__main__":
    main()
