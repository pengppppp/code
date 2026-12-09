# -*- coding: utf-8 -*-
"""
Leakage-controlled bipartite drug--PT link prediction.

Experiments
-----------
1. Five-fold pair-disjoint evaluation: no (drug, PT) pair crosses folds.
2. Report-anchored five-fold evaluation: pairs are grouped by the smallest
   primaryid in which they were observed, so pairs first seen in the same
   report tend to share a fold. This approximates report-level independence
   without claiming it; a connected-component audit quantifies why exact
   report independence is infeasible in FAERS.
3. Leave-one-ADC-out cold-start: every edge of one ADC is removed from training,
   and that ADC is also excluded from training-negative sampling. The model must
   rank that ADC's observed PT edges against negatives drawn only from the same
   held-out ADC. Node attributes available at inference are used, so the held-out
   ADC is not represented by an identical zero-degree vector.
4. Degree-matched hard-negative evaluation with all observed positives excluded
   from both training and evaluation negatives.

The encoder is a three-layer GraphSAGE with mean aggregation, batch
normalisation and residual-free MLP edge decoding. AUC uses average ranks for
ties. No FAERS outcome-derived drug feature is used. Degree is deliberately
excluded from node inputs: it is a training-graph counting artefact and made the
encoder a near-duplicate of the degree-only baseline. Degree is retained only
for negative-sampling weights and as an independent baseline. The five-fold
experiments are random/anchored pair-disjoint evaluations, not temporal
extrapolation; the graph's event-quarter train/test fields are retained for
audit but are not used to claim temporal generalisation.
"""
import csv
import gzip
import hashlib
import json
import os
import random
import sys
import time
from collections import defaultdict
from itertools import combinations
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from scipy.stats import rankdata
from sklearn.decomposition import TruncatedSVD
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.metrics import average_precision_score, brier_score_loss, log_loss
from sklearn.preprocessing import StandardScaler

ROOT = "."
DATA = os.path.join(ROOT, "output", "18_graph")
RES = os.path.join(ROOT, "output", "23_gnn_fixed")
os.makedirs(RES, exist_ok=True)
SEED = 20261201
random.seed(SEED)
np.random.seed(SEED)
torch.manual_seed(SEED)
torch.set_num_threads(4)


def read_csv(path):
    with open(path, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


nodes = read_csv(os.path.join(DATA, "nodes.csv"))
edges = read_csv(os.path.join(DATA, "edges_full.csv"))
n2i = {r["name"]: int(r["node_id"]) for r in nodes}
n = len(nodes)
drug_ids = np.array([int(r["node_id"]) for r in nodes if r["type"] == "drug"], dtype=int)
pt_ids = np.array([int(r["node_id"]) for r in nodes if r["type"] == "pt"], dtype=int)
node_names = [r["name"] for r in nodes]
node_type = np.array([r["type"] for r in nodes])

all_pairs = {}
for r in edges:
    if r["dname"] in n2i and r["ptname"] in n2i:
        key = (n2i[r["dname"]], n2i[r["ptname"]])
        all_pairs[key] = all_pairs.get(key, 0.0) + float(r["n"] or 0)
pairs = [(u, v, w) for (u, v), w in all_pairs.items() if w >= 3]
all_observed_pairs = set()
with open(os.path.join(DATA, "edges_all_observed.csv"), encoding="utf-8-sig", newline="") as f:
    for r in csv.DictReader(f):
        if r["dname"] in n2i and r["ptname"] in n2i and float(r["n"] or 0) >= 1:
            all_observed_pairs.add((n2i[r["dname"]], n2i[r["ptname"]]))
if not set((u, v) for u, v, _w in pairs).issubset(all_observed_pairs):
    raise RuntimeError("Thresholded edges are not a subset of edges_all_observed.csv")
print(f"[data] nodes={n} unique pairs(a>=3)={len(pairs)} "
      f"all-observed exclusion pairs(a>=1)={len(all_observed_pairs)}", flush=True)

ADC_NAMES = {
    "EV": "ENFORTUMAB VEDOTIN",
    "TV": "TISOTUMAB VEDOTIN",
    "BV": "BRENTUXIMAB VEDOTIN",
    "SG": "SACITUZUMAB GOVITECAN",
    "TDM1": "TRASTUZUMAB EMTANSINE",
    "TDXD": "TRASTUZUMAB DERUXTECAN",
    "DATODXD": "DATOPOTAMAB DERUXTECAN",
    "MIRV": "MIRVETUXIMAB SORAVTANSINE",
}
adc_nodes = {k: n2i[v] for k, v in ADC_NAMES.items() if v in n2i}

# ---------------- Static node attributes ----------------
# Character n-gram SVD gives every node a name-derived representation. It is
# unsupervised and uses names only, which are available for a cold-start node.
print("[features] building name n-gram SVD", flush=True)
vectorizer = TfidfVectorizer(
    analyzer="char_wb", ngram_range=(3, 5), min_df=2, max_features=30000,
    sublinear_tf=True, lowercase=True,
)
name_tfidf = vectorizer.fit_transform(node_names)
svd = TruncatedSVD(n_components=64, n_iter=5, random_state=SEED)
name_svd = svd.fit_transform(name_tfidf)
name_svd = StandardScaler().fit_transform(name_svd)

type_oh = np.column_stack([(node_type == "drug").astype(float),
                           (node_type == "pt").astype(float)])

# Curated ADC pharmacology from the verified exposure table. These attributes
# are available before observing the held-out ADC's FAERS edges.
pharm_path = os.path.join(ROOT, "output", "20_pharmacology", "exposure_model_v2_results.json")
with open(pharm_path, encoding="utf-8") as f:
    pharm_json = json.load(f)
pharm_table = {r["drug"]: r for r in pharm_json["drug_table"]}
payload_levels = ["MMAE", "SN-38", "DM1", "DXd", "DM4"]
target_map = {
    "EV": "NECTIN4", "TV": "F3", "BV": "TNFRSF8", "SG": "TACSTD2",
    "TDM1": "ERBB2", "TDXD": "ERBB2", "DATODXD": "TROP2", "MIRV": "FOLR1",
}
membrane = {"EV": 1, "TV": 1, "BV": 1, "SG": 1, "TDM1": 0,
            "TDXD": 1, "DATODXD": 1, "MIRV": 1}
pharm_cols = ["is_adc", "DAR", "logP", "logIC50", "logIC50_missing", "MW",
              "cleavable", "membrane_permeable", "target_RTK"]
pharm_cols += [f"payload_{p}" for p in payload_levels]
pharm = np.zeros((n, len(pharm_cols)), dtype=float)
for key, node_id in adc_nodes.items():
    r = pharm_table[key]
    vals = [
        1.0, float(r.get("DAR", np.nan)), float(r.get("logP", np.nan)),
        float(r.get("logIC50", np.nan)),
        float(not np.isfinite(r.get("logIC50", np.nan))),
        float(r.get("MW", np.nan)), float(r.get("cleavable", 0)),
        float(membrane[key]), float(target_map[key] in {"ERBB2", "MET"}),
    ]
    vals += [float(r.get("payload") == p) for p in payload_levels]
    pharm[node_id] = vals
# Median impute continuous pharmacology fields; indicators preserve missingness.
for j in [1, 2, 3, 5]:
    finite = np.isfinite(pharm[:, j])
    pharm[~finite, j] = np.median(pharm[finite, j]) if finite.any() else 0.0

# Pre-specified renal phenotype dictionary; PT attributes are available at
# inference and do not use drug-specific outcome statistics.
axis_map = {
    "prerenal": {"dehydration", "hypovolaemia"},
    "tubular": {"tubulointerstitial nephritis", "fanconi syndrome", "nephropathy toxic",
                "renal tubular necrosis", "hypophosphataemia", "hypokalaemia",
                "blood bicarbonate decreased"},
    "metabolic": {"hyperglycaemia", "diabetic ketoacidosis"},
    "undifferentiated": {"acute kidney injury", "renal impairment", "renal failure",
                         "blood creatinine increased"},
}
axis_names = list(axis_map)
pt_axis = np.zeros((n, len(axis_names)), dtype=float)
for j, ax in enumerate(axis_names):
    for node_id, name in enumerate(node_names):
        if node_type[node_id] == "pt" and name in axis_map[ax]:
            pt_axis[node_id, j] = 1.0

base_static = np.column_stack([name_svd, type_oh, pharm, pt_axis]).astype(np.float32)
feature_names = ([f"name_svd_{i}" for i in range(name_svd.shape[1])] +
                 ["type_drug", "type_pt"] + pharm_cols +
                 [f"axis_{a}" for a in axis_names])
feature_audit = {
    "name_svd_components": int(name_svd.shape[1]),
    "name_svd_explained_variance_ratio": float(svd.explained_variance_ratio_.sum()),
    "static_feature_dimension": int(base_static.shape[1]),
    "feature_names": feature_names,
    "outcome_derived_drug_features_used": False,
    "degree_derived_features_used": False,
    "degree_feature_removal_rationale": "Training-edge degree is a counting artefact; retained only for negative sampling and as an independent baseline.",
    "cold_start_attributes": "node name n-gram SVD, node type, curated ADC pharmacology, PT renal-axis dictionary",
}
with open(os.path.join(RES, "gnn_feature_audit.json"), "w", encoding="utf-8") as f:
    json.dump(feature_audit, f, indent=2, ensure_ascii=False)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write_split_leakage_audit(folds):
    """Audit the actual pair split and report overlap from saved graph inputs."""
    all_pair_set = {(int(u), int(v)) for u, v, _w in pairs}
    test_pair_sets = []
    for te_idx in folds:
        test_pair_sets.append({(int(pairs[i][0]), int(pairs[i][1])) for i in te_idx})
    pair_union = set().union(*test_pair_sets)
    if pair_union != all_pair_set:
        raise RuntimeError("Fold test pairs do not union to the actual thresholded edge set")
    for i, j in combinations(range(len(test_pair_sets)), 2):
        if test_pair_sets[i] & test_pair_sets[j]:
            raise RuntimeError(f"Pair leakage between folds {i + 1} and {j + 1}")

    pair_name_to_fold = {}
    for fold, test_set in enumerate(test_pair_sets, start=1):
        for u, v in test_set:
            pair_name_to_fold[(node_names[u], node_names[v])] = fold
    fold_reports = [set() for _ in test_pair_sets]
    report_path = os.path.join(DATA, "report_pairs_primaryid.csv.gz")
    n_report_rows = 0
    n_thresholded_report_rows = 0
    for chunk in pd.read_csv(report_path, usecols=["primaryid", "dname", "ptname"],
                             dtype=str, chunksize=500000):
        n_report_rows += len(chunk)
        for pid, dname, ptname in zip(chunk["primaryid"], chunk["dname"], chunk["ptname"]):
            fold = pair_name_to_fold.get((dname, ptname))
            if fold is not None:
                fold_reports[fold - 1].add(str(pid))
                n_thresholded_report_rows += 1

    lines = [
        "GNN split leakage audit (generated from actual graph inputs)",
        f"seed={SEED}",
        "evaluation_scope=random five-fold pair-disjoint; not temporal extrapolation",
        f"n_thresholded_pairs={len(all_pair_set)}",
        f"n_all_observed_exclusion_pairs={len(all_observed_pairs)}",
        f"n_report_pair_rows={n_report_rows}",
        f"n_thresholded_report_pair_rows={n_thresholded_report_rows}",
        "",
        "Per-fold pair and report overlap/union counts:",
    ]
    for fold, test_set in enumerate(test_pair_sets, start=1):
        train_set = all_pair_set - test_set
        pair_overlap = len(train_set & test_set)
        pair_union_count = len(train_set | test_set)
        test_reports = fold_reports[fold - 1]
        train_reports = set().union(*(fold_reports[j] for j in range(len(fold_reports))
                                      if j != fold - 1))
        report_overlap = len(train_reports & test_reports)
        report_union_count = len(train_reports | test_reports)
        lines.append(
            f"fold={fold} pair_train={len(train_set)} pair_test={len(test_set)} "
            f"pair_overlap={pair_overlap} pair_union={pair_union_count} "
            f"report_train={len(train_reports)} report_test={len(test_reports)} "
            f"report_overlap={report_overlap} report_union={report_union_count}"
        )
    lines.extend(["", "Pairwise report overlap/union counts across test folds:"])
    for i, j in combinations(range(len(fold_reports)), 2):
        lines.append(f"fold_{i + 1}_vs_fold_{j + 1}: overlap={len(fold_reports[i] & fold_reports[j])} "
                     f"union={len(fold_reports[i] | fold_reports[j])}")
    unique_reports = set().union(*fold_reports)
    multi_fold_reports = sum(1 for pid in unique_reports
                             if sum(pid in s for s in fold_reports) > 1)
    lines.extend([
        "",
        f"n_unique_reports_with_thresholded_pairs={len(unique_reports)}",
        f"n_reports_appearing_in_multiple_test_folds={multi_fold_reports}",
        "pair_disjoint=True",
        "report_independence_guaranteed=False",
        "note=Exact pair-disjoint prevents the same drug-PT pair crossing folds, but different pairs from the same primaryid may cross folds.",
        "",
        "Input SHA-256 hashes:",
    ])
    for path in [os.path.join(DATA, "nodes.csv"),
                 os.path.join(DATA, "edges_full.csv"),
                 os.path.join(DATA, "edges_all_observed.csv"),
                 report_path, os.path.abspath(__file__)]:
        lines.append(f"{sha256_file(path)}  {path}")
    with open(os.path.join(RES, "split_leakage_audit.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"[audit] pair overlap=0; reports in multiple test folds={multi_fold_reports}; "
          f"wrote split_leakage_audit.txt", flush=True)


def load_report_anchors():
    """Assign each thresholded pair the lexicographically smallest primaryid
    among reports containing it. Anchors are a grouping key for a report-aware
    pair split; they do NOT guarantee full report-level independence.
    """
    want = {(r["dname"], r["ptname"]) for r in edges
            if r["dname"] in n2i and r["ptname"] in n2i
            and float(r["n"] or 0) >= 3}
    anchor = {}
    report_path = os.path.join(DATA, "report_pairs_primaryid.csv.gz")
    n_rows = 0
    with gzip.open(report_path, "rt", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            key = (r["dname"], r["ptname"])
            if key not in want:
                continue
            n_rows += 1
            pid = r["primaryid"]
            cur = anchor.get(key)
            if cur is None or pid < cur:
                anchor[key] = pid
    if len(anchor) != len(want):
        raise RuntimeError(f"Anchors for {len(want) - len(anchor)} pairs not found")
    print(f"[anchor] report rows={n_rows} pairs anchored={len(anchor)}", flush=True)
    return anchor


def build_graph(edge_pairs):
    adj = defaultdict(list)
    for u, v, _w in edge_pairs:
        adj[int(u)].append(int(v))
        adj[int(v)].append(int(u))
    return adj


def make_features(adj):
    deg = np.zeros(n, dtype=np.float32)
    for u, vs in adj.items():
        deg[u] = len(vs)
    # Degree-derived node inputs are intentionally removed. Degree is a
    # training-graph counting artefact and made the encoder a near-duplicate of
    # the degree-only baseline (pre-fix AUC 0.798 vs 0.779). It remains available
    # for negative-sampling weights and as an independent baseline only.
    return torch.tensor(base_static, dtype=torch.float32), deg


def to_edge_index(adj):
    src = [u for u, vs in adj.items() for v in vs]
    dst = [v for u, vs in adj.items() for v in vs]
    if not src:
        return torch.empty((2, 0), dtype=torch.long)
    return torch.tensor([src, dst], dtype=torch.long)


def sample_neg(pos_pairs, count, all_pos_set, deg, drug_pool, pt_pool, rng):
    drug_pool = np.asarray(drug_pool, dtype=int)
    pt_pool = np.asarray(pt_pool, dtype=int)
    pw_d = deg[drug_pool].astype(float) + 1.0
    pw_p = deg[pt_pool].astype(float) + 1.0
    pw_d /= pw_d.sum()
    pw_p /= pw_p.sum()
    out = []
    seen = set()
    max_tries = max(1000, 20 * count)
    tries = 0
    while len(out) < count and tries < max_tries:
        batch = min(max_tries - tries, max(1000, 5 * (count - len(out))))
        us = rng.choice(drug_pool, size=batch, p=pw_d)
        vs = rng.choice(pt_pool, size=batch, p=pw_p)
        for u, v in zip(us, vs):
            key = (int(u), int(v))
            if key in all_pos_set or key in seen:
                continue
            seen.add(key)
            out.append(key)
            if len(out) == count:
                break
        tries += batch
    if len(out) != count:
        raise RuntimeError(f"Could only sample {len(out)}/{count} unique negatives")
    return out


def hard_neg(pos_pairs, count, all_pos_set, deg, rng):
    # Same connected component is not imposed here; degree-bin matching is the
    # pre-specified hard-negative rule. All observed positive pairs are excluded.
    drug_bins = defaultdict(list)
    pt_bins = defaultdict(list)
    for u in drug_ids:
        drug_bins[int(np.floor(np.log2(deg[u] + 1)))].append(int(u))
    for v in pt_ids:
        pt_bins[int(np.floor(np.log2(deg[v] + 1)))].append(int(v))
    out = []
    seen = set()
    max_tries = max(10000, 100 * count)
    tries = 0
    while len(out) < count and tries < max_tries:
        u0, v0 = pos_pairs[rng.integers(len(pos_pairs))][:2]
        ku = int(np.floor(np.log2(deg[u0] + 1)))
        kv = int(np.floor(np.log2(deg[v0] + 1)))
        dk = [k for k in drug_bins if abs(k - ku) <= 1]
        pk = [k for k in pt_bins if abs(k - kv) <= 1]
        if not dk or not pk:
            tries += 1
            continue
        u = int(rng.choice(drug_bins[rng.choice(dk)]))
        v = int(rng.choice(pt_bins[rng.choice(pk)]))
        key = (u, v)
        if key in all_pos_set or key in seen:
            tries += 1
            continue
        seen.add(key)
        out.append(key)
        tries += 1
    if len(out) != count:
        raise RuntimeError(f"Could only sample {len(out)}/{count} hard negatives")
    return out


def auc(y, s):
    y = np.asarray(y, dtype=int)
    s = np.asarray(s, dtype=float)
    r = rankdata(s, method="average")
    n1 = y.sum()
    n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return float("nan")
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


class GraphSAGE(nn.Module):
    def __init__(self, in_dim, hidden=128, out_dim=64):
        super().__init__()
        self.layers = nn.ModuleList([
            nn.Linear(in_dim * 2, hidden),
            nn.Linear(hidden * 2, hidden),
            nn.Linear(hidden * 2, out_dim),
        ])
        self.bns = nn.ModuleList([nn.BatchNorm1d(hidden), nn.BatchNorm1d(hidden)])
        self.drop = nn.Dropout(0.2)

    @staticmethod
    def mean_agg(x, ei):
        src, dst = ei[0], ei[1]
        out = torch.zeros_like(x)
        cnt = torch.zeros((x.size(0), 1), dtype=x.dtype)
        out.index_add_(0, dst, x[src])
        cnt.index_add_(0, dst, torch.ones((len(dst), 1), dtype=x.dtype))
        return out / cnt.clamp(min=1.0)

    def forward(self, x, ei):
        h = x
        for i, lin in enumerate(self.layers):
            h = lin(torch.cat([h, self.mean_agg(h, ei)], dim=1))
            if i < len(self.bns):
                h = self.drop(F.relu(self.bns[i](h)))
        return h


class EdgeDecoder(nn.Module):
    def __init__(self, dim=64):
        super().__init__()
        self.m = nn.Sequential(
            nn.Linear(dim * 3, 128), nn.ReLU(), nn.Dropout(0.2),
            nn.Linear(128, 1),
        )

    def forward(self, a, b):
        return self.m(torch.cat([a * b, torch.abs(a - b), a + b], dim=1)).squeeze(-1)


def train_model(train_pairs, seed=SEED, epochs=30, negative_mode="degree",
                train_drug_pool=None, all_observed_pos=None):
    rng = np.random.default_rng(seed)
    adj = build_graph(train_pairs)
    X, deg = make_features(adj)
    EI = to_edge_index(adj)
    train_pos = [(int(u), int(v)) for u, v, _w in train_pairs]
    # Negative sampling must exclude every observed positive in the full graph,
    # not only training positives; otherwise held-out positives become training
    # negatives and the evaluation is leaked.
    all_pos = set(train_pos) if all_observed_pos is None else set(all_observed_pos)
    if train_drug_pool is None:
        train_drug_pool = drug_ids
    if negative_mode == "hard":
        neg = hard_neg(train_pos, len(train_pos), all_pos, deg, rng)
    else:
        neg = sample_neg(train_pos, len(train_pos), all_pos, deg,
                         train_drug_pool, pt_ids, rng)
    samples = [(u, v, 1) for u, v in train_pos] + [(u, v, 0) for u, v in neg]
    ua = torch.tensor([s[0] for s in samples], dtype=torch.long)
    va = torch.tensor([s[1] for s in samples], dtype=torch.long)
    ya = torch.tensor([s[2] for s in samples], dtype=torch.float32)

    torch.manual_seed(seed)
    enc = GraphSAGE(X.shape[1])
    pred = EdgeDecoder(64)
    opt = torch.optim.AdamW(list(enc.parameters()) + list(pred.parameters()),
                            lr=1e-3, weight_decay=1e-4)
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
    enc.train()
    for ep in range(epochs):
        opt.zero_grad()
        emb = enc(X, EI)
        perm = torch.randperm(len(samples))[:50000]
        logits = pred(emb[ua[perm]], emb[va[perm]])
        loss = F.binary_cross_entropy_with_logits(logits, ya[perm])
        loss.backward()
        nn.utils.clip_grad_norm_(list(enc.parameters()) + list(pred.parameters()), 5.0)
        opt.step()
        scheduler.step()
        if (ep + 1) % 10 == 0 or ep == 0:
            print(f"  epoch {ep+1}/{epochs} loss={loss.item():.4f}", flush=True)
    enc.eval()
    with torch.no_grad():
        emb = enc(X, EI)
    return emb, pred, deg, rng


def evaluate(emb, pred, deg, rng, eval_pos, all_pos_set, negative_mode="degree",
             eval_drug_pool=None):
    eval_pairs = [(int(u), int(v)) for u, v, _w in eval_pos]
    if negative_mode == "hard":
        eval_neg = hard_neg(eval_pairs, len(eval_pairs), all_pos_set, deg, rng)
    elif eval_drug_pool is not None:
        eval_neg = sample_neg(eval_pairs, len(eval_pairs), all_pos_set, deg,
                              eval_drug_pool, pt_ids, rng)
    else:
        eval_neg = sample_neg(eval_pairs, len(eval_pairs), all_pos_set, deg,
                              drug_ids, pt_ids, rng)
    ep = eval_pairs + eval_neg
    ey = np.array([1] * len(eval_pairs) + [0] * len(eval_neg), dtype=int)
    pred.eval()
    with torch.no_grad():
        logits = pred(emb[[p[0] for p in ep]], emb[[p[1] for p in ep]])
        scores = torch.sigmoid(logits).cpu().numpy()
        pred.eval()
        logits_repeat = pred(emb[[p[0] for p in ep]], emb[[p[1] for p in ep]])
        scores_repeat = torch.sigmoid(logits_repeat).cpu().numpy()
    determinism_max_abs_diff = float(np.max(np.abs(scores - scores_repeat)))
    if not np.allclose(scores, scores_repeat, rtol=0.0, atol=1e-7):
        raise RuntimeError("Repeat evaluation is not deterministic")
    degree_scores = np.array([np.log1p(deg[u]) * np.log1p(deg[v]) for u, v in ep])
    degree_auc = auc(ey, degree_scores) if len(np.unique(degree_scores)) > 1 else 0.5
    return {
        "auc": auc(ey, scores),
        "average_precision": float(average_precision_score(ey, scores)),
        "brier": float(brier_score_loss(ey, scores)),
        "log_loss": float(log_loss(ey, scores)),
        "degree_auc": float(degree_auc),
        "repeat_evaluation_deterministic": True,
        "determinism_max_abs_diff": determinism_max_abs_diff,
        "n_positive": int(len(eval_pairs)),
        "n_negative": int(len(eval_neg)),
    }, ey, scores


# ---------------- Experiment 1: five-fold pair-disjoint ----------------
print("[experiment] five-fold pair-disjoint", flush=True)
rng = np.random.default_rng(SEED)
order = rng.permutation(len(pairs))
folds = np.array_split(order, 5)
write_split_leakage_audit(folds)
fold_rows = []
oof_y, oof_s, oof_degree = [], [], []
for fold, te_idx in enumerate(folds, start=1):
    te_set = set(int(i) for i in te_idx)
    train_pairs = [p for i, p in enumerate(pairs) if i not in te_set]
    test_pairs = [p for i, p in enumerate(pairs) if i in te_set]
    all_pos = set(all_observed_pairs)
    print(f"[pair-disjoint] fold={fold} train={len(train_pairs)} test={len(test_pairs)}", flush=True)
    emb, pred, deg, eval_rng = train_model(train_pairs, seed=SEED + fold, epochs=30,
                                           negative_mode="degree",
                                           all_observed_pos=all_pos)
    met, y, s = evaluate(emb, pred, deg, eval_rng, test_pairs, all_pos,
                         negative_mode="degree")
    met["fold"] = fold
    fold_rows.append(met)
    oof_y.extend(y.tolist()); oof_s.extend(s.tolist())
    # Degree OOF score is recomputed from the same evaluation pairs.
    # evaluate() returns only AUC, so the fold value is the auditable baseline.
    oof_degree.append(met["degree_auc"])
    print(f"[pair-disjoint] fold={fold} AUC={met['auc']:.4f} degree={met['degree_auc']:.4f}", flush=True)

fold_df = pd.DataFrame(fold_rows)
fold_df.to_csv(os.path.join(RES, "gnn_pairdisjoint_folds.csv"), index=False)
metric_cols = ["auc", "average_precision", "brier", "log_loss", "degree_auc"]
pair_result = {
    "primary_summary": "fold-level macro mean/SD; pooled OOF retained as secondary",
    "fold_macro_mean": {m: float(fold_df[m].mean()) for m in metric_cols},
    "fold_macro_sd": {m: float(fold_df[m].std(ddof=0)) for m in metric_cols},
    "gnn_auc_oof": auc(oof_y, oof_s),
    "gnn_auc_fold_mean": float(fold_df["auc"].mean()),
    "gnn_auc_fold_sd": float(fold_df["auc"].std(ddof=0)),
    "degree_auc_fold_mean": float(fold_df["degree_auc"].mean()),
    "degree_auc_fold_sd": float(fold_df["degree_auc"].std(ddof=0)),
    "average_precision_oof": float(average_precision_score(oof_y, oof_s)),
    "brier_oof": float(brier_score_loss(oof_y, oof_s)),
    "log_loss_oof": float(log_loss(oof_y, oof_s)),
    "repeat_evaluation_deterministic": bool(fold_df["repeat_evaluation_deterministic"].all()),
    "determinism_max_abs_diff": float(fold_df["determinism_max_abs_diff"].max()),
    "evaluation_scope": "random five-fold pair-disjoint; not temporal extrapolation",
    "n_folds": 5,
    "n_test_pairs": int(len(oof_y) // 2),
}

# ---------------- Experiment 2: report-anchored five-fold ----------------
print("[experiment] report-anchored five-fold", flush=True)
from sklearn.model_selection import GroupKFold

anchor = load_report_anchors()
anchor_by_pair = np.array([anchor.get((node_names[u], node_names[v]), "missing")
                           for u, v, _w in pairs])
if np.any(anchor_by_pair == "missing"):
    raise RuntimeError("Some thresholded pairs lack a report anchor")
gkf = GroupKFold(n_splits=5)
report_folds = list(gkf.split(np.arange(len(pairs)), groups=anchor_by_pair))
anchor_rows = []
anchor_oof_y, anchor_oof_s = [], []
for fold, (tr_idx, te_idx) in enumerate(report_folds, start=1):
    train_pairs = [pairs[i] for i in tr_idx]
    test_pairs = [pairs[i] for i in te_idx]
    all_pos = set(all_observed_pairs)
    print(f"[anchor] fold={fold} train={len(train_pairs)} test={len(test_pairs)} "
          f"anchor_groups_test={len(set(anchor_by_pair[te_idx]))}", flush=True)
    emb, pred, deg, eval_rng = train_model(train_pairs, seed=SEED + 200 + fold,
                                           epochs=30, negative_mode="degree",
                                           all_observed_pos=all_pos)
    met, y, s = evaluate(emb, pred, deg, eval_rng, test_pairs, all_pos,
                         negative_mode="degree")
    met["fold"] = fold
    met["n_anchor_groups"] = int(len(set(anchor_by_pair[te_idx])))
    anchor_rows.append(met)
    anchor_oof_y.extend(y.tolist()); anchor_oof_s.extend(s.tolist())
    print(f"[anchor] fold={fold} AUC={met['auc']:.4f} degree={met['degree_auc']:.4f}", flush=True)

anchor_df = pd.DataFrame(anchor_rows)
anchor_df.to_csv(os.path.join(RES, "gnn_reportanchored_folds.csv"), index=False)
anchor_result = {
    "primary_summary": "fold-level macro mean/SD",
    "grouping": "pairs grouped by lexicographically smallest primaryid observed",
    "report_independence_guaranteed": False,
    "approximate_report_aware": True,
    "fold_macro_mean": {m: float(anchor_df[m].mean()) for m in metric_cols},
    "fold_macro_sd": {m: float(anchor_df[m].std(ddof=0)) for m in metric_cols},
    "gnn_auc_fold_mean": float(anchor_df["auc"].mean()),
    "gnn_auc_fold_sd": float(anchor_df["auc"].std(ddof=0)),
    "degree_auc_fold_mean": float(anchor_df["degree_auc"].mean()),
    "gnn_auc_oof": auc(anchor_oof_y, anchor_oof_s),
    "n_folds": 5,
    "n_anchor_groups": int(len(set(anchor_by_pair))),
    "n_test_pairs": int(len(anchor_oof_y) // 2),
}

# ---------------- Experiment 3: leave-one-ADC-out cold-start ----------------
print("[experiment] leave-one-ADC-out cold-start", flush=True)
cold_rows = []
all_pos = set(all_observed_pairs)
for j, (key, held_node) in enumerate(sorted(adc_nodes.items()), start=1):
    train_pairs = [p for p in pairs if p[0] != held_node]
    test_pairs = [p for p in pairs if p[0] == held_node]
    if not test_pairs:
        continue
    print(f"[cold-start] {key} train={len(train_pairs)} test={len(test_pairs)}", flush=True)
    train_drug_pool = drug_ids[drug_ids != held_node]
    emb, pred, deg, eval_rng = train_model(train_pairs, seed=SEED + 100 + j,
                                           epochs=25, negative_mode="degree",
                                           train_drug_pool=train_drug_pool,
                                           all_observed_pos=all_pos)
    met, _y, _s = evaluate(emb, pred, deg, eval_rng, test_pairs, all_pos,
                           negative_mode="adc_restricted", eval_drug_pool=[held_node])
    met["drug_key"] = key
    met["held_out_node"] = int(held_node)
    cold_rows.append(met)
    print(f"[cold-start] {key} AUC={met['auc']:.4f} degree={met['degree_auc']:.4f}", flush=True)

cold_df = pd.DataFrame(cold_rows)
cold_df.to_csv(os.path.join(RES, "gnn_coldstart_by_adc.csv"), index=False)
cold_result = {
    "gnn_auc_mean": float(cold_df["auc"].mean()),
    "gnn_auc_sd": float(cold_df["auc"].std(ddof=0)),
    "gnn_auc_median": float(cold_df["auc"].median()),
    "degree_auc_mean": float(cold_df["degree_auc"].mean()),
    "n_adcs": int(len(cold_df)),
    "n_test_pairs": int(cold_df["n_positive"].sum()),
    "negative_pool": "held-out ADC x PT nodes; all observed positives excluded",
    "training_negative_pool_excludes_held_out_adc": True,
    "degree_baseline_note": "0.5 when the held-out ADC has zero training degree",
}

# ---------------- Experiment 4: degree-matched hard negatives ----------------
print("[experiment] degree-matched hard negatives", flush=True)
te_idx = folds[0]
te_set = set(int(i) for i in te_idx)
train_pairs = [p for i, p in enumerate(pairs) if i not in te_set]
test_pairs = [p for i, p in enumerate(pairs) if i in te_set]
emb, pred, deg, eval_rng = train_model(train_pairs, seed=SEED + 999, epochs=30,
                                       negative_mode="hard", all_observed_pos=all_pos)
hard_met, _y, _s = evaluate(emb, pred, deg, eval_rng, test_pairs, all_pos,
                            negative_mode="hard")
print(f"[hard-negative] AUC={hard_met['auc']:.4f} degree={hard_met['degree_auc']:.4f}", flush=True)

feas_path = os.path.join(RES, "report_grouping_feasibility.json")
with open(feas_path, encoding="utf-8") as f:
    feasibility = json.load(f)

results = {
    "method": "three-layer GraphSAGE + MLP edge decoder; tie-aware AUC",
    "pair_disjoint": pair_result,
    "report_anchored_pair_disjoint": anchor_result,
    "adc_leave_one_out_cold_start": cold_result,
    "hard_negative_clean": hard_met,
    "n_unique_pairs": int(len(pairs)),
    "n_all_observed_pairs_excluded_from_negatives": int(len(all_observed_pairs)),
    "n_nodes": int(n),
    "n_drugs": int(len(drug_ids)),
    "n_pts": int(len(pt_ids)),
    "negative_sampling_excludes_all_observed_positives": True,
    "exact_pair_disjoint": True,
    "degree_derived_node_features_used": False,
    "report_independence_guaranteed": False,
    "report_grouping_feasibility": feasibility,
    "evaluation_scope": "random pair-disjoint, report-anchored pair-disjoint and leave-one-ADC-out; not temporal extrapolation",
    "split_leakage_audit": "split_leakage_audit.txt",
    "seed": SEED,
}
with open(os.path.join(RES, "gnn_fixed_results.json"), "w", encoding="utf-8") as f:
    json.dump(results, f, indent=2, ensure_ascii=False)
print(json.dumps(results, indent=2, ensure_ascii=False), flush=True)
print("[done]", flush=True)
