from __future__ import annotations

import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon
from sklearn.cluster import KMeans
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler


MODULE_ROOT = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get("ITGA11_SPATIAL_SCORE_ROOT", os.path.join(MODULE_ROOT, "inputs", "spot_scores"))
OUT = os.environ.get("ITGA11_SPATIAL_OUTPUT_ROOT", os.path.join(MODULE_ROOT, "outputs", "domains_entropy"))
os.makedirs(OUT, exist_ok=True)

samples = [
    "PA01", "PA02", "PA04-1", "PA04-2", "PA05-1", "PA05-2", "PA06", "PA08",
    "PA11-1", "PA11-2", "PA12", "PA21", "PA22", "PA24", "PA29", "PA40",
    "PA47", "PA72", "PA85", "PA98",
]

cell_cols = [
    "Acinar", "B cell", "CAF", "Ductal_Epithelial", "Endothelial",
    "Macrophage", "Mast cell", "Mural_Pericyte", "Neural_Schwann", "Neutrophil",
]


def safe_spearman(a, b):
    if np.nanstd(a) == 0 or np.nanstd(b) == 0:
        return np.nan
    return spearmanr(a, b, nan_policy="omit").statistic


def getis_gi_star(vals, adj):
    # row-standardized adjacency, global z on standardized x
    x = (vals - np.mean(vals)) / (np.std(vals) if np.std(vals) > 0 else 1.0)
    n = len(x)
    gi = np.zeros(n)
    for i in range(n):
        neigh = adj[i]
        if len(neigh) == 0:
            gi[i] = 0.0
        else:
            gi[i] = np.sum(x[neigh]) / np.sqrt(len(neigh))
    return gi


domain_rows = []
gi_rows = []
cross_rows = []
entropy_rows = []

for sample in samples:
    df = pd.read_csv(os.path.join(ROOT, f"01_Shared34_spot_scores_{sample}.tsv.gz"),
                     sep="\t", compression="gzip")
    df = df[df["CAF"] >= 0.20].copy()
    df = df.replace([np.inf, -np.inf], np.nan).dropna(subset=["Shared34_UCell_resid_comp"] + cell_cols)
    df = df.reset_index(drop=True)
    coords = df[["array_row", "array_col"]].to_numpy(float)
    n = len(df)
    if n < 10:
        continue
    nn = NearestNeighbors(n_neighbors=min(7, n), metric="euclidean").fit(coords)
    _, knn = nn.kneighbors(coords)
    adj = [knn[i][knn[i] != i][:6].tolist() for i in range(n)]
    cell = df[cell_cols].to_numpy(float)
    neighbor_cell = np.vstack([
        cell[adj[i]].mean(axis=0) if len(adj[i]) else cell[i]
        for i in range(n)
    ])
    entropy = -np.sum(neighbor_cell * np.log(neighbor_cell + 1e-12), axis=1)

    # Shared34 top20
    thr = df["Shared34_UCell_resid_comp"].quantile(0.80)
    high = (df["Shared34_UCell_resid_comp"] >= thr).to_numpy()

    # Getis-Ord Gi*
    gi = getis_gi_star(df["Shared34_UCell_resid_comp"].to_numpy(), adj)
    gi_rows.append({
        "sample": sample,
        "patient": sample.rsplit("-", 1)[0],
        "median_gi_high": float(np.median(gi[high])),
        "median_gi_low": float(np.median(gi[~high])),
    })

    # cross-correlation with neighbor cell types and entropy
    for j, c in enumerate(cell_cols):
        rho = safe_spearman(df["Shared34_UCell_resid_comp"], neighbor_cell[:, j])
        cross_rows.append({"sample": sample, "patient": sample.rsplit("-", 1)[0],
                           "metric": f"neighbor_{c}", "spearman_rho": rho})
    ent_rho = safe_spearman(df["Shared34_UCell_resid_comp"], entropy)
    entropy_rows.append({"sample": sample, "patient": sample.rsplit("-", 1)[0],
                         "metric": "neighbor_composition_entropy", "spearman_rho": ent_rho})

    # domain mapping via KMeans
    feat = np.column_stack([df["Shared34_UCell_resid_comp"].to_numpy(), cell, neighbor_cell])
    feat = StandardScaler().fit_transform(feat)
    km = KMeans(n_clusters=min(5, n), random_state=20260817, n_init=10).fit(feat)
    domain_mean = pd.DataFrame({"domain": km.labels_, "shared": df["Shared34_UCell_resid_comp"]})
    means = domain_mean.groupby("domain")["shared"].mean()
    high_domain = int(means.idxmax())
    high_mean = means[high_domain]
    other_mean = means.drop(index=high_domain).mean()
    high_frac = float((km.labels_ == high_domain).mean())
    domain_rows.append({
        "sample": sample,
        "patient": sample.rsplit("-", 1)[0],
        "n_domains": int(means.size),
        "high_domain_shared_mean": high_mean,
        "other_domains_shared_mean": other_mean,
        "domain_shared_delta": high_mean - other_mean,
        "high_domain_fraction": high_frac,
    })


def patient_summary(rows, metric_col):
    d = pd.DataFrame(rows)
    pg = d.groupby(["patient", "metric"])[metric_col].mean().reset_index() if "metric" in d else d.groupby("patient")[metric_col].mean().reset_index()
    # patient-level mean for per-slice rows
    return pg


domain_df = pd.DataFrame(domain_rows)
domain_patient = domain_df.groupby("patient", as_index=False).agg({
    "domain_shared_delta": "mean",
    "high_domain_fraction": "mean",
})
domain_vals = domain_patient["domain_shared_delta"].to_numpy(float)
domain_summary = pd.DataFrame([{
    "metric": "Shared34_high_domain_vs_others_delta",
    "n_patients": len(domain_vals),
    "median_delta": float(np.median(domain_vals)),
    "positive": int((domain_vals > 0).sum()),
    "negative": int((domain_vals < 0).sum()),
    "wilcoxon_p": float(wilcoxon(domain_vals, zero_method="wilcox", alternative="two-sided").pvalue),
}])

gi_df = pd.DataFrame(gi_rows)
gi_patient = gi_df.groupby("patient", as_index=False).agg({
    "median_gi_high": "mean",
    "median_gi_low": "mean",
})
gi_delta = gi_patient["median_gi_high"] - gi_patient["median_gi_low"]
gi_summary = pd.DataFrame([{
    "metric": "GiStar_high_minus_low",
    "n_patients": len(gi_delta),
    "median_delta": float(np.median(gi_delta)),
    "positive": int((gi_delta > 0).sum()),
    "negative": int((gi_delta < 0).sum()),
    "wilcoxon_p": float(wilcoxon(gi_delta, zero_method="wilcox", alternative="two-sided").pvalue),
}])

cross_df = pd.DataFrame(cross_rows)
cross_patient = cross_df.groupby(["patient", "metric"], as_index=False)["spearman_rho"].mean()
cross_summary = []
for metric, part in cross_patient.groupby("metric"):
    vals = part["spearman_rho"].to_numpy(float)
    cross_summary.append({
        "metric": metric,
        "n_patients": len(vals),
        "median_rho": float(np.median(vals)),
        "positive": int((vals > 0).sum()),
        "negative": int((vals < 0).sum()),
        "wilcoxon_p": float(wilcoxon(vals, zero_method="wilcox", alternative="two-sided").pvalue),
    })
cross_summary = pd.DataFrame(cross_summary)

entropy_df = pd.DataFrame(entropy_rows)
entropy_patient = entropy_df.groupby(["patient", "metric"], as_index=False)["spearman_rho"].mean()
entropy_vals = entropy_patient["spearman_rho"].to_numpy(float)
entropy_summary = pd.DataFrame([{
    "metric": "Shared34_vs_neighbor_composition_entropy",
    "n_patients": len(entropy_vals),
    "median_rho": float(np.median(entropy_vals)),
    "positive": int((entropy_vals > 0).sum()),
    "negative": int((entropy_vals < 0).sum()),
    "wilcoxon_p": float(wilcoxon(entropy_vals, zero_method="wilcox", alternative="two-sided").pvalue),
}])

domain_summary.to_csv(os.path.join(OUT, "01_domain_mapping_summary.tsv"), sep="\t", index=False)
domain_patient.to_csv(os.path.join(OUT, "02_domain_mapping_patient.tsv"), sep="\t", index=False)
gi_summary.to_csv(os.path.join(OUT, "03_getis_ord_summary.tsv"), sep="\t", index=False)
gi_patient.to_csv(os.path.join(OUT, "04_getis_ord_patient.tsv"), sep="\t", index=False)
cross_summary.to_csv(os.path.join(OUT, "05_spatial_cross_correlation_summary.tsv"), sep="\t", index=False)
cross_patient.to_csv(os.path.join(OUT, "06_spatial_cross_correlation_patient.tsv"), sep="\t", index=False)
entropy_summary.to_csv(os.path.join(OUT, "07_regional_entropy_summary.tsv"), sep="\t", index=False)
entropy_patient.to_csv(os.path.join(OUT, "08_regional_entropy_patient.tsv"), sep="\t", index=False)

print("DOMAIN")
print(domain_summary.to_string(index=False))
print("GI")
print(gi_summary.to_string(index=False))
print("ENTROPY")
print(entropy_summary.to_string(index=False))
print("CROSS")
print(cross_summary.to_string(index=False))
