from __future__ import annotations

import json
import os
import re
from datetime import datetime
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr, wilcoxon


MODULE_ROOT = Path(__file__).resolve().parent
SPOT_SCORE_ROOT = Path(os.environ.get("ITGA11_SPATIAL_SCORE_ROOT", MODULE_ROOT / "inputs" / "spot_scores"))
H5_ROOT = Path(os.environ.get("ITGA11_SPATIAL_H5_ROOT", MODULE_ROOT / "inputs" / "GSE278687_h5"))
OUTPUT = Path(os.environ.get("ITGA11_SPATIAL_OUTPUT_ROOT", MODULE_ROOT / "outputs" / "tgfb_communication"))

EXCLUDE_SAMPLES = {"PA03"}
CAF_MIN = 0.20
GENES = ["TGFB1", "TGFB2", "TGFBR1", "TGFBR2", "TGFBR3"]
EXTREME_FRACTION = 0.20
K_NEIGHBORS = 6


def decode(values) -> np.ndarray:
    return np.asarray(
        [v.decode("utf-8") if isinstance(v, bytes) else str(v) for v in values],
        dtype=object,
    )


def build_h5_map() -> dict[str, Path]:
    mapping = {}
    for path in H5_ROOT.glob("*_filtered_feature_bc_matrix.h5"):
        # filename like GSM8552943_PA04-1_filtered_feature_bc_matrix.h5
        rest = path.name.split("_", 1)[1]
        sample = rest.replace("_filtered_feature_bc_matrix.h5", "")
        mapping[sample] = path
    return mapping


def extract_genes(h5_path: Path, genes: list[str]) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    with h5py.File(h5_path, "r") as f:
        names = decode(f["matrix/features/name"][:])
        data = f["matrix/data"][:]
        indices = f["matrix/indices"][:]
        indptr = f["matrix/indptr"][:]
        barcodes = decode(f["matrix/barcodes"][:])
    gene_idx = {}
    for g in genes:
        hit = np.where(names == g)[0]
        if len(hit):
            gene_idx[g] = int(hit[0])
    out = {g: np.zeros(len(barcodes), dtype=np.float32) for g in gene_idx}
    for b in range(len(barcodes)):
        s0, s1 = int(indptr[b]), int(indptr[b + 1])
        cols = indices[s0:s1]
        vals = data[s0:s1]
        for g, gi in gene_idx.items():
            m = cols == gi
            if m.any():
                out[g][b] = float(vals[m].sum())
    return barcodes, out


def extreme_labels(values: np.ndarray, fraction: float) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    n = len(values)
    k = int(np.floor(n * fraction))
    order = np.argsort(values, kind="stable")
    labels = np.full(n, -1, dtype=np.int8)
    if k > 0:
        labels[order[:k]] = 0
        labels[order[n - k :]] = 1
    return labels


def cohens_d(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = len(a), len(b)
    if na < 2 or nb < 2:
        return np.nan
    sp = np.sqrt(((na - 1) * a.var(ddof=1) + (nb - 1) * b.var(ddof=1)) / (na + nb - 2))
    if not np.isfinite(sp) or sp == 0:
        return np.nan
    return float((a.mean() - b.mean()) / sp)


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    h5_map = build_h5_map()

    # Sample list from spot-score files, excluding PA03 (keep PA22/PA24).
    samples = []
    for path in sorted(SPOT_SCORE_ROOT.glob("01_Shared34_spot_scores_*.tsv.gz")):
        sample = path.name.replace("01_Shared34_spot_scores_", "").replace(".tsv.gz", "")
        if sample in EXCLUDE_SAMPLES:
            continue
        samples.append(sample)
    samples = sorted(samples)

    # Read spot scores once to learn cell-type columns and patient map.
    probe = pd.read_csv(SPOT_SCORE_ROOT / f"01_Shared34_spot_scores_{samples[0]}.tsv.gz", sep="\t", nrows=5)
    non_cell_cols = {
        "barcode", "array_row", "array_col", "pxl_col", "pxl_row", "total_UMI",
        "Shared34_UCell_raw", "Shared34_UCell_resid_comp", "Shared34_UCell_resid_comp_xy",
        "Shared34_meanZ_raw", "Shared34_meanZ_resid_comp", "Shared34_meanZ_resid_comp_xy",
    }
    cell_types = [c for c in probe.columns if c not in non_cell_cols]

    spot_parts = []
    for sample in samples:
        h5_path = h5_map[sample]
        barcodes, gene_counts = extract_genes(h5_path, GENES)
        h5_df = pd.DataFrame({"barcode": barcodes})
        for g in GENES:
            if g in gene_counts:
                h5_df[g] = gene_counts[g]

        shared = pd.read_csv(
            SPOT_SCORE_ROOT / f"01_Shared34_spot_scores_{sample}.tsv.gz", sep="\t"
        )
        keep = list(dict.fromkeys([
            "barcode", "array_row", "array_col", "total_UMI", "CAF",
            "Shared34_UCell_resid_comp",
        ] + cell_types))
        shared = shared[keep]
        merged = shared.merge(h5_df, on="barcode", how="inner", validate="one_to_one")
        merged["sample"] = sample
        merged = merged.loc[merged["CAF"] >= CAF_MIN].copy()
        # Library-size + log normalization for each gene.
        lib = merged["total_UMI"].to_numpy(float)
        for g in GENES:
            if g in merged.columns:
                merged[g + "_norm"] = np.log1p(merged[g].to_numpy(float) / (lib + 1.0) * 1e4)
        spot_parts.append(merged)
        print(f"{sample}: {len(merged):,} CAF-supported spots", flush=True)

    spots = pd.concat(spot_parts, ignore_index=True)
    spots.to_csv(
        OUTPUT / "01_spot_features.tsv.gz", sep="\t", index=False, compression="gzip"
    )

    # High vs low receptor/ligand comparison (Cohen's d per slide, Wilcoxon across patients).
    metrics = ["TGFBR1_norm", "TGFBR2_norm", "TGFBR3_norm", "TGFB1_norm", "TGFB2_norm"]
    hl_rows = []
    for sample, slide in spots.groupby("sample", sort=True):
        labels = extreme_labels(slide["Shared34_UCell_resid_comp"].to_numpy(float), EXTREME_FRACTION)
        slide = slide.copy()
        slide["label"] = labels
        lab = slide.loc[slide["label"] >= 0].copy()
        hi = lab.loc[lab["label"] == 1]
        lo = lab.loc[lab["label"] == 0]

        # Ligand in the 6-neighborhood (excluding self).
        coords = lab[["array_row", "array_col"]].to_numpy(float)
        tree = cKDTree(coords)
        _, ind = tree.query(coords, k=min(K_NEIGHBORS + 1, len(lab)))
        if ind.ndim == 1:
            ind = ind.reshape(-1, 1)
        neigh = ind[:, 1:]  # exclude self
        for g in ["TGFB1", "TGFB2"]:
            vals = lab[g + "_norm"].to_numpy(float)
            lab[g + "_nb"] = vals[neigh].mean(axis=1) if neigh.shape[1] > 0 else vals

        hi2 = lab.loc[lab["label"] == 1]
        lo2 = lab.loc[lab["label"] == 0]
        for m in metrics + ["TGFB1_nb", "TGFB2_nb"]:
            hl_rows.append(
                {
                    "sample": sample,
                    "metric": m,
                    "n_high": len(hi2),
                    "n_low": len(lo2),
                    "cohens_d_high_minus_low": cohens_d(hi2[m].to_numpy(float), lo2[m].to_numpy(float)),
                }
            )
    hl = pd.DataFrame(hl_rows)
    hl.to_csv(OUTPUT / "02_highlow_receptor_ligand.tsv", sep="\t", index=False)

    # Patient-level summary of high vs low (Cohen's d direction + Wilcoxon).
    summary_rows = []
    for m, grp in hl.groupby("metric", sort=True):
        d = grp["cohens_d_high_minus_low"].to_numpy(float)
        d = d[np.isfinite(d)]
        if len(d) < 2:
            continue
        try:
            p = float(wilcoxon(d, zero_method="wilcox").pvalue)
        except ValueError:
            p = np.nan
        summary_rows.append(
            {
                "metric": m,
                "n_patients": len(d),
                "median_cohens_d": float(np.median(d)),
                "mean_cohens_d": float(np.mean(d)),
                "positive_patients": int((d > 0).sum()),
                "negative_patients": int((d < 0).sum()),
                "wilcoxon_p": p,
            }
        )
    summary = pd.DataFrame(summary_rows).sort_values("median_cohens_d", key=lambda s: s.abs(), ascending=False)
    summary.to_csv(OUTPUT / "03_highlow_summary.tsv", sep="\t", index=False)

    # Ligand source: within-slide Spearman between spot TGFB1 and each cell-type proportion.
    source_rows = []
    for ct in cell_types:
        rhos = []
        for sample, slide in spots.groupby("sample", sort=True):
            if slide[ct].nunique() < 5:
                continue
            rho, _ = spearmanr(slide["TGFB1_norm"].to_numpy(float), slide[ct].to_numpy(float))
            if np.isfinite(rho):
                rhos.append(rho)
        rhos = np.asarray(rhos, dtype=float)
        if len(rhos) < 2:
            continue
        try:
            p = float(wilcoxon(rhos, zero_method="wilcox").pvalue)
        except ValueError:
            p = np.nan
        source_rows.append(
            {
                "cell_type": ct,
                "n_patients": len(rhos),
                "median_spearman_rho": float(np.median(rhos)),
                "mean_spearman_rho": float(np.mean(rhos)),
                "positive_patients": int((rhos > 0).sum()),
                "negative_patients": int((rhos < 0).sum()),
                "wilcoxon_p": p,
            }
        )
    source = pd.DataFrame(source_rows).sort_values(
        "median_spearman_rho", key=lambda s: s.abs(), ascending=False
    )
    source.to_csv(OUTPUT / "04_ligand_source_correlation.tsv", sep="\t", index=False)

    design = {
        "created_at": datetime.now().astimezone().isoformat(),
        "patient_set": "17 patients / 20 slices (exclude PA03 only; include PA22, PA24)",
        "region": "RCTD CAF >= 0.20",
        "genes": GENES,
        "normalization": "log1p(count / total_UMI * 1e4)",
        "extreme_fraction": EXTREME_FRACTION,
        "neighborhood": "6 nearest spatial neighbors (array_row/array_col), excluding self",
        "cell_types": cell_types,
    }
    (OUTPUT / "00_frozen_design.json").write_text(
        json.dumps(design, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    report = f"""# Shared34 空间 TGFβ 配体-受体通讯分析

## 设计
- 患者：17 位患者 / 20 张切片（仅排除 PA03，纳入 PA22/PA24）。
- 区域：RCTD CAF >= 0.20。
- 基因：{GENES}。
- 归一化：log1p(count / total_UMI * 1e4)。
- 高/低：切片内 Shared34_UCell_resid_comp 前/后 {EXTREME_FRACTION:.0%}。
- 邻域：6 最近空间邻域（排除自身）。

## 受体/配体 高 vs 低（Cohen's d 患者级）

{summary.to_string(index=False)}

## TGFB1 配体来源（spot 层 TGFB1 与各细胞类型比例 Spearman）

{source.to_string(index=False)}
"""
    (OUTPUT / "REPORT.md").write_text(report, encoding="utf-8")

    print("\n=== 受体/配体 高 vs 低 ===")
    print(summary.to_string(index=False))
    print("\n=== TGFB1 配体来源 ===")
    print(source.to_string(index=False))


if __name__ == "__main__":
    main()
