from __future__ import annotations

import json
import os
from datetime import datetime
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon


MODULE_ROOT = Path(__file__).resolve().parent
SPOT_SCORE_ROOT = Path(os.environ.get("ITGA11_SPATIAL_SCORE_ROOT", MODULE_ROOT / "inputs" / "spot_scores"))
H5_ROOT = Path(os.environ.get("ITGA11_SPATIAL_H5_ROOT", MODULE_ROOT / "inputs" / "GSE278687_h5"))
OUTPUT = Path(os.environ.get("ITGA11_SPATIAL_OUTPUT_ROOT", MODULE_ROOT / "outputs" / "ecm_coexpression"))

EXCLUDE_SAMPLES = {"PA03"}
CAF_MIN = 0.20

ECM_GENES = [
    "COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL4A2",
    "COL5A1", "COL5A2", "COL6A1", "COL6A2", "COL6A3",
    "FN1", "SPARC", "DCN", "LUM", "BGN",
    "VCAN", "TNC", "ELN", "FBN1",
    "LOXL1", "LOXL3", "LOXL4", "MMP2", "MMP14",
]


def decode(values) -> np.ndarray:
    return np.asarray(
        [v.decode("utf-8") if isinstance(v, bytes) else str(v) for v in values],
        dtype=object,
    )


def build_h5_map() -> dict[str, Path]:
    mapping = {}
    for path in H5_ROOT.glob("*_filtered_feature_bc_matrix.h5"):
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


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    h5_map = build_h5_map()

    samples = []
    for path in sorted(SPOT_SCORE_ROOT.glob("01_Shared34_spot_scores_*.tsv.gz")):
        sample = path.name.replace("01_Shared34_spot_scores_", "").replace(".tsv.gz", "")
        if sample not in EXCLUDE_SAMPLES:
            samples.append(sample)
    samples = sorted(samples)

    patient_rows = []
    for sample in samples:
        barcodes, gene_counts = extract_genes(h5_map[sample], ECM_GENES)
        h5_df = pd.DataFrame({"barcode": barcodes})
        for g in ECM_GENES:
            if g in gene_counts:
                h5_df[g] = gene_counts[g]

        shared = pd.read_csv(
            SPOT_SCORE_ROOT / f"01_Shared34_spot_scores_{sample}.tsv.gz", sep="\t",
            usecols=["barcode", "total_UMI", "CAF", "Shared34_UCell_resid_comp"],
        )
        merged = shared.merge(h5_df, on="barcode", how="inner", validate="one_to_one")
        merged = merged.loc[merged["CAF"] >= CAF_MIN].copy()
        lib = merged["total_UMI"].to_numpy(float)
        shared34 = merged["Shared34_UCell_resid_comp"].to_numpy(float)

        for g in ECM_GENES:
            if g not in merged.columns:
                continue
            norm = np.log1p(merged[g].to_numpy(float) / (lib + 1.0) * 1e4)
            if norm.std() == 0:
                continue
            rho, _ = spearmanr(shared34, norm)
            if np.isfinite(rho):
                patient_rows.append({"sample": sample, "gene": g, "spearman_rho": rho})
        print(f"{sample}: done", flush=True)

    df = pd.DataFrame(patient_rows)
    df.to_csv(OUTPUT / "01_ecm_coexpression_patient.tsv", sep="\t", index=False)

    summary_rows = []
    for g, grp in df.groupby("gene", sort=True):
        rho = grp["spearman_rho"].to_numpy(float)
        try:
            p = float(wilcoxon(rho, zero_method="wilcox").pvalue)
        except ValueError:
            p = np.nan
        summary_rows.append(
            {
                "gene": g,
                "n_patients": len(rho),
                "median_spearman_rho": float(np.median(rho)),
                "mean_spearman_rho": float(np.mean(rho)),
                "q25": float(np.quantile(rho, 0.25)),
                "q75": float(np.quantile(rho, 0.75)),
                "positive_patients": int((rho > 0).sum()),
                "negative_patients": int((rho < 0).sum()),
                "wilcoxon_p": p,
            }
        )
    summary = pd.DataFrame(summary_rows).sort_values(
        "median_spearman_rho", ascending=False
    )
    summary.to_csv(OUTPUT / "02_ecm_coexpression_summary.tsv", sep="\t", index=False)

    design = {
        "created_at": datetime.now().astimezone().isoformat(),
        "patient_set": "17 patients / 20 slices (exclude PA03 only; include PA22, PA24)",
        "region": "RCTD CAF >= 0.20",
        "genes": ECM_GENES,
        "note": "All genes are canonical collagen/ECM genes NOT present in the Shared34 signature (non-circular).",
        "normalization": "log1p(count / total_UMI * 1e4)",
        "metric": "within-slide Spearman between Shared34_UCell_resid_comp and gene expression",
    }
    (OUTPUT / "00_frozen_design.json").write_text(
        json.dumps(design, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    report = f"""# Shared34 × ECM/胶原基因 空间共表达

## 设计
- 患者：17 位患者 / 20 张切片（排除 PA03，纳入 PA22/PA24）。
- 区域：RCTD CAF >= 0.20。
- 基因：{ECM_GENES}（均为 Shared34 签名之外的经典胶原/ECM 基因，避免循环）。
- 归一化：log1p(count / total_UMI * 1e4)。
- 指标：切片内 Shared34_UCell_resid_comp 与各基因表达的 Spearman 相关，患者级汇总。

## 结果

{summary.to_string(index=False)}
"""
    (OUTPUT / "REPORT.md").write_text(report, encoding="utf-8")

    print("\n=== Shared34 × ECM 基因空间共表达（患者级）===")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
