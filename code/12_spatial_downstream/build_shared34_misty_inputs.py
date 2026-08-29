import gzip
import os

import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors

MODULE_ROOT = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get("ITGA11_SPATIAL_SCORE_ROOT", os.path.join(MODULE_ROOT, "inputs", "spot_scores"))
OUT = os.environ.get("ITGA11_MISTY_INPUT_ROOT", os.path.join(MODULE_ROOT, "outputs", "misty_inputs"))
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


def neighbor_views(df, coord_cols, value_cols, k_juxta=6, k_para=25):
    df = df.reset_index(drop=True)
    juxta = np.zeros((len(df), len(value_cols)), dtype=np.float64)
    para = np.zeros((len(df), len(value_cols)), dtype=np.float64)
    for sample, slide in df.groupby("sample"):
        coords = slide[list(coord_cols)].to_numpy(float)
        n = len(slide)
        nn = NearestNeighbors(n_neighbors=min(k_para + 1, n), metric="euclidean").fit(coords)
        dist, idx = nn.kneighbors(coords)
        vals = slide[list(value_cols)].to_numpy(float)
        # spacing
        if n > 1:
            spacing = np.median(dist[:, 1])
        else:
            spacing = 1.0
        cutoff = spacing * 1.25
        l = spacing * 3
        for pos in range(n):
            i = slide.index[pos]
            d = dist[pos]
            j = idx[pos]
            use_j = j[(d > 0) & (d <= cutoff)]
            if len(use_j):
                juxta[i] = vals[use_j].mean(axis=0)
            else:
                juxta[i] = vals[pos]
            use_p = j[d > 0]
            if len(use_p):
                w = np.exp(-(d[d > 0] ** 2) / (2 * l * l))
                para[i] = np.sum(vals[use_p] * w[:, None], axis=0) / w.sum()
            else:
                para[i] = vals[pos]
    return juxta, para


meta_rows = []
for sample in samples:
    path = os.path.join(ROOT, f"01_Shared34_spot_scores_{sample}.tsv.gz")
    df = pd.read_csv(path, sep="\t", compression="gzip")
    df = df[df["CAF"] >= 0.20].copy()
    df["sample"] = sample
    df = df.replace([np.inf, -np.inf], np.nan).dropna(subset=["Shared34_UCell_resid_comp"] + cell_cols)
    juxta, para = neighbor_views(df, ["array_row", "array_col"], cell_cols)
    out = pd.DataFrame({
        "barcode": df["barcode"].to_numpy(),
        "array_row": df["array_row"].to_numpy(),
        "array_col": df["array_col"].to_numpy(),
        "Shared34_resid": df["Shared34_UCell_resid_comp"].to_numpy(),
    })
    for i, c in enumerate(cell_cols):
        out[f"juxta_{c}"] = juxta[:, i]
        out[f"para_{c}"] = para[:, i]
    out.to_csv(os.path.join(OUT, f"Shared34_MISTy_input_{sample}.tsv.gz"),
               sep="\t", index=False, compression="gzip")
    meta_rows.append({"sample": sample, "n_spots": len(out)})

pd.DataFrame(meta_rows).to_csv(os.path.join(OUT, "input_manifest.tsv"), sep="\t", index=False)
print("DONE")
