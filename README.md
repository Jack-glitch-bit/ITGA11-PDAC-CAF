# ITGA11-associated CAF state in pancreatic ductal adenocarcinoma

This is the **manuscript-aligned minimal public code package (v1.0.1)** for the manuscript “ITGA11 Marks a Contractile, Collagen-Remodeling Cancer-Associated Fibroblast State in Pancreatic Ductal Adenocarcinoma.”

It contains the formal scripts, frozen gene signatures, key parameters, data-access information, and recorded software versions needed to inspect the principal computational analyses. Historical GUI support, legacy GeneNMF matching, the PDAC1 CellChat pilot, explicitly exploratory TF/ligand/CAF-state hypotheses, undocumented model variants, figures, logs, complete result tables, public raw data, and large intermediate objects are intentionally excluded.

## What is included

- `code/`: 70 selected scripts supporting the main and relevant supplementary analyses.
- `config/`: Shared34, MP2/HWM4 signatures, frozen design parameters, CellChat candidates, and other small inputs.
- `environment/`: recorded R and Python environment information.
- `metadata/`: dataset roles, method-to-code map, and script inventory.
- `docs/`: code limitations and manuscript-ready availability wording.
- `SHA256SUMS.txt`: release-file checksums.

## Analysis modules

1. Bulk discovery and WGCNA
2. Five-model machine-learning ranking
3. GSE212966 single-cell annotation
4. GeneNMF and functional annotation
5. hdWGCNA and Shared34 construction
6. CRA001160 frozen projection and within-state/depth-adjusted validation
7. MiloR differential abundance
8. decoupleR regulatory-context analysis
9. NicheNet and LIANA
10. Dual-cohort virtual knockout
11. Patient-stratified CellChat
12. Spatial downstream analyses, including MISTy, domains, TGFB, and ECM analyses

## Data

The raw datasets are not redistributed. Download them from their original repositories using the accessions in `metadata/datasets.tsv`. Large `.qs`, `.rds`, `.h5`, matrix, and model objects are excluded from GitHub.

The scripts use environment variables for external inputs where necessary:

- `ITGA11_INPUT_ROOT`
- `ITGA11_NICHENET_PRIOR_RDS`
- `ITGA11_SPATIAL_SCORE_ROOT`
- `ITGA11_SPATIAL_H5_ROOT`
- `ITGA11_SPATIAL_OUTPUT_ROOT`
- `RSCRIPT_EXE` (optional; otherwise `Rscript` on `PATH` is used)

## Environment

The recorded R environment was Windows 11 x64 with R 4.4.3. Exact available R-package versions are listed in `environment/software_versions.tsv`. Python 3.12 was recorded for the spatial post-processing scripts, but the original Python package versions were not preserved; no versions have been invented.

## Important limitation

The source archive did not contain executable scripts for the GSE16515 analysis, explicit CPTAC/STRING processing, primary RCTD/CondSCVI/DestVI training, or the primary Shared34 composition-adjustment and Moran's-I workflow. This repository must therefore be described as code supporting the principal findings, not as a complete end-to-end reconstruction of every manuscript step. See `docs/CODE_LIMITATIONS.md`.

## Verify files

```bash
python tools/verify_manifest.py
```

## 中文说明

这是与稿件方法相匹配的“最小充分公开版 v1.0.1”，不包含 7.6 GB 中间对象、历史 GUI/旧匹配/试运行、探索性假设和未在稿件中充分说明的模型变体。投稿时可以公开这个仓库，并在 Data and code availability 中写明“大型中间对象可向通讯作者合理申请”。
