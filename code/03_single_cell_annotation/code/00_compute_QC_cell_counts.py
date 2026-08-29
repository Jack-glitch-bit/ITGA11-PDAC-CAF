"""Reproduce GSE212966 per-sample cell QC counts from raw 10x matrices.

Mirrors `01_raw_to_integrated.R` thresholds:
    nFeature_RNA >= 500, nCount_RNA >= 1000, percent.mt <= 20.
The tiny-cluster exclusion (10 cells, total) happens during annotation and is
not derivable from raw matrices alone; it is reported in the footer from the
validated final count (53,399).
"""

import gzip
import os

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW_ROOT = os.path.join(BASE, "inputs", "raw_10x")
OUT_DIR = os.path.join(BASE, "outputs", "tables")
OUT_TSV = os.path.join(OUT_DIR, "00_QC_cell_counts.tsv")

TINY_CLUSTER_EXCLUDED_TOTAL = 10


def list_gsm_dirs():
    return sorted(
        d for d in os.listdir(RAW_ROOT)
        if os.path.isdir(os.path.join(RAW_ROOT, d)) and d.startswith("GSM")
    )


def parse_features(feat_path):
    mt = []
    with gzip.open(feat_path, "rt", encoding="utf-8") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            symbol = parts[1] if len(parts) > 1 else parts[0]
            mt.append(symbol.upper().startswith("MT-"))
    return mt


def count_barcodes(bc_path):
    n = 0
    with gzip.open(bc_path, "rt", encoding="utf-8") as f:
        for _ in f:
            n += 1
    return n


def process_sample(gsm):
    d = os.path.join(RAW_ROOT, gsm)
    mt = parse_features(os.path.join(d, "features.tsv.gz"))
    n_feat = len(mt)
    n_cells = count_barcodes(os.path.join(d, "barcodes.tsv.gz"))

    cell_total = [0] * n_cells
    cell_nfeat = [0] * n_cells
    cell_mt = [0] * n_cells

    with gzip.open(os.path.join(d, "matrix.mtx.gz"), "rt", encoding="utf-8") as f:
        header_read = False
        for line in f:
            if line.startswith("%"):
                continue
            if not header_read:
                parts = line.split()
                if len(parts) == 3:
                    header_read = True
                continue
            parts = line.split()
            if len(parts) < 3:
                continue
            row = int(parts[0]) - 1
            col = int(parts[1]) - 1
            val = int(round(float(parts[2])))
            if row >= n_feat or col >= n_cells:
                continue
            cell_total[col] += val
            cell_nfeat[col] += 1
            if mt[row]:
                cell_mt[col] += val

    qc_pass = 0
    for c in range(n_cells):
        if cell_total[c] == 0:
            continue
        pct_mt = cell_mt[c] / cell_total[c] * 100.0
        if cell_nfeat[c] >= 500 and cell_total[c] >= 1000 and pct_mt <= 20.0:
            qc_pass += 1
    return gsm, n_cells, qc_pass


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    rows = []
    for gsm in list_gsm_dirs():
        g, raw, qc = process_sample(gsm)
        rows.append((g, raw, qc))

    tot_raw = sum(r[1] for r in rows)
    tot_qc = sum(r[2] for r in rows)
    final = tot_qc - TINY_CLUSTER_EXCLUDED_TOTAL

    with open(OUT_TSV, "w", encoding="utf-8") as f:
        f.write("# GSE212966 per-sample cell QC counts (nFeature>=500; nCount>=1000; percent.mt<=20)\n")
        f.write("geo_accession\traw_cells\tqc_pass_cells\tqc_excluded_cells\n")
        for g, raw, qc in rows:
            f.write(f"{g}\t{raw}\t{qc}\t{raw - qc}\n")
        f.write(f"TOTAL\t{tot_raw}\t{tot_qc}\t{tot_raw - tot_qc}\n")
        f.write(f"# tiny_cluster_excluded_cells_total={TINY_CLUSTER_EXCLUDED_TOTAL}; final_analysis_cells={final}\n")

    print(f"raw={tot_raw} qc_pass={tot_qc} qc_excluded={tot_raw - tot_qc} "
          f"tiny_excluded={TINY_CLUSTER_EXCLUDED_TOTAL} final={final}")


if __name__ == "__main__":
    main()
