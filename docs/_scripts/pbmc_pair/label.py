"""CellTypist Immune_All_Low labels for the PBMC pair (docs/_scripts/pbmc_pair/run.sh): one CSV per 10x .h5, in the
samplesheet's metadata format (sample_id, barcode, celltype). Each object's RNA counts are normalised to 10,000 per
cell and log1p-transformed, as CellTypist expects, and every cell gets its best-scoring label (no majority voting).

    python3 label.py <sample id> <filtered_feature_bc_matrix.h5> <out.csv>

CELLTYPIST_FOLDER must hold models/Immune_All_Low.pkl (run.sh downloads it).
"""

import sys

import celltypist
import scanpy as sc


def main(sample, h5, out):
    adata = sc.read_10x_h5(h5, gex_only=True)
    adata.var_names_make_unique()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    predictions = celltypist.annotate(adata, model="Immune_All_Low.pkl", majority_voting=False)
    labels = predictions.predicted_labels["predicted_labels"].astype(str)
    table = labels.rename("celltype").to_frame()
    table.insert(0, "barcode", table.index)
    table.insert(0, "sample_id", sample)
    table.to_csv(out, index=False)
    print(f"{sample}: {len(table)} cells, {table['celltype'].nunique()} labels")


if __name__ == "__main__":
    main(*sys.argv[1:4])
