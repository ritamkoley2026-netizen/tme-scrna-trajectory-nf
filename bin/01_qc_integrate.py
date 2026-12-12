#!/usr/bin/env python3
import numpy as np
import scipy.sparse as sp
if hasattr(sp, "csr_array") and not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = lambda self, axis=None: (
        self.nnz if axis is None else (
            np.diff(self.indptr) if axis == 1 else np.bincount(self.indices, minlength=self.shape[1])
        )
    )
import argparse
import anndata as ad
import scanpy as sc
import pandas as pd
import numpy as np
from scipy.sparse import csr_matrix
import celltypist
from celltypist import models
import matplotlib.pyplot as plt

# Clinical responder mapping from Yost et al. (GSE123813)
RESPONDERS = {"su001", "su002", "su003", "su004", "su009", "su012"}
NON_RESPONDERS = {"su005", "su006", "su007", "su008", "su010"}

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--counts", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--out_h5ad", default="integrated.h5ad")
    args = parser.parse_args()

    print("Loading metadata and sparse count matrix...")
    meta = pd.read_csv(args.metadata, sep="\t", index_col=0)
    counts_df = pd.read_csv(args.counts, sep="\t", index_col=0)

    # Align barcodes (genes x cells -> cells x genes)
    common_cells = counts_df.columns.intersection(meta.index)
    counts_df = counts_df[common_cells]
    meta = meta.loc[common_cells].copy()

    adata = ad.AnnData(
        X=csr_matrix(counts_df.values.T, dtype=np.float32),
        obs=meta,
        var=pd.DataFrame(index=counts_df.index)
    )
    del counts_df  # Free dense DataFrame from unified memory

    # Map clinical response status
    def map_response(pid):
        if pid in RESPONDERS:
            return "Responder"
        if pid in NON_RESPONDERS:
            return "Non-Responder"
        return "Unknown"

    adata.obs["response"] = adata.obs["patient"].astype(str).map(map_response)
    adata = adata[adata.obs["response"] != "Unknown"].copy()

    # Quality control filtering
    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    adata = adata[(adata.obs["n_genes_by_counts"] >= 250) & (adata.obs["pct_counts_mt"] < 15)].copy()

    # Doublet detection per patient sample
    sc.pp.scrublet(adata, batch_key="patient")
    adata = adata[~adata.obs["predicted_doublet"]].copy()

    # Normalize, log-transform, and store raw counts for downstream LIANA/Palantir
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata.copy()

    # Feature selection, PCA, Harmony batch correction across donors
    sc.pp.highly_variable_genes(adata, n_top_genes=2500, batch_key="patient")
    sc.tl.pca(adata, mask_var="highly_variable", n_comps=30)
    import harmonypy as hm
    ho = hm.run_harmony(adata.obsm["X_pca"], adata.obs, "patient")
    z_corr = ho.Z_corr if ho.Z_corr.shape[0] == adata.n_obs else ho.Z_corr.T
    adata.obsm["X_pca_harmony"] = np.asarray(z_corr)
    sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=15)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=0.6, flavor="igraph", n_iterations=2)

    # Automated immune/stromal annotation with CellTypist
    models.download_models(model="Immune_All_Low.pkl")
    preds = celltypist.annotate(adata, model="Immune_All_Low.pkl", majority_voting=True)
    adata.obs["celltypist_label"] = preds.predicted_labels["majority_voting"].astype(str)

    # Save QC summary table and integrated UMAP figure
    summary = adata.obs.groupby(["response", "treatment", "cluster"], observed=True).size().reset_index(name="n_cells")
    summary.to_csv("qc_cell_counts.csv", index=False)

    sc.pl.umap(adata, color=["cluster", "response", "treatment"], wspace=0.35, show=False)
    plt.savefig("fig1_tme_umap.png", dpi=300, bbox_inches="tight")
    plt.close()

    adata.write_h5ad(args.out_h5ad)
    print(f"Saved {args.out_h5ad} with {adata.n_obs} cells and {adata.n_vars} genes.")

if __name__ == "__main__":
    main()
