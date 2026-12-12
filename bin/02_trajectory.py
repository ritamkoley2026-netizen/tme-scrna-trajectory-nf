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
import scanpy as sc
import palantir
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--h5ad", required=True)
    args = parser.parse_args()

    adata = sc.read_h5ad(args.h5ad)

    # Subset CD8+ T cells from curated cluster annotations
    cd8_mask = adata.obs["cluster"].astype(str).str.contains("CD8", case=False, na=False)
    cd8 = adata[cd8_mask].copy()

    # Recompute neighborhood graph on Harmony embeddings within CD8+ T cells
    sc.pp.neighbors(cd8, use_rep="X_pca_harmony", n_neighbors=15)
    sc.tl.umap(cd8)

    # Diffusion maps & multiscale space via Palantir
    dm_res = palantir.utils.run_diffusion_maps(cd8, pca_key="X_pca_harmony", n_components=10)
    ms_data = palantir.utils.determine_multiscale_space(dm_res)

    # Select progenitor/naive root cell with highest TCF7 expression
    if "TCF7" in cd8.raw.var_names:
        tcf7_vals = cd8.raw[:, "TCF7"].X.toarray().ravel()
        start_cell = cd8.obs_names[int(np.argmax(tcf7_vals))]
    else:
        start_cell = cd8.obs_names[0]

    pr_res = palantir.core.run_palantir(
        ms_data,
        early_cell=start_cell,
        num_waypoints=500,
        use_early_cell_as_start=True
    )
    cd8.obs["palantir_pseudotime"] = pr_res.pseudotime
    cd8.obs["palantir_entropy"] = pr_res.entropy

    # Export exhaustion marker & pseudotime comparison across conditions
    markers = [g for g in ["TCF7", "CCR7", "PDCD1", "HAVCR2", "TOX", "LAG3", "TIGIT"] if g in cd8.raw.var_names]
    expr_df = pd.DataFrame(
        cd8.raw[:, markers].X.toarray(),
        index=cd8.obs_names,
        columns=markers
    )
    merged = pd.concat([cd8.obs[["patient", "response", "treatment", "cluster", "palantir_pseudotime"]], expr_df], axis=1)
    summary = merged.groupby(["response", "treatment"], observed=True)[["palantir_pseudotime"] + markers].mean().reset_index()
    summary.to_csv("cd8_pseudotime_summary.csv", index=False)

    # Plot pseudotime and exhaustion markers
    sc.pl.umap(cd8, color=["palantir_pseudotime", "response", "TCF7", "HAVCR2"], wspace=0.35, show=False)
    plt.savefig("fig2_cd8_trajectory.png", dpi=300, bbox_inches="tight")
    plt.close()

if __name__ == "__main__":
    main()
