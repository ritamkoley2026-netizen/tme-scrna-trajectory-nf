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
import liana as li
import pandas as pd
import matplotlib.pyplot as plt

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--h5ad", required=True)
    args = parser.parse_args()

    adata = sc.read_h5ad(args.h5ad)
    adata.obs["cluster"] = adata.obs["cluster"].astype(str)

    results_by_group = {}
    for group in ["Responder", "Non-Responder"]:
        sub = adata[adata.obs["response"] == group].copy()
        li.mt.rank_aggregate(
            sub,
            groupby="cluster",
            resource_name="consensus",
            expr_prop=0.1,
            use_raw=True,
            n_perms=200,
            verbose=True
        )
        df = sub.uns["liana_res"].copy()
        df["group"] = group
        results_by_group[group] = df

    resp_df = results_by_group["Responder"]
    nonresp_df = results_by_group["Non-Responder"]

    # Compare consensus ligand-receptor ranks between Non-Responders and Responders
    keys = ["source", "target", "ligand_complex", "receptor_complex"]
    comp = pd.merge(
        nonresp_df[keys + ["magnitude_rank", "specificity_rank"]],
        resp_df[keys + ["magnitude_rank", "specificity_rank"]],
        on=keys,
        suffixes=("_NonResponder", "_Responder")
    )
    # Positive delta means stronger/more specific interaction in Non-Responders
    comp["specificity_gain_nonresponder"] = comp["specificity_rank_Responder"] - comp["specificity_rank_NonResponder"]
    comp = comp.sort_values("specificity_gain_nonresponder", ascending=False)
    comp.to_csv("differential_lr_network.csv", index=False)

    # Filter interactions targeting CD8+ T cells and save top 20 dotplot
    cd8_targets = comp[comp["target"].str.contains("CD8", case=False, na=False)].head(20).copy()
    cd8_targets["pair"] = cd8_targets["source"] + " -> " + cd8_targets["target"] + " | " + cd8_targets["ligand_complex"] + "-" + cd8_targets["receptor_complex"]

    fig, ax = plt.subplots(figsize=(10, 7))
    ax.barh(cd8_targets["pair"][::-1], cd8_targets["specificity_gain_nonresponder"][::-1], color="#2b5c8f")
    ax.set_xlabel("Specificity Rank Gain in Non-Responders (Responder - Non-Responder)")
    ax.set_title("Top Differential Ligand-Receptor Axes Targeting CD8+ T Cells")
    plt.tight_layout()
    plt.savefig("fig3_liana_signaling.png", dpi=300)
    plt.close()

if __name__ == "__main__":
    main()
