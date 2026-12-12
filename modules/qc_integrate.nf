process QC_INTEGRATE {
    publishDir "${params.outdir}/01_integration", mode: 'copy'

    input:
    path counts
    path metadata

    output:
    path "integrated.h5ad"   , emit: h5ad
    path "qc_cell_counts.csv", emit: summary
    path "fig1_tme_umap.png" , emit: plot

    script:
    """
    01_qc_integrate.py \\
        --counts ${counts} \\
        --metadata ${metadata} \\
        --out_h5ad integrated.h5ad
    """
}
