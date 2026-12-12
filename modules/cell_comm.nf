process CELL_COMM {
    publishDir "${params.outdir}/03_cell_comm", mode: 'copy'

    input:
    path h5ad

    output:
    path "differential_lr_network.csv", emit: network
    path "fig3_liana_signaling.png"   , emit: plot

    script:
    """
    03_cell_comm.py --h5ad ${h5ad}
    """
}
