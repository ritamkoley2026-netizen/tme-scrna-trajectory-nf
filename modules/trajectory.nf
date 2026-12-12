process TRAJECTORY {
    publishDir "${params.outdir}/02_trajectory", mode: 'copy'

    input:
    path h5ad

    output:
    path "cd8_pseudotime_summary.csv", emit: summary
    path "fig2_cd8_trajectory.png"   , emit: plot

    script:
    """
    02_trajectory.py --h5ad ${h5ad}
    """
}
