nextflow.enable.dsl = 2

include { QC_INTEGRATE } from './modules/qc_integrate'
include { TRAJECTORY   } from './modules/trajectory'
include { CELL_COMM    } from './modules/cell_comm'

workflow {
    ch_counts   = Channel.fromPath(params.counts, checkIfExists: true)
    ch_metadata = Channel.fromPath(params.metadata, checkIfExists: true)

    QC_INTEGRATE(ch_counts, ch_metadata)
    TRAJECTORY(QC_INTEGRATE.out.h5ad)
    CELL_COMM(QC_INTEGRATE.out.h5ad)
}
