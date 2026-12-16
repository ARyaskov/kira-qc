nextflow.enable.dsl = 2

params.reads = null
params.sample = 'sample'
params.outdir = 'qc'

process KIRA_QC {
    cpus 2
    publishDir params.outdir, mode: 'copy'

    input:
    tuple val(sample), path('reads.input')

    output:
    path "${sample}_fastqc.zip"
    path "${sample}_fastqc.html"

    script:
    """
    kira-qc reads.input --sample-name '${sample}' --threads ${task.cpus} \
        --phred-offset 33 --json --noextract -o .
    """
}

workflow {
    if (!params.reads) {
        error('Supply one FASTQ path using --reads')
    }
    if (!(params.sample ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) {
        error('Supply a sample name using letters, digits, periods, underscores or hyphens')
    }
    KIRA_QC(tuple(params.sample, file(params.reads, checkIfExists: true)))
}
