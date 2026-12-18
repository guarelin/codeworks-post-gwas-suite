// Drop unusable rows, report counts and lambda GC. This is the harmonised sumstats every analysis reads.
process QC_SUMSTATS {
    tag "${meta.analysis}"
    label 'process_medium'
    publishDir "${params.outdir}/harmonize", mode: params.publish_dir_mode

    input:
        tuple val(meta), path(sumstats)

    output:
        tuple val(meta), path("${meta.analysis}.harmonized.tsv.gz"), emit: sumstats
        tuple val(meta), path("${meta.analysis}.qc.json"), emit: report

    script:
        """
        qc_sumstats.py \\
            --input ${sumstats} \\
            --analysis ${meta.analysis} \\
            --min-kept-fraction ${params.qc_min_kept_fraction} \\
            --out ${meta.analysis}.harmonized.tsv.gz \\
            --report ${meta.analysis}.qc.json
        """

    stub:
        """
        cp ${sumstats} ${meta.analysis}.harmonized.tsv.gz
        echo '{}' > ${meta.analysis}.qc.json
        """
}
