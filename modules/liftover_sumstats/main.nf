// Lift a GWAS-SSF file to hg38 (bin/liftover_sumstats.py: BED6 [P-1,P), ID join, strand-aware).
process LIFTOVER_SUMSTATS {
    tag "${meta.analysis}"
    label 'process_medium'
    publishDir "${params.outdir}/harmonize/liftover", mode: params.publish_dir_mode, pattern: '*.json'

    input:
        tuple val(meta), path(sumstats)
        path chain

    output:
        tuple val(meta), path("${meta.analysis}.hg38.tsv.gz"), emit: sumstats
        tuple val(meta), path("${meta.analysis}.liftover.json"), emit: report

    script:
        """
        liftover_sumstats.py \\
            --input ${sumstats} \\
            --chain ${chain} \\
            --from-build ${meta.build} --to-build 38 \\
            --min-mapped-fraction ${params.liftover_min_mapped_fraction} \\
            --out ${meta.analysis}.hg38.tsv.gz \\
            --report ${meta.analysis}.liftover.json
        """

    stub:
        """
        cp ${sumstats} ${meta.analysis}.hg38.tsv.gz
        echo '{}' > ${meta.analysis}.liftover.json
        """
}
