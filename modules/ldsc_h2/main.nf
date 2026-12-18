// SNP-heritability with polyfun ldsc.py --h2. The same LD scores serve as reference and regression weights
// (standard for non-partitioned h2 with a HapMap3-style reference).
process LDSC_H2 {
    tag "${meta.analysis}"
    label 'process_low'
    publishDir "${params.outdir}/ldsc/h2", mode: params.publish_dir_mode

    input:
        tuple val(meta), path(sumstats), path(ref_ld), path(ref_m)

    output:
        tuple val(meta), path("${meta.analysis}.ldsc_h2.log"), emit: log

    script:
        def ref = ref_ld.name.replace('.l2.ldscore.parquet', '')
        """
        python \$POLYFUN/ldsc.py \\
            --h2 ${sumstats} \\
            --ref-ld ${ref} --w-ld ${ref} \\
            --not-M-5-50 \\
            --n-blocks ${params.ldsc_n_blocks} \\
            --out ${meta.analysis}.ldsc_h2
        """

    stub:
        """
        printf 'Total Observed scale h2: 0.3 (0.05)\\nIntercept: 1.0 (0.01)\\n' > ${meta.analysis}.ldsc_h2.log
        """
}
