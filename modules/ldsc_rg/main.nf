// Genetic correlation with polyfun ldsc.py --rg: one focal trait against one or more others, same ancestry.
// Files are passed to ldsc in the order of `names` (focal first); ldsc reports one row per (focal, other).
process LDSC_RG {
    tag "${focal}"
    label 'process_low'
    publishDir "${params.outdir}/ldsc/rg", mode: params.publish_dir_mode

    input:
        tuple val(focal), val(names), path(sumstats, stageAs: 'ss/*'), path(ref_ld), path(ref_m)

    output:
        path "${focal}.ldsc_rg.log", emit: log

    script:
        def ref = ref_ld.name.replace('.l2.ldscore.parquet', '')
        def files = names.collect { "ss/${it}.ldsc.parquet" }.join(',')
        """
        python \$POLYFUN/ldsc.py \\
            --rg ${files} \\
            --ref-ld ${ref} --w-ld ${ref} \\
            --not-M-5-50 \\
            --n-blocks ${params.ldsc_n_blocks} \\
            --out ${focal}.ldsc_rg
        """

    stub:
        """
        touch ${focal}.ldsc_rg.log
        """
}
