// Harmonised GWAS-SSF -> polyfun ldsc sumstats parquet, matched to the ancestry's LD score reference.
process LDSC_PREP_SUMSTATS {
    tag "${meta.analysis}"
    label 'process_low'
    publishDir "${params.outdir}/ldsc/sumstats", mode: params.publish_dir_mode, pattern: '*.json'

    input:
        tuple val(meta), path(sumstats), path(ref_ld), path(ref_m)

    output:
        tuple val(meta), path("${meta.analysis}.ldsc.parquet"), emit: sumstats
        tuple val(meta), path("${meta.analysis}.ldsc_prep.json"), emit: report

    script:
        def ref = ref_ld.name.replace('.l2.ldscore.parquet', '')
        def n_col = (meta.trait_type == 'survival' && params.ldsc_survival_n == 'events') ? 'n_events' : 'n'
        """
        ldsc_prep_sumstats.py \\
            --input ${sumstats} --ref ${ref} --analysis ${meta.analysis} \\
            --min-snps ${params.ldsc_min_snps} --n-col ${n_col} \\
            --out ${meta.analysis}.ldsc.parquet --report ${meta.analysis}.ldsc_prep.json
        """

    stub:
        """
        touch ${meta.analysis}.ldsc.parquet
        echo '{}' > ${meta.analysis}.ldsc_prep.json
        """
}
