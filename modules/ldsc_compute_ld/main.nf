// Per (ancestry, chromosome): LD scores with polyfun compute_ldscores.py, plus M (SNPs in the panel set).
process LDSC_COMPUTE_LD {
    tag "${ancestry}.${chr}"
    label 'process_medium'

    input:
        tuple val(ancestry), val(chr), path(plink)

    output:
        tuple val(ancestry), path("${ancestry}.${chr}.l2.ldscore.parquet"), path("${ancestry}.${chr}.l2.M"), emit: ld

    script:
        """
        python \$POLYFUN/compute_ldscores.py \\
            --bfile ${ancestry}.${chr} \\
            --ld-wind-kb ${params.ldsc_ld_wind_kb} \\
            --out ${ancestry}.${chr}.l2.ldscore.parquet
        wc -l < ${ancestry}.${chr}.bim | awk '{print \$1}' > ${ancestry}.${chr}.l2.M
        """

    stub:
        """
        touch ${ancestry}.${chr}.l2.ldscore.parquet
        echo 100 > ${ancestry}.${chr}.l2.M
        """
}
