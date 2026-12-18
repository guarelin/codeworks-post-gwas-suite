// Convert one sumstats file to GWAS-SSF column names (same build).
process TO_GWAS_SSF {
    tag "${meta.analysis}"
    label 'process_medium'

    input:
        tuple val(meta), path(sumstats)

    output:
        tuple val(meta), path("${meta.analysis}.ssf.tsv.gz"), emit: sumstats
        tuple val(meta), path("${meta.analysis}.to_ssf.json"), emit: stats

    script:
        def n_arg = meta.n ? "--n ${meta.n}" : ''
        """
        to_gwas_ssf.py \\
            --input ${sumstats} \\
            --format ${meta.format} \\
            ${n_arg} \\
            --out ${meta.analysis}.ssf.tsv.gz \\
            --stats ${meta.analysis}.to_ssf.json
        """

    stub:
        """
        printf 'chromosome\\tbase_pair_location\\teffect_allele\\tother_allele\\tbeta\\tstandard_error\\teffect_allele_frequency\\tp_value\\tvariant_id\\tn\\n' | gzip > ${meta.analysis}.ssf.tsv.gz
        echo '{}' > ${meta.analysis}.to_ssf.json
        """
}
