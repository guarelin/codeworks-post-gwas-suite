// Per analysis: every known variant (curated lists + GWAS Catalog rows for --traits_of_interest) looked up in the
// harmonised sumstats, aligned to the reported risk allele, with a summary (bin/replication_lookup.py).
process REPLICATION_LOOKUP {
    tag "${meta.analysis}"
    label 'process_low'
    publishDir "${params.outdir}/known_loci", mode: params.publish_dir_mode

    input:
        tuple val(meta), path(sumstats), path(known)

    output:
        tuple val(meta), path("${meta.analysis}.known_loci_replication.tsv"), emit: table
        tuple val(meta), path("${meta.analysis}.known_loci_replication.json"), emit: summary

    script:
        def traits = (params.traits_of_interest ?: []).collect { "'" + it.toString().replace("'", "'\\''") + "'" }.join(' ')
        """
        replication_lookup.py \\
            --sumstats ${sumstats} --known ${known} --analysis ${meta.analysis} \\
            ${traits ? '--traits ' + traits : ''} \\
            --out ${meta.analysis}.known_loci_replication.tsv --summary ${meta.analysis}.known_loci_replication.json
        """

    stub:
        """
        printf 'analysis\\tsource\\n' > ${meta.analysis}.known_loci_replication.tsv
        echo '{}' > ${meta.analysis}.known_loci_replication.json
        """
}
