// One table of h2 results over every analysis (observed scale; liability scale for binary traits with pop_prev).
process LDSC_H2_SUMMARY {
    label 'process_single'
    publishDir "${params.outdir}/ldsc", mode: params.publish_dir_mode

    input:
        val meta_rows   // list of [analysis, trait_type, ancestry, pop_prev, n_cases, n_controls]
        path logs

    output:
        path 'ldsc_h2_results.tsv', emit: table

    script:
        def body = (['analysis\ttrait_type\tancestry\tpop_prev\tn_cases\tn_controls'] +
                    meta_rows.collect { it.collect { v -> v == null ? '' : v }.join('\t') }).join('\n')
        """
        cat > meta.tsv <<'EOF'
${body}
EOF
        ldsc_h2_summary.py --meta meta.tsv --logs ${(logs instanceof List ? logs : [logs]).join(' ')} --out ldsc_h2_results.tsv
        """

    stub:
        """
        printf 'analysis\\th2_obs\\n' > ldsc_h2_results.tsv
        """
}
