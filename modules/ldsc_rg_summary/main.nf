// One table of genetic correlations over every LDSC_RG run.
process LDSC_RG_SUMMARY {
    label 'process_single'
    publishDir "${params.outdir}/ldsc", mode: params.publish_dir_mode

    input:
        val meta_rows   // list of [analysis, ancestry]
        path logs

    output:
        path 'ldsc_rg_results.tsv', emit: table

    script:
        def body = (['analysis\tancestry'] + meta_rows.collect { it.join('\t') }).join('\n')
        """
        cat > meta.tsv <<'EOF'
${body}
EOF
        ldsc_rg_summary.py --meta meta.tsv --logs ${(logs instanceof List ? logs : [logs]).join(' ')} --out ldsc_rg_results.tsv
        """

    stub:
        """
        printf 'p1\\tp2\\tancestry\\trg\\n' > ldsc_rg_results.tsv
        """
}
