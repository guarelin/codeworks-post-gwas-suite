// Write run_plan.tsv: one row per requested (analysis, sumstats) with status run / skipped and why.
// The report reads it, so skipped analyses show up with a reason instead of silently missing.
process WRITE_RUN_PLAN {
    label 'process_single'
    publishDir "${params.outdir}", mode: params.publish_dir_mode

    input:
        val rows   // list of [analysis, sumstats, status, note]

    output:
        path 'run_plan.tsv', emit: plan

    script:
        def body = (['analysis\tsumstats\tstatus\tnote'] + rows.collect { it.join('\t') }).join('\n')
        """
        cat > run_plan.tsv <<'EOF'
${body}
EOF
        """

    stub:
        def body = (['analysis\tsumstats\tstatus\tnote'] + rows.collect { it.join('\t') }).join('\n')
        """
        cat > run_plan.tsv <<'EOF'
${body}
EOF
        """
}
