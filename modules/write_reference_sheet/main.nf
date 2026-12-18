// The reference sheet for the analysis mode, pointing at what this references run produced.
process WRITE_REFERENCE_SHEET {
    label 'process_single'
    publishDir "${params.outdir}", mode: params.publish_dir_mode

    input:
        val rows   // list of [resource, path, build, ancestry, format]
        val ready  // anything: waits until the files exist

    output:
        path 'reference_sheet.csv', emit: sheet

    script:
        def body = (['resource,path,build,ancestry,format'] + rows.collect { it.join(',') }).join('\n')
        """
        cat > reference_sheet.csv <<'EOF'
${body}
EOF
        """

    stub:
        def body = (['resource,path,build,ancestry,format'] + rows.collect { it.join(',') }).join('\n')
        """
        cat > reference_sheet.csv <<'EOF'
${body}
EOF
        """
}
