// Per analysis: gene table with symbols and Bonferroni flags, gene-set table across collections, summary JSON.
process MAGMA_SUMMARY {
    tag "${meta.analysis}"
    label 'process_single'
    publishDir "${params.outdir}/magma", mode: params.publish_dir_mode

    input:
        tuple val(meta), path(genes_out), path(gsa, stageAs: 'gsa/*')
        path gene_loc

    output:
        tuple val(meta), path("${meta.analysis}.magma_*"), emit: tables

    script:
        def sets = (gsa instanceof List ? gsa : [gsa]).findAll { !it.toString().tokenize('/')[-1].startsWith('NO_FILE') }
        """
        magma_summarise.py --analysis ${meta.analysis} --genes-out ${genes_out} --gene-loc ${gene_loc} \\
            ${sets ? '--gsa ' + sets.join(' ') : ''}
        """

    stub:
        """
        touch ${meta.analysis}.magma_genes.tsv ${meta.analysis}.magma_summary.json
        """
}
