// Per (analysis, collection): competitive gene-set analysis (magma --gene-results --set-annot).
process MAGMA_GENE_SET {
    tag "${meta.analysis}.${collection}"
    label 'process_low'

    input:
        tuple val(meta), path(genes_raw), val(collection), path(sets)
        path magma_bin, stageAs: 'magma_bin/*'

    output:
        tuple val(meta), path("${collection}.gsa.out"), emit: gsa

    script:
        // MAGMA may not be redistributed, so the user's own binary (--magma_binary) is staged and copied in
        """
        cp ${magma_bin} ./magma && chmod u+x ./magma
        ./magma --gene-results ${genes_raw} --set-annot ${sets} --out ${collection}
        """

    stub:
        """
        touch ${collection}.gsa.out
        """
}
