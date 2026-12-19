// Per ancestry: map the LD panel's variants to genes (magma --annotate) with the gene locations (NCBI38).
process MAGMA_ANNOTATE {
    tag "${ancestry}"
    label 'process_low'

    input:
        tuple val(ancestry), path(bims, stageAs: 'bim/*')
        path gene_loc
        path magma_bin, stageAs: 'magma_bin/*'

    output:
        tuple val(ancestry), path("${ancestry}.genes.annot"), emit: annot

    script:
        // MAGMA may not be redistributed, so the user's own binary (--magma_binary) is staged and copied in
        def files = (bims instanceof List ? bims : [bims]).join(' ')
        """
        cp ${magma_bin} ./magma && chmod u+x ./magma
        # MAGMA only accepts bare chromosome codes (22, not chr22)
        for f in ${files}; do awk '{c = \$1; sub(/^chr/, "", c); print \$2, c, \$4}' "\$f"; done > snp_loc.txt
        ./magma --annotate window=${params.magma_window} --snp-loc snp_loc.txt --gene-loc ${gene_loc} --out ${ancestry}
        """

    stub:
        """
        touch ${ancestry}.genes.annot
        """
}
