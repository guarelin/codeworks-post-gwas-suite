// Per analysis: merge the per-chromosome batches into one gene result (magma --merge).
process MAGMA_MERGE {
    tag "${meta.analysis}"
    label 'process_low'
    publishDir "${params.outdir}/magma/genes", mode: params.publish_dir_mode

    input:
        tuple val(meta), path(outs, stageAs: 'b/*'), path(raws, stageAs: 'b/*')
        path magma_bin, stageAs: 'magma_bin/*'

    output:
        tuple val(meta), path("${meta.analysis}.genes.out"), path("${meta.analysis}.genes.raw"), emit: genes

    script:
        // MAGMA may not be redistributed, so the user's own binary (--magma_binary) is staged and copied in
        """
        cp ${magma_bin} ./magma && chmod u+x ./magma
        # empty batches (no SNPs or genes on that chromosome) would stop --merge
        mkdir -p m
        for f in b/*; do
            if [[ \$(wc -l < "\$f") -ge 2 ]]; then ln -s "\$PWD/\$f" m/; fi
        done
        ./magma --merge m/results --out ${meta.analysis}
        """

    stub:
        """
        printf 'GENE CHR START STOP NSNPS NPARAM N ZSTAT P\\n' > ${meta.analysis}.genes.out
        touch ${meta.analysis}.genes.raw
        """
}
