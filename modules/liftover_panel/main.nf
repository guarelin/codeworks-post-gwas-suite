// Lift one LD panel .bim to hg38 without copying genotypes (bin/liftover_bim.py): the new .bim keeps every row in
// order and is staged next to the original .bed/.fam; variants that can't be lifted (or would break the sort order)
// stay in place with unusable alleles (N/.) and an ID of liftover_dropped_<row>.
process LIFTOVER_PANEL {
    tag "${bim.baseName}"
    label 'process_medium'
    publishDir "${params.outdir}/references/liftover", mode: params.publish_dir_mode, pattern: '*.json'

    input:
        tuple val(key), path(bim, stageAs: 'in/*')
        path chain

    output:
        tuple val(key), path("${bim.name}"), emit: bim
        path "${bim.baseName}.liftover.json", emit: report

    script:
        """
        liftover_bim.py \\
            --bim ${bim} --chain ${chain} \\
            --min-kept-fraction ${params.liftover_min_mapped_fraction} \\
            --out ${bim.name} --report ${bim.baseName}.liftover.json
        """

    stub:
        """
        cp ${bim} ${bim.name}
        echo '{}' > ${bim.baseName}.liftover.json
        """
}
