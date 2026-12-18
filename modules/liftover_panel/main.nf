// Lift one LD panel .bim to hg38 without copying genotypes (bin/liftover_bim.py): the new .bim keeps every row in
// order and is staged next to the original .bed/.fam; variants that can't be lifted (or would break the sort order)
// stay in place with unusable alleles (N/.) and an ID of liftover_dropped_<row>.
process LIFTOVER_PANEL {
    tag "${key.tokenize('/')[-1]}"
    label 'process_medium'
    publishDir "${params.outdir}/references/liftover", mode: params.publish_dir_mode, pattern: '*.json'

    // The original .bim is staged under in/ (a symlink to the user's file: never write to it) and the lifted one is
    // written to lifted/ under the same file name. With stageAs, bim.name includes the in/ prefix, so the file name
    // is taken from the last path component. bin/liftover_bim.py also refuses to write over its input.
    input:
        tuple val(key), path(bim, stageAs: 'in/*')
        path chain

    output:
        tuple val(key), path("lifted/*.bim"), emit: bim
        path "*.liftover.json", emit: report

    script:
        def base = bim.toString().tokenize('/')[-1]
        def stem = base.replaceAll(/\.bim$/, '')
        """
        mkdir -p lifted
        liftover_bim.py \\
            --bim ${bim} --chain ${chain} \\
            --min-kept-fraction ${params.liftover_min_mapped_fraction} \\
            --out lifted/${base} --report ${stem}.liftover.json
        """

    stub:
        def base = bim.toString().tokenize('/')[-1]
        def stem = base.replaceAll(/\.bim$/, '')
        """
        mkdir -p lifted
        cp ${bim} lifted/${base}
        echo '{}' > ${stem}.liftover.json
        """
}
