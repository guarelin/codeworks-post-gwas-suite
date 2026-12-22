// Lifted panel chromosome -> clean, sorted hg38 bfile published to outdir/<subdir>/<name>.chr<chr>.* (the general
// form of KG_SORT_PANEL, which is kept as is so its -resume cache stays valid). Drops liftover placeholders and
// duplicate IDs, sorts by position (via .pgen, which --sort-vars requires).
process SORT_PANEL {
    tag "${subdir}.${chr}"
    label 'process_medium'
    publishDir "${params.outdir}/${subdir}", mode: params.publish_dir_mode, saveAs: { it.tokenize('/')[-1] }

    input:
        tuple val(subdir), val(name), val(chr), path(bfile)   // [bed, lifted bim, fam]

    output:
        tuple val(subdir), val(chr), path("out/${name}.chr${chr}.{bed,bim,fam}"), emit: bfile

    script:
        def prefix = bfile[0].toString().tokenize('/')[-1].replaceAll(/\.bed$/, '')
        """
        awk '\$2 ~ /^liftover_dropped_/ {print \$2}' ${prefix}.bim > dropped.txt
        plink2 --bfile ${prefix} --exclude dropped.txt --rm-dup exclude-all --sort-vars \\
            --threads ${task.cpus} --memory ${task.memory.toMega()} --make-pgen --out sorted
        mkdir -p out
        plink2 --pfile sorted --threads ${task.cpus} --memory ${task.memory.toMega()} --make-bed --out out/${name}.chr${chr}
        """

    stub:
        """
        mkdir -p out && touch out/${name}.chr${chr}.bed out/${name}.chr${chr}.bim out/${name}.chr${chr}.fam
        """
}
