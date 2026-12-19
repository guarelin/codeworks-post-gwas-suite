// Per (population, chromosome): lifted 1000G PLINK files -> clean, sorted hg38 panel. Drops liftover placeholders
// (IDs liftover_dropped_*), removes any remaining duplicate IDs, optionally keeps SNVs only, re-sorts by position
// (plink2 --sort-vars needs a .pgen step) and writes the final bfile. Only this panel is published; the hg19
// intermediates stay in the work directory.
process KG_SORT_PANEL {
    tag "${pop}.${chr}"
    label 'process_medium'
    // outputs live in out/ (the inputs already use the final names); saveAs drops that subfolder when publishing
    publishDir "${params.outdir}/1kg_phase3_hg38/plink/${pop}", mode: params.publish_dir_mode, saveAs: { it.tokenize('/')[-1] }

    input:
        tuple val(pop), val(chr), path(bfile)   // [bed, lifted bim, fam], all named 1KG_<pop>.chr<chr>.*

    output:
        tuple val(pop), val(chr), path("out/1KG_${pop}.chr${chr}.{bed,bim,fam}"), emit: bfile

    script:
        def prefix = bfile[0].toString().tokenize('/')[-1].replaceAll(/\.bed$/, '')
        def snps = params.kg_snps_only ? '--snps-only just-acgt' : ''
        """
        awk '\$2 ~ /^liftover_dropped_/ {print \$2}' ${prefix}.bim > dropped.txt
        plink2 --bfile ${prefix} \\
            --exclude dropped.txt ${snps} \\
            --rm-dup exclude-all \\
            --sort-vars \\
            --threads ${task.cpus} --memory ${task.memory.toMega()} \\
            --make-pgen --out sorted
        mkdir -p out
        plink2 --pfile sorted \\
            --threads ${task.cpus} --memory ${task.memory.toMega()} \\
            --make-bed --out out/1KG_${pop}.chr${chr}
        """

    stub:
        """
        mkdir -p out
        touch out/1KG_${pop}.chr${chr}.bed out/1KG_${pop}.chr${chr}.bim out/1KG_${pop}.chr${chr}.fam
        """
}
