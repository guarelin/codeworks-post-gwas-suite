// Per (super-population, chromosome): 1000 Genomes VCF -> PLINK bfile. Biallelic SNVs and indels, MAF filter in
// the population, IDs chr:pos:ref:alt, duplicates removed. hg19: post-gwas-suite lifts only the .bim when used.
process KG_VCF_TO_BFILE {
    tag "${pop}.${chr}"
    label 'process_medium'
    publishDir "${params.outdir}/1kg_phase3_hg19/plink/${pop}", mode: params.publish_dir_mode

    input:
        tuple val(chr), path(vcf), val(pop), path(keep)

    output:
        tuple val(pop), val(chr), path("1KG_${pop}.chr${chr}.{bed,bim,fam}"), emit: bfile

    script:
        """
        plink2 --vcf ${vcf} \\
            --keep ${keep} \\
            --max-alleles 2 --maf ${params.kg_maf} \\
            --set-all-var-ids '@:#:\$r:\$a' --new-id-max-allele-len 50 truncate \\
            --rm-dup exclude-all \\
            --threads ${task.cpus} --memory ${task.memory.toMega()} \\
            --make-bed --out 1KG_${pop}.chr${chr}
        """

    stub:
        """
        touch 1KG_${pop}.chr${chr}.bed 1KG_${pop}.chr${chr}.bim 1KG_${pop}.chr${chr}.fam
        """
}

// chrX: plink2 needs sample sexes to import it (male genotypes are haploid outside the PARs), and the
// pseudo-autosomal regions are split out (--split-par b37, hg19) as chromosome XY. Kept separate from
// KG_VCF_TO_BFILE so the autosome tasks' inputs, and their -resume cache, don't change.
process KG_VCF_TO_BFILE_X {
    tag "${pop}.${chr}"
    label 'process_medium'
    publishDir "${params.outdir}/1kg_phase3_hg19/plink/${pop}", mode: params.publish_dir_mode

    input:
        tuple val(chr), path(vcf), val(pop), path(keep)
        path sex

    output:
        tuple val(pop), val(chr), path("1KG_${pop}.chr${chr}.{bed,bim,fam}"), emit: bfile

    script:
        """
        plink2 --vcf ${vcf} \\
            --keep ${keep} --update-sex ${sex} --split-par b37 \\
            --max-alleles 2 --maf ${params.kg_maf} \\
            --set-all-var-ids '@:#:\$r:\$a' --new-id-max-allele-len 50 truncate \\
            --rm-dup exclude-all \\
            --threads ${task.cpus} --memory ${task.memory.toMega()} \\
            --make-bed --out 1KG_${pop}.chr${chr}
        """

    stub:
        """
        touch 1KG_${pop}.chr${chr}.bed 1KG_${pop}.chr${chr}.bim 1KG_${pop}.chr${chr}.fam
        """
}
