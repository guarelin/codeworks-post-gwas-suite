// Per (ancestry, chromosome): the LD panel's SNPs used for LD scores. Biallelic A/C/G/T SNVs, MAF filter,
// optional HapMap3 BED (0-based, UCSC) and optional sample keep list, duplicate positions removed.
process LDSC_PANEL_PLINK {
    tag "${ancestry}.${chr}"
    label 'process_low'

    input:
        tuple val(ancestry), val(chr), val(ld_format), path(ld_files), path(hm3), path(keep)

    output:
        tuple val(ancestry), val(chr), path("${ancestry}.${chr}.{bed,bim,fam}"), emit: plink

    script:
        def prefix  = ld_files[0].toString().replaceAll(/\.(bed|pgen)$/, '')
        def use_hm3 = !hm3.name.startsWith('NO_FILE')
        def extract = use_hm3 ? '--extract bed0 hm3.bed' : ''
        def unzip = use_hm3 ? (hm3.name.endsWith('.gz') ? "zcat ${hm3} > hm3.bed" : "ln -s ${hm3} hm3.bed") : ''
        def keepArg = !keep.name.startsWith('NO_FILE') ? "--keep ${keep}" : ''
        """
        ${unzip}
        plink2 --${ld_format} ${prefix} \\
            --chr ${chr} \\
            --snps-only just-acgt --max-alleles 2 \\
            --maf ${params.ldsc_panel_maf} \\
            ${extract} ${keepArg} \\
            --set-all-var-ids '@:#:\$r:\$a' --new-id-max-allele-len 50 truncate \\
            --rm-dup exclude-all \\
            --threads ${task.cpus} --memory ${task.memory.toMega()} \\
            --make-bed --out ${ancestry}.${chr}
        """

    stub:
        """
        touch ${ancestry}.${chr}.bed ${ancestry}.${chr}.bim ${ancestry}.${chr}.fam
        """
}
