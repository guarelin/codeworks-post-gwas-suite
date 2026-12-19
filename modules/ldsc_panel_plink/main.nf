// Per (ancestry, chromosome): the LD panel's SNPs used for LD scores. Biallelic A/C/G/T SNVs, MAF filter,
// optional SNP list (hm3_snps, a BED-like chrom/start/end/rsid[/A1/A2] file whose coordinate convention is worked out
// from the data by bin/hm3_extract.py) and optional sample keep list, duplicate positions removed.
process LDSC_PANEL_PLINK {
    tag "${ancestry}.${chr}"
    label 'process_low'
    publishDir "${params.outdir}/ldsc/reference/hm3", mode: params.publish_dir_mode, pattern: '*.json'

    input:
        tuple val(ancestry), val(chr), val(ld_format), path(ld_files), path(hm3), path(keep)

    output:
        tuple val(ancestry), val(chr), path("${ancestry}.${chr}.{bed,bim,fam}"), emit: plink
        path "*.hm3_extract.json", optional: true, emit: report

    script:
        def prefix  = ld_files[0].toString().replaceAll(/\.(bed|pgen)$/, '')
        def use_hm3 = !hm3.name.startsWith('NO_FILE')
        def extract = use_hm3 ? '--extract bed1 hm3.bed1' : ''
        def bim = ld_files[1]
        def unzip = use_hm3 ? "hm3_extract.py --list ${hm3} --bim ${bim} --chr ${chr} --out hm3.bed1 --report ${ancestry}.${chr}.hm3_extract.json" : ''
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
