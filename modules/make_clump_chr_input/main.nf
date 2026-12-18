// Ported from pmbb-nf-toolkit-plink2-clump @ b50b4d0 (docs/provenance.md). Input is HARMONIZE output, so the
// GWAS-SSF column names are fixed here instead of being params.
// Per (analysis, chromosome): match the sumstats to the LD reference and write the clump input,
// the extract range file, the chromosome's minimum p-value and the lead-variant ID map.
process MAKE_CLUMP_CHR_INPUT {
    tag "${analysis}.${chr}"
    label 'process_medium'

    input:
        tuple val(analysis), val(chr), path(sumstats), val(ld_format), path(ld_files)

    output:
        tuple val(analysis), val(chr), path("${analysis}.${chr}.txt.gz"), path("${analysis}.${chr}.extract.txt"), emit: clump_input
        tuple val(analysis), val(chr), path("${analysis}.${chr}.min_p.csv"), emit: min_p
        tuple val(analysis), val(chr), path("${analysis}.${chr}.variant_map.csv.gz"), emit: variant_map

    script:
        // ld_files is (bed, bim, fam) or (pgen, pvar, psam): element 1 is the variant file
        """
        make_clump_input_by_chr.py \\
            --chr ${chr} \\
            --plink-bim ${ld_files[1]} --${ld_format} \\
            --analysis ${analysis} \\
            --sumstats ${sumstats} \\
            --chr-col chromosome \\
            --pos-col base_pair_location \\
            --id-col variant_id \\
            --p-col p_value \\
            --a1-col effect_allele \\
            --a2-col other_allele \\
            --p1thresh ${params.clump_p1} \\
            --p2thresh ${params.clump_p2} \\
            --kb-window ${params.clump_kb}
        """

    stub:
        // MIN_P 0 so the stub run goes on to clump every chromosome
        """
        echo -e "SNP\\tP\\tCHR\\tBP" | gzip > ${analysis}.${chr}.txt.gz
        touch ${analysis}.${chr}.extract.txt
        printf 'ANALYSIS,${analysis}\\nCHR,${chr}\\nMIN_P,0\\n' > ${analysis}.${chr}.min_p.csv
        echo "ID_SUMSTATS,ID_REF_PANEL" | gzip > ${analysis}.${chr}.variant_map.csv.gz
        """
}
