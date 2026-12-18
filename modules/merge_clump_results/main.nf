// Merge the per-chromosome clumps of one analysis into clumps and loci tables.
process MERGE_CLUMP_RESULTS {
    tag "${analysis}"
    label 'process_low'
    publishDir "${params.outdir}/clump/Results", mode: params.publish_dir_mode

    input:
        tuple val(analysis), val(chr_list), path(clump_files), path(extract_files), path(variant_maps)

    output:
        tuple val(analysis), path("${analysis}.clumps.csv"), emit: clumps
        tuple val(analysis), path("${analysis}.loci.csv"), emit: loci

    script:
        """
        merge_clump_results.py \\
            --clumps ${clump_files} \\
            --extract-files ${extract_files} \\
            --analysis ${analysis} \\
            --variant-ids ${variant_maps}
        """

    stub:
        """
        echo "Lead_SNP,#CHROM,POS,P,MIN_POS,MAX_POS" > ${analysis}.clumps.csv
        echo "Lead_SNP,#CHROM,POS,P,MIN_POS,MAX_POS" > ${analysis}.loci.csv
        """
}
