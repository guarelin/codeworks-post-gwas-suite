// All analyses' clumps and loci in one table each.
process COMPILE_RESULTS {
    label 'process_single'
    publishDir "${params.outdir}/clump/summary", mode: params.publish_dir_mode

    input:
        path merged_clumps
        path merged_loci

    output:
        path 'all_clumps.csv', emit: clumps
        path 'all_loci.csv', emit: loci

    script:
        """
        compile_results.py --clumps ${merged_clumps} --loci ${merged_loci}
        """

    stub:
        """
        echo "Lead_SNP,#CHROM,POS,P,MIN_POS,MAX_POS" > all_clumps.csv
        echo "Lead_SNP,#CHROM,POS,P,MIN_POS,MAX_POS" > all_loci.csv
        """
}
