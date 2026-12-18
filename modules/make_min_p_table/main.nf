// One table of the minimum p-value per analysis and chromosome, and whether it was clumped.
process MAKE_MIN_P_TABLE {
    label 'process_single'
    publishDir "${params.outdir}/clump/summary", mode: params.publish_dir_mode

    input:
        path min_p_files

    output:
        path 'all_analysis_chr_min_pvals.csv'

    script:
        """
        make_min_p_table.py --min-p-files ${min_p_files} --p1 ${params.clump_p1}
        """

    stub:
        """
        touch all_analysis_chr_min_pvals.csv
        """
}
