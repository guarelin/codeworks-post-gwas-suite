// Flag clumps and loci whose lead variant or span overlaps known GWAS Catalog associations.
process LOOKUP_CLUMPS_IN_CATALOG {
    label 'process_low'
    publishDir "${params.outdir}/clump/summary", mode: params.publish_dir_mode

    input:
        path gwas_catalog_processed
        path clump_summary_file
        path loci_summary_file

    output:
        path 'all_{clumps,loci}.gwas_catalog_overlap.csv', emit: overlap
        path 'gwas_catalog_{clumps,loci}_lookup_count_summary.txt', emit: summary

    script:
        // a list (config) or a comma-separated string (command line)
        def toi = params.traits_of_interest ?: []
        def traits = (toi instanceof Collection ? toi : toi.toString().split(',')*.trim().findAll { it }).collect { "'" + it.toString().replace("'", "'\\''") + "'" }.join(' ')
        """
        lookup_clumps_in_catalog.py \\
            --gwas ${gwas_catalog_processed} \\
            --clumps ${clump_summary_file} \\
            --loci ${loci_summary_file} \\
            --traits ${traits}
        """

    stub:
        """
        touch all_clumps.gwas_catalog_overlap.csv all_loci.gwas_catalog_overlap.csv
        touch gwas_catalog_clumps_lookup_count_summary.txt gwas_catalog_loci_lookup_count_summary.txt
        """
}
