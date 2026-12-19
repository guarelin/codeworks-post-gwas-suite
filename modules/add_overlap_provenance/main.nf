// all_{clumps,loci}.known_overlap.csv: the catalog overlap tables plus which source matched (gwas_catalog,
// curated:<list>) and the curated loci hit (bin/add_overlap_provenance.py).
process ADD_OVERLAP_PROVENANCE {
    label 'process_single'
    publishDir "${params.outdir}/clump/summary", mode: params.publish_dir_mode

    input:
        path overlap

    output:
        path 'all_*.known_overlap.csv', emit: table

    script:
        """
        add_overlap_provenance.py --overlap ${(overlap instanceof List ? overlap : [overlap]).join(' ')}
        """

    stub:
        """
        touch all_clumps.known_overlap.csv all_loci.known_overlap.csv
        """
}
