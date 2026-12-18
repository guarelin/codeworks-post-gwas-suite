// Keep genome-wide significant catalog rows and split multi-trait rows (one row per EFO trait).
process SPLIT_GWAS_CATALOG_ROWS {
    label 'process_medium'

    input:
        path gwas_catalog

    output:
        path 'gwas_catalog_processed_with_split_rows.tsv.gz'

    script:
        """
        split_gwas_catalog_rows.py ${gwas_catalog}
        """

    stub:
        """
        touch gwas_catalog_processed_with_split_rows.tsv.gz
        """
}
