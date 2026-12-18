// Download the GWAS Catalog associations file (used only when gwas_catalog_file is not set).
process DOWNLOAD_GWAS_CATALOG {
    label 'process_single'

    output:
        path 'gwas_catalog_associations.zip'

    script:
        """
        python3 -c "import urllib.request, sys; urllib.request.urlretrieve(sys.argv[1], 'gwas_catalog_associations.zip')" '${params.gwas_catalog_url}'
        """

    stub:
        """
        touch gwas_catalog_associations.zip
        """
}
