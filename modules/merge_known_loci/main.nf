// GWAS Catalog (optional) + curated known-loci lists -> one lookup table in the catalog's layout; curated rows
// carry curated:<list>:<locus> as their study accession (bin/merge_known_loci.py).
process MERGE_KNOWN_LOCI {
    label 'process_low'

    input:
        path catalog            // split catalog, or NO_FILE_CATALOG
        path curated, stageAs: 'curated/*'

    output:
        path 'known_loci_lookup.tsv.gz', emit: table

    script:
        def cat = catalog.name.startsWith('NO_FILE') ? '' : "--catalog ${catalog}"
        // a single staged file arrives as a Path, not a List: wrap before using list methods
        def cur = (curated instanceof List ? curated : [curated]).findAll { !it.toString().tokenize('/')[-1].startsWith('NO_FILE') }
        """
        merge_known_loci.py ${cat} ${cur ? '--curated ' + cur.join(' ') : ''} --out known_loci_lookup.tsv.gz
        """

    stub:
        """
        touch known_loci_lookup.tsv.gz
        """
}
