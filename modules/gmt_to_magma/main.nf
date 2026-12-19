// GMT gene-set collection (Entrez IDs) -> MAGMA --set-annot file (bin/gmt_to_magma.py).
process GMT_TO_MAGMA {
    tag "${gmt.baseName}"
    label 'process_single'

    input:
        path gmt

    output:
        tuple val(collection), path("${collection}.sets"), emit: sets

    script:
        collection = gmt.name.replaceAll(/\.gmt$/, '').replaceAll(/[^A-Za-z0-9_.-]/, '_')
        """
        gmt_to_magma.py --gmt ${gmt} --out ${collection}.sets
        """

    stub:
        collection = gmt.name.replaceAll(/\.gmt$/, '').replaceAll(/[^A-Za-z0-9_.-]/, '_')
        """
        touch ${collection}.sets
        """
}
