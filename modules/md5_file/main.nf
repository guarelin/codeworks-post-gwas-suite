// md5 of a file used in place (an existing local download), in md5sum format.
process MD5_FILE {
    tag "${f.name}"
    label 'process_single'

    input:
        tuple val(key), path(f)

    output:
        tuple val(key), path(f), path("${f.name}.md5"), emit: md5

    script:
        """
        md5sum '${f}' > '${f.name}.md5'
        """

    stub:
        """
        echo "d41d8cd98f00b204e9800998ecf8427e  ${f.name}" > '${f.name}.md5'
        """
}
