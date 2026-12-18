// Download one file into outdir/<subdir>, rejecting HTTP errors and (for BGZF) truncated or HTML downloads;
// writes <name>.md5 next to it (bin/download_checked.py).
process DOWNLOAD_CHECKED {
    tag "${name}"
    label 'process_single'
    publishDir "${params.outdir}/${subdir}", mode: params.publish_dir_mode
    maxForks 4

    input:
        tuple val(key), val(subdir), val(url), val(name), val(bgzf)

    output:
        tuple val(key), path("${name}"), path("${name}.md5"), emit: file

    script:
        """
        download_checked.py --url '${url}' --out '${name}' ${bgzf ? '--bgzf' : ''}
        """

    stub:
        """
        echo stub > '${name}'
        echo "d41d8cd98f00b204e9800998ecf8427e  ${name}" > '${name}.md5'
        """
}
