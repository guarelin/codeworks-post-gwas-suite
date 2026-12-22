// Remember where existing VCFs were found (--kg_vcf_dir), so later references runs into the same folder look there
// even when the flag is left out (and don't download them again).
process RECORD_VCF_DIRS {
    label 'process_single'
    publishDir "${params.outdir}/1kg_phase3_hg19/vcf", mode: 'copy', overwrite: true

    input:
        val dirs

    output:
        path 'local_vcf_dirs.txt'

    script:
        """
        printf '%s\\n' ${dirs.collect { "'" + it + "'" }.join(' ')} > local_vcf_dirs.txt
        """

    stub:
        """
        printf '%s\\n' ${dirs.collect { "'" + it + "'" }.join(' ')} > local_vcf_dirs.txt
        """
}
