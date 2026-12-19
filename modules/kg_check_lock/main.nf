// Compare this run's md5s with checksums.md5 from a previous run (the lock: in --kg_vcf_dir or this references dir's
// 1kg_phase3_hg19/vcf/) and fail on any difference; write checksums.md5 there for the next run.
process KG_CHECK_LOCK {
    label 'process_single'
    // always copied: hard-linking over the previous lock (also this task's input) fails
    publishDir "${params.outdir}/1kg_phase3_hg19/vcf", mode: 'copy', overwrite: true

    input:
        path md5s, stageAs: 'md5/*'
        path lock

    output:
        path 'checksums.md5', emit: lock

    script:
        def lockArg = lock.name.startsWith('NO_FILE') ? '' : lock
        """
        cat md5/*.md5 | sort -k2,2 > new.md5
        if [[ -n "${lockArg}" ]]; then
            join -1 2 -2 2 <(sort -k2,2 ${lockArg}) new.md5 | awk '\$2 != \$3 {print "md5 changed since the lock: " \$1; bad=1} END {exit bad}'
            sort -k2,2 -u new.md5 ${lockArg} > checksums.md5     # keep lock entries for files not seen this run
        else
            mv new.md5 checksums.md5
        fi
        """

    stub:
        """
        cat md5/*.md5 | sort -k2,2 > checksums.md5
        """
}
