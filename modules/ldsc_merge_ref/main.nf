// Per ancestry: one LD score reference (all chromosomes) for ldsc.py --ref-ld / --w-ld.
process LDSC_MERGE_REF {
    tag "${ancestry}"
    label 'process_low'
    publishDir "${params.outdir}/ldsc/reference", mode: params.publish_dir_mode, pattern: '*.json'

    input:
        tuple val(ancestry), path(ld, stageAs: 'ld/*'), path(m, stageAs: 'm/*')

    output:
        tuple val(ancestry), path("${ancestry}.ref.l2.ldscore.parquet"), path("${ancestry}.ref.l2.M"), emit: ref
        path "${ancestry}.ref.json", emit: report

    script:
        // a single staged file arrives as a Path, not a List: wrap before using list methods
        def lds = ld instanceof List ? ld : [ld]
        def mArg = (m instanceof List ? m : [m]).findAll { !it.toString().tokenize('/')[-1].startsWith('NO_FILE') }
        """
        ldsc_merge_ref.py --ld ${lds.join(' ')} ${mArg ? '--m ' + mArg.join(' ') : ''} --out ${ancestry}.ref
        """

    stub:
        """
        touch ${ancestry}.ref.l2.ldscore.parquet
        echo 100 > ${ancestry}.ref.l2.M
        echo '{}' > ${ancestry}.ref.json
        """
}
