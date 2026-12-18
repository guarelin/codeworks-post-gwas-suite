/*
 * HARMONIZE: any supported format and build -> GWAS-SSF on hg38, QC'd.
 *   TO_GWAS_SSF -> LIFTOVER_SUMSTATS (only when build != 38) -> QC_SUMSTATS
 * take:  (meta, sumstats) with meta = [analysis, format, build, n, ...] from the sumstats sheet
 *        chain: hg19 -> hg38 chain file (local or URL)
 * emit:  sumstats (meta, harmonized.tsv.gz), qc (meta, qc.json), liftover (meta, liftover.json)
 */
include { TO_GWAS_SSF }       from '../../modules/to_gwas_ssf'
include { LIFTOVER_SUMSTATS } from '../../modules/liftover_sumstats'
include { QC_SUMSTATS }       from '../../modules/qc_sumstats'

workflow HARMONIZE {
    take:
        sumstats   // channel: [meta, path]
        chain      // value channel: path

    main:
        TO_GWAS_SSF(sumstats)

        by_build = TO_GWAS_SSF.out.sumstats.branch { meta, f ->
            hg38: meta.build == '38'
            lift: true
        }
        LIFTOVER_SUMSTATS(by_build.lift, chain)

        QC_SUMSTATS(by_build.hg38.mix(LIFTOVER_SUMSTATS.out.sumstats))

    emit:
        sumstats = QC_SUMSTATS.out.sumstats
        qc       = QC_SUMSTATS.out.report
        liftover = LIFTOVER_SUMSTATS.out.report
}
