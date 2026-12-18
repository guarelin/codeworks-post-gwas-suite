/*
 * LDSC: SNP-heritability and genetic correlation with polyfun ldsc.py.
 *   LD scores per ancestry: computed from the LD panel (LDSC_PANEL_PLINK -> LDSC_COMPUTE_LD, per chromosome)
 *   or precomputed; either way merged into one reference (LDSC_MERGE_REF).
 *   Per sumstats: LDSC_PREP_SUMSTATS (shared by h2 and rg).
 *   h2: LDSC_H2 per sumstats in h2_set -> LDSC_H2_SUMMARY.
 *   rg: LDSC_RG per job (focal vs others, same ancestry) -> LDSC_RG_SUMMARY.
 * take:  sumstats     [meta, harmonized.tsv.gz]  (rows that run ldsc_h2 and/or ldsc_rg)
 *        panels       [ancestry, chr, ld_format, [ld files], hm3_bed | NO_FILE_HM3, keep | NO_FILE_KEEP]
 *        precomputed  [ancestry, [ld score files], [M files]]
 *        h2_set       list of analysis names to run h2 for
 *        rg_jobs      [ancestry, focal, [focal, other1, other2, ...]]
 * emit:  h2 (ldsc_h2_results.tsv), rg (ldsc_rg_results.tsv), ref ([ancestry, ldscore.parquet, M])
 */
include { LDSC_PANEL_PLINK }   from '../../modules/ldsc_panel_plink'
include { LDSC_COMPUTE_LD }    from '../../modules/ldsc_compute_ld'
include { LDSC_MERGE_REF }     from '../../modules/ldsc_merge_ref'
include { LDSC_PREP_SUMSTATS } from '../../modules/ldsc_prep_sumstats'
include { LDSC_H2 }            from '../../modules/ldsc_h2'
include { LDSC_H2_SUMMARY }    from '../../modules/ldsc_h2_summary'
include { LDSC_RG }            from '../../modules/ldsc_rg'
include { LDSC_RG_SUMMARY }    from '../../modules/ldsc_rg_summary'

workflow LDSC {
    take:
        sumstats
        panels
        precomputed
        h2_set
        rg_jobs

    main:
        LDSC_PANEL_PLINK(panels)
        LDSC_COMPUTE_LD(LDSC_PANEL_PLINK.out.plink)
        LDSC_MERGE_REF(LDSC_COMPUTE_LD.out.ld.groupTuple().mix(precomputed))
        ref = LDSC_MERGE_REF.out.ref

        // pair each sumstats with its ancestry's reference: [meta, file, ldscore.parquet, M]
        LDSC_PREP_SUMSTATS(
            sumstats.map { m, f -> [m.ancestry, m, f] }.combine(ref, by: 0).map { a, m, f, ld, mm -> [m, f, ld, mm] })
        prepped = LDSC_PREP_SUMSTATS.out.sumstats

        // ── h2 ───────────────────────────────────────────────────────────────
        LDSC_H2(
            prepped.filter { m, f -> m.analysis in h2_set }
                .map { m, f -> [m.ancestry, m, f] }.combine(ref, by: 0).map { a, m, f, ld, mm -> [m, f, ld, mm] })
        h2_meta = LDSC_H2.out.log.map { m, l -> [m.analysis, m.trait_type, m.ancestry, m.pop_prev, m.n_cases, m.n_controls] }.collect(flat: false)
        LDSC_H2_SUMMARY(h2_meta, LDSC_H2.out.log.map { it[1] }.collect())

        // ── rg ───────────────────────────────────────────────────────────────
        // all prepped files as one value: [[analysis, file], ...]; each job picks the files it names
        prepped_all = prepped.map { m, f -> [m.analysis, f] }.collect(flat: false).map { [it] }
        rg_in = rg_jobs
            .combine(prepped_all)
            .map { anc, focal, names, pairs -> [anc, focal, names, names.collect { n -> pairs.find { it[0] == n }[1] }] }
            .combine(ref, by: 0)
            .map { anc, focal, names, files, ld, mm -> [focal, names, files, ld, mm] }
        LDSC_RG(rg_in)
        rg_meta = prepped.map { m, f -> [m.analysis, m.ancestry] }.collect(flat: false)
        LDSC_RG_SUMMARY(rg_meta, LDSC_RG.out.log.collect())

    emit:
        h2  = LDSC_H2_SUMMARY.out.table
        rg  = LDSC_RG_SUMMARY.out.table
        ref = ref
}
