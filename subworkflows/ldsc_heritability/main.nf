/*
 * LDSC_HERITABILITY: SNP-heritability per sumstats with polyfun ldsc.py.
 *   LD scores per ancestry: computed from the LD panel (LDSC_PANEL_PLINK -> LDSC_COMPUTE_LD, per chromosome)
 *   or precomputed; either way merged into one reference (LDSC_MERGE_REF).
 *   Per sumstats: LDSC_PREP_SUMSTATS -> LDSC_H2; then LDSC_H2_SUMMARY over all of them.
 * take:  sumstats     [meta, harmonized.tsv.gz]  (only rows the plan runs ldsc_h2 for)
 *        panels       [ancestry, chr, ld_format, [ld files], hm3_bed | NO_FILE_HM3, keep | NO_FILE_KEEP]
 *        precomputed  [ancestry, [ld score files], [M files]]
 * emit:  table (ldsc_h2_results.tsv), ref ([ancestry, ldscore.parquet, M]) for rg / partitioned h2 later
 */
include { LDSC_PANEL_PLINK }   from '../../modules/ldsc_panel_plink'
include { LDSC_COMPUTE_LD }    from '../../modules/ldsc_compute_ld'
include { LDSC_MERGE_REF }     from '../../modules/ldsc_merge_ref'
include { LDSC_PREP_SUMSTATS } from '../../modules/ldsc_prep_sumstats'
include { LDSC_H2 }            from '../../modules/ldsc_h2'
include { LDSC_H2_SUMMARY }    from '../../modules/ldsc_h2_summary'

workflow LDSC_HERITABILITY {
    take:
        sumstats
        panels
        precomputed

    main:
        LDSC_PANEL_PLINK(panels)
        LDSC_COMPUTE_LD(LDSC_PANEL_PLINK.out.plink)
        LDSC_MERGE_REF(LDSC_COMPUTE_LD.out.ld.groupTuple().mix(precomputed))
        ref = LDSC_MERGE_REF.out.ref

        // pair each sumstats with its ancestry's reference: [meta, file, ldscore.parquet, M]
        LDSC_PREP_SUMSTATS(
            sumstats.map { m, f -> [m.ancestry, m, f] }.combine(ref, by: 0).map { a, m, f, ld, mm -> [m, f, ld, mm] })
        LDSC_H2(
            LDSC_PREP_SUMSTATS.out.sumstats.map { m, f -> [m.ancestry, m, f] }.combine(ref, by: 0).map { a, m, f, ld, mm -> [m, f, ld, mm] })

        meta_rows = LDSC_H2.out.log.map { m, l -> [m.analysis, m.trait_type, m.ancestry, m.pop_prev, m.n_cases, m.n_controls] }.collect(flat: false)
        LDSC_H2_SUMMARY(meta_rows, LDSC_H2.out.log.map { it[1] }.collect())

    emit:
        table = LDSC_H2_SUMMARY.out.table
        ref   = ref
}
