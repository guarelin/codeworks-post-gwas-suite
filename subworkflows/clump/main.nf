/*
 * CLUMP: LD clumping per (analysis, chromosome) with plink2, merged into loci, locus plots and an optional
 * GWAS Catalog lookup. Ported from pmbb-nf-toolkit-plink2-clump @ b50b4d0 (docs/provenance.md); process names,
 * bin/ scripts and output layout are kept so fixes can move between the two.
 * Known loci: the GWAS Catalog (--gwas_catalog_lookup) and/or curated lists (reference sheet `known_loci`, hg38 TSVs)
 * are merged into one lookup table (MERGE_KNOWN_LOCI) so the ported lookup checks both; ADD_OVERLAP_PROVENANCE then
 * says which source matched (all_{clumps,loci}.known_overlap.csv), and REPLICATION_LOOKUP looks every known variant up
 * in each analysis' sumstats (known_loci/<analysis>.known_loci_replication.{tsv,json}).
 * take:  sumstats  [meta, harmonized.tsv.gz]  (rows the plan runs clump for)
 *        ld_ref    [analysis, chr, ld_format, [ld files]]  (the ancestry-matched panel per analysis x chromosome)
 *        curated   list of curated known-loci TSVs (may be empty)
 * emit:  clumps (all_clumps.csv), loci (all_loci.csv)
 */
include { MAKE_CLUMP_CHR_INPUT }      from '../../modules/make_clump_chr_input'
include { MAKE_MIN_P_TABLE }          from '../../modules/make_min_p_table'
include { CALL_PLINK_CLUMP }          from '../../modules/call_plink_clump'
include { COMPUTE_LD_FOR_CLUMP_SNPS } from '../../modules/compute_ld_for_clump_snps'
include { MERGE_CLUMP_RESULTS }       from '../../modules/merge_clump_results'
include { COMPILE_RESULTS }           from '../../modules/compile_results'
include { MAKE_LOCUS_PLOT as PLOT_LOCI }   from '../../modules/make_locus_plot'
include { MAKE_LOCUS_PLOT as PLOT_CLUMPS } from '../../modules/make_locus_plot'
include { DOWNLOAD_GWAS_CATALOG }     from '../../modules/download_gwas_catalog'
include { SPLIT_GWAS_CATALOG_ROWS }   from '../../modules/split_gwas_catalog_rows'
include { LOOKUP_CLUMPS_IN_CATALOG }  from '../../modules/lookup_clumps_in_catalog'
include { MERGE_KNOWN_LOCI }          from '../../modules/merge_known_loci'
include { ADD_OVERLAP_PROVENANCE }    from '../../modules/add_overlap_provenance'
include { REPLICATION_LOOKUP }        from '../../modules/replication_lookup'

// MIN_P from a <analysis>.<chr>.min_p.csv (rows ANALYSIS, CHR, MIN_P); 2 when it can't be read.
def readMinP(f) {
    def line = f.readLines().find { it.startsWith('MIN_P,') }
    try { return Double.parseDouble(line.split(',')[1]) } catch (Exception e) { return 2d }
}

workflow CLUMP {
    take:
        sumstats
        ld_ref
        curated

    main:
        // (analysis, chr, sumstats, ld_format, [ld files])
        inputs = sumstats.map { m, f -> [m.analysis, f] }
            .combine(ld_ref, by: 0)
            .map { a, f, c, fmt, files -> [a, c, f, fmt, files] }
        ld_by_chr = ld_ref.map { a, c, fmt, files -> [a, c, fmt, files] }

        MAKE_CLUMP_CHR_INPUT(inputs)

        // plink2 --clump fails when no variant passes clump_p1, so clump only chromosomes that have one
        to_clump = MAKE_CLUMP_CHR_INPUT.out.min_p
            .map { a, c, f -> [a, c, readMinP(f)] }
            .filter { a, c, p -> p < params.clump_p1 }
            .map { a, c, p -> [a, c] }
        MAKE_MIN_P_TABLE(MAKE_CLUMP_CHR_INPUT.out.min_p.map { it[2] }.collect())

        // (analysis, chr, clump input, extract file, ld_format, [ld files])
        clump_in = MAKE_CLUMP_CHR_INPUT.out.clump_input.join(to_clump, by: [0, 1]).join(ld_by_chr, by: [0, 1])
        CALL_PLINK_CLUMP(clump_in)

        COMPUTE_LD_FOR_CLUMP_SNPS(CALL_PLINK_CLUMP.out.clumps.map { a, c, cl, ex -> [a, c, cl] }.join(ld_by_chr, by: [0, 1]))

        // per analysis: (analysis, [chr], [clumps], [extract files], [variant maps])
        variant_maps = MAKE_CLUMP_CHR_INPUT.out.variant_map.map { a, c, f -> [a, f] }.groupTuple()
        MERGE_CLUMP_RESULTS(CALL_PLINK_CLUMP.out.clumps.groupTuple().join(variant_maps))

        COMPILE_RESULTS(
            MERGE_CLUMP_RESULTS.out.clumps.map { it[1] }.collect(),
            MERGE_CLUMP_RESULTS.out.loci.map { it[1] }.collect()
        )

        // plots use the clump input of the clumped chromosomes
        plot_sumstats = clump_in.map { a, c, s, ex, fmt, files -> [a, s] }.groupTuple()
        PLOT_LOCI(MERGE_CLUMP_RESULTS.out.loci.join(plot_sumstats), 'loci')
        PLOT_CLUMPS(MERGE_CLUMP_RESULTS.out.clumps.join(plot_sumstats), 'clumps')

        if (params.gwas_catalog_lookup || curated) {
            if (params.gwas_catalog_lookup) {
                catalog = params.gwas_catalog_file ?
                    Channel.value(file(params.gwas_catalog_file, checkIfExists: !params.gwas_catalog_file.toString().contains('://'))) :
                    DOWNLOAD_GWAS_CATALOG()
                split_catalog = SPLIT_GWAS_CATALOG_ROWS(catalog)
            } else {
                split_catalog = Channel.value(file("${projectDir}/assets/NO_FILE_CATALOG"))
            }
            MERGE_KNOWN_LOCI(split_catalog, curated ?: [file("${projectDir}/assets/NO_FILE_CURATED")])
            LOOKUP_CLUMPS_IN_CATALOG(MERGE_KNOWN_LOCI.out.table, COMPILE_RESULTS.out.clumps, COMPILE_RESULTS.out.loci)
            ADD_OVERLAP_PROVENANCE(LOOKUP_CLUMPS_IN_CATALOG.out.overlap)
            // every known variant looked up in each analysis' full sumstats, clumped or not
            REPLICATION_LOOKUP(sumstats.combine(MERGE_KNOWN_LOCI.out.table))
        }

    emit:
        clumps = COMPILE_RESULTS.out.clumps
        loci   = COMPILE_RESULTS.out.loci
}
