/*
 * MAGMA: gene analysis and competitive gene-set analysis.
 *   MAGMA_ANNOTATE   per ancestry: panel variants -> genes (NCBI38 gene locations, --magma_window)
 *   MAGMA_GENE_CHR   per (analysis, chromosome): sumstats matched to the panel, gene test with the panel as LD reference
 *   MAGMA_MERGE      per analysis: genes.out / genes.raw
 *   GMT_TO_MAGMA     per gene-set collection (Entrez GMT, e.g. MSigDB *.entrez.gmt)
 *   MAGMA_GENE_SET   per (analysis, collection)
 *   MAGMA_SUMMARY    per analysis: gene and gene-set tables with symbols and Bonferroni flags, summary JSON
 * The LD reference is the reference sheet's ld_panel (bfile), not MAGMA's own hg19 g1000 files: everything is hg38.
 * MAGMA's license forbids redistribution, so there is no MAGMA image: the user's binary (--magma_binary) is an input
 * and the processes run in the base image.
 * take:  sumstats   [meta, harmonized.tsv.gz]
 *        panels     [ancestry, chr, ld_format, [bed, bim, fam]]
 *        gene_loc   path (NCBI38.gene.loc)
 *        gene_sets  list of GMT files (may be empty: gene analysis only)
 *        magma_bin  path to the MAGMA executable (Linux x86-64, from https://github.com/cadeleeuw/MAGMA)
 */
include { MAGMA_ANNOTATE } from '../../modules/magma_annotate'
include { MAGMA_GENE_CHR } from '../../modules/magma_gene_chr'
include { MAGMA_MERGE }    from '../../modules/magma_merge'
include { GMT_TO_MAGMA }   from '../../modules/gmt_to_magma'
include { MAGMA_GENE_SET } from '../../modules/magma_gene_set'
include { MAGMA_SUMMARY }  from '../../modules/magma_summary'

workflow MAGMA {
    take:
        sumstats
        panels
        gene_loc
        gene_sets
        magma_bin

    main:
        loc = Channel.value(gene_loc)
        exe = Channel.value(magma_bin)
        // each distinct .bim once: a panel stored as one fileset for all chromosomes would otherwise appear per chromosome
        MAGMA_ANNOTATE(panels.map { a, c, fmt, files -> [a, files[1]] }.groupTuple().map { a, bims -> [a, bims.unique()] }, loc, exe)

        // [meta, sumstats, chr, [bed, bim, fam], annot] for every analysis x chromosome of its ancestry
        gene_in = sumstats.map { m, f -> [m.ancestry, m, f] }
            .combine(panels.map { a, c, fmt, files -> [a, c, files] }, by: 0)
            .combine(MAGMA_ANNOTATE.out.annot, by: 0)
            .map { a, m, f, c, files, annot -> [m, f, c, files, annot] }
        MAGMA_GENE_CHR(gene_in, exe)

        MAGMA_MERGE(MAGMA_GENE_CHR.out.batch.groupTuple(), exe)

        GMT_TO_MAGMA(Channel.fromList(gene_sets))
        MAGMA_GENE_SET(MAGMA_MERGE.out.genes.map { m, out, raw -> [m, raw] }.combine(GMT_TO_MAGMA.out.sets), exe)

        // every analysis gets a summary, with or without gene sets
        gsa = MAGMA_GENE_SET.out.gsa.groupTuple()
        no_sets = Channel.value(file("${projectDir}/assets/NO_FILE_GSA"))
        summary_in = gene_sets ?
            MAGMA_MERGE.out.genes.map { m, out, raw -> [m.analysis, m, out] }
                .join(gsa.map { m, files -> [m.analysis, files] })
                .map { k, m, out, files -> [m, out, files] } :
            MAGMA_MERGE.out.genes.map { m, out, raw -> [m, out] }.combine(no_sets)
        MAGMA_SUMMARY(summary_in, loc)

    emit:
        genes = MAGMA_MERGE.out.genes
        tables = MAGMA_SUMMARY.out.tables
}
