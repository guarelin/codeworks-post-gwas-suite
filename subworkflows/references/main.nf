/*
 * REFERENCES (--mode references): build reference files from clean public sources and write reference_sheet.csv
 * for the analysis mode. outdir is the references directory.
 *
 * Recipes (--references_recipes): kg_phase3, magma_gene_loc, magma_g1000, msigdb.
 *
 * kg_phase3 (1000 Genomes phase 3, hg19 VCFs -> hg38 PLINK panels):
 *   KG_RESOLVE_FILES     file names from the server index (chrX's version tag differs from the autosomes')
 *   local or download    a VCF + .tbi already in --kg_vcf_dir is used in place when both are complete BGZF files
 *                        (MD5_FILE); anything missing or broken is downloaded and checked (DOWNLOAD_CHECKED)
 *   KG_CHECK_LOCK        md5s vs checksums.md5 from a previous run (in --kg_vcf_dir), fail on any change
 *   KG_POP_KEEP          sample lists per super-population from the panel file
 *   KG_VCF_TO_BFILE      per (population, chromosome) PLINK bfiles; chrX via KG_VCF_TO_BFILE_X with sexes from the
 *                        panel file (KG_SEX_FILE) and the PARs split out
 *   LIFTOVER_PANEL       hg19 .bim -> hg38 (same rows; unliftable or colliding variants marked as placeholders)
 *   KG_SORT_PANEL        drop placeholders and duplicates, sort, write the published hg38 bfile
 *   WRITE_REFERENCE_SHEET  ld_panel rows (build 38)
 * The hg19 PLINK files are work-directory intermediates, never published.
 *
 * magma_gene_loc  NCBI38.gene.loc from the MAGMA GitHub repo (auxiliary/) -> magma/; reference sheet magma_gene_loc.
 * magma_g1000     MAGMA's own 1000G LD reference per population (Zenodo; PLINK bfile + .synonyms, hg19, rsIDs): unpacked
 *                 (work dir only), split by chromosome, .bim lifted, deduplicated and sorted -> magma/g1000_hg38/<POP>/
 *                 g1000_<pop>.chr<chr>.* (hg38; rsIDs kept); magma_g1000 rows. MAGMA uses it with --magma_panel magma_g1000.
 * msigdb          MSigDB Entrez GMTs (--msigdb_collections) from the Broad release directory -> msigdb/. MSigDB may ask
 *                 for a (free) login: a failed download is skipped with a warning; download by hand into msigdb/.
 */
include { KG_RESOLVE_FILES }      from '../../modules/kg_resolve_files'
include { DOWNLOAD_CHECKED }      from '../../modules/download_checked'
include { DOWNLOAD_CHECKED as DOWNLOAD_MAGMA }  from '../../modules/download_checked'
include { DOWNLOAD_CHECKED as DOWNLOAD_MSIGDB } from '../../modules/download_checked'
include { UNZIP_FLAT }            from '../../modules/unzip_flat'
include { RECORD_VCF_DIRS }       from '../../modules/record_vcf_dirs'
include { SPLIT_BFILE_CHR }       from '../../modules/split_bfile_chr'
include { LIFTOVER_PANEL as LIFTOVER_G1000 } from '../../modules/liftover_panel'
include { SORT_PANEL }            from '../../modules/sort_panel'
include { MD5_FILE }              from '../../modules/md5_file'
include { KG_CHECK_LOCK }         from '../../modules/kg_check_lock'
include { KG_POP_KEEP }           from '../../modules/kg_pop_keep'
include { KG_VCF_TO_BFILE; KG_VCF_TO_BFILE_X } from '../../modules/kg_vcf_to_bfile'
include { KG_SEX_FILE }           from '../../modules/kg_sex_file'
include { LIFTOVER_PANEL }        from '../../modules/liftover_panel'
include { KG_SORT_PANEL }         from '../../modules/kg_sort_panel'
include { WRITE_REFERENCE_SHEET } from '../../modules/write_reference_sheet'

// Complete BGZF file: gzip magic with the extra-field flag, and the 28-byte BGZF end-of-file block.
def paramValues(x) {
    return (x instanceof Collection ? x : x.toString().split(',')).collect { it.toString().trim() }.findAll { it }
}

def isBgzf(f) {
    if (!f || !f.exists() || f.size() < 28) return false
    def raf = new RandomAccessFile(f.toFile(), 'r')
    try {
        def head = new byte[4]; raf.readFully(head)
        raf.seek(f.size() - 28)
        def tail = new byte[28]; raf.readFully(tail)
        def eof = '1f8b08040000000000ff0600424302001b0003000000000000000000'.decodeHex()
        return (head[0] & 0xff) == 0x1f && (head[1] & 0xff) == 0x8b && (head[2] & 0xff) == 0x08 && (head[3] & 4) != 0 && tail == eof
    } finally {
        raf.close()
    }
}

// A usable local copy of one chromosome's VCF in any of `dirs`: the resolved name first, else any
// ALL.chr<c>.*genotypes.vcf.gz (newest name first). Both the VCF and its .tbi must be complete BGZF files.
def localVcf(List dirs, String chr, String name) {
    def candidates = dirs.collectMany { d -> [file("${d}/${name}")] + files("${d}/ALL.chr${chr}.*genotypes.vcf.gz").sort { it.name }.reverse() }
    def hit = candidates.find { isBgzf(it) && isBgzf(file("${it}.tbi")) }
    if (hit && hit.name != name) log.warn "references: using local ${hit.name} for chr${chr} (server has ${name})"
    return hit
}

workflow REFERENCES {
    main:
        def chrs = (params.references_chromosomes instanceof Collection ? params.references_chromosomes :
                    params.references_chromosomes.toString().split(',')).collect { it.toString().trim() }
        def pops = (params.kg_populations instanceof Collection ? params.kg_populations :
                    params.kg_populations.toString().split(',')).collect { it.toString().trim().toUpperCase() }
        def recipes = (params.references_recipes instanceof Collection ? params.references_recipes :
                       params.references_recipes.toString().split(',')).collect { it.toString().trim() }
        def unknown = recipes - ['kg_phase3', 'magma_gene_loc', 'magma_g1000', 'msigdb']
        if (unknown) error "--references_recipes: unknown ${unknown}"
        def outdir = file(params.outdir).toAbsolutePath()
        def sheet_rows = []
        ready = Channel.empty()
        chain = Channel.value(file(params.chain_hg19_to_hg38, checkIfExists: !params.chain_hg19_to_hg38.toString().contains('://')))

        def index = params.kg_index_html ? file(params.kg_index_html, checkIfExists: true) : file("${projectDir}/assets/NO_FILE_INDEX")
        // where existing VCFs are looked for: --kg_vcf_dir, any directory a previous run recorded (local_vcf_dirs.txt),
        // then this references dir's own downloads
        def ownDir = "${params.outdir}/1kg_phase3_hg19/vcf"
        def recorded = file("${ownDir}/local_vcf_dirs.txt").exists() ?
            file("${ownDir}/local_vcf_dirs.txt").readLines()*.trim().findAll { it } : []
        def externalDirs = ([params.kg_vcf_dir] + recorded).findAll { it }.collect { file(it.toString()).toAbsolutePath().toString() }.unique()
        def vcfDirs = externalDirs + [ownDir]
        def lockFile = vcfDirs.collect { file("${it}/checksums.md5") }.find { it.exists() } ?: file("${projectDir}/assets/NO_FILE_LOCK")

        if ('kg_phase3' in recipes) {
        if (externalDirs) {
            log.info "references: looking for existing 1000G VCFs in ${externalDirs.join(', ')}"
            RECORD_VCF_DIRS(externalDirs)
        }
        KG_RESOLVE_FILES(chrs, index)
        resolved = KG_RESOLVE_FILES.out.files.splitCsv(header: true, sep: '\t')
            .map { r -> [r, localVcf(vcfDirs, r.chr, r.file)] }
            .branch { local: it[1] != null; download: true }

        // downloads: missing/broken VCFs and their indexes, plus the sample panel
        panel_url = params.kg_base_url.replaceAll('/*$', '/') + 'integrated_call_samples_v3.20130502.ALL.panel'
        to_download = resolved.download
            .flatMap { r, none -> [[r.chr, 'vcf', r.url, r.file, true], [r.chr, 'tbi', r.tbi_url, r.file + '.tbi', true]] }
            .mix(Channel.of(['panel', 'panel', panel_url, 'integrated_call_samples_v3.20130502.ALL.panel', false]))
            .map { c, kind, url, name, bgzf -> ["${c}:${kind}", '1kg_phase3_hg19/vcf', url, name, bgzf] }
        DOWNLOAD_CHECKED(to_download)
        got = DOWNLOAD_CHECKED.out.file.branch {
            vcf: it[0].endsWith(':vcf')
            panel: it[0] == 'panel:panel'
            other: true
        }

        MD5_FILE(resolved.local.map { r, f -> [r.chr, f] })
        vcfs = got.vcf.map { k, f, m -> [k.tokenize(':')[0], f, m] }.mix(MD5_FILE.out.md5)    // [chr, vcf, md5]

        KG_CHECK_LOCK(vcfs.map { it[2] }.mix(got.other.map { it[2] }).collect(), lockFile)

        KG_POP_KEEP(got.panel.map { it[1] }, pops)
        keeps = KG_POP_KEEP.out.keep.flatten().map { f -> [f.baseName, f] }                    // [pop, samples]

        to_convert = vcfs.map { c, f, m -> [c, f] }.combine(keeps).branch { x: it[0] == 'X'; auto: true }
        KG_VCF_TO_BFILE(to_convert.auto)
        KG_SEX_FILE(got.panel.map { it[1] })
        KG_VCF_TO_BFILE_X(to_convert.x, KG_SEX_FILE.out.sex.first())   // value channel: reused for every population
        hg19 = KG_VCF_TO_BFILE.out.bfile.mix(KG_VCF_TO_BFILE_X.out.bfile)        // [pop, chr, [bed, bim, fam]]

        // lift each .bim to hg38, then drop placeholders/duplicates and sort into the published panel
        LIFTOVER_PANEL(hg19.map { p, c, files -> ["${p}:${c}", files[1]] }, chain)
        KG_SORT_PANEL(
            hg19.map { p, c, files -> ["${p}:${c}", p, c, files] }
                .join(LIFTOVER_PANEL.out.bim)
                .map { k, p, c, files, bim -> [p, c, [files[0], bim, files[2]]] })
        ready = ready.mix(KG_SORT_PANEL.out.bfile.map { 'kg' })
        sheet_rows += pops.collect { p -> ['ld_panel', "${outdir}/1kg_phase3_hg38/plink/${p}/1KG_${p}.chr{chr}", '38', p, 'bfile'] }
        }

        // ── MAGMA gene locations (hg38) and MAGMA's own 1000G LD reference (hg19) ─────────────────────────────────
        magma_dl = Channel.empty()
        if ('magma_gene_loc' in recipes) {
            magma_dl = magma_dl.mix(Channel.of(['gene_loc', 'magma', params.magma_gene_loc_url, 'NCBI38.gene.loc', false]))
            sheet_rows << ['magma_gene_loc', "${outdir}/magma/NCBI38.gene.loc", '38', 'ALL', '']
        }
        if ('magma_g1000' in recipes) {
            def g1000_pops = paramValues(params.magma_g1000_populations).collect { it.toLowerCase() }
            magma_dl = magma_dl.mix(Channel.fromList(g1000_pops.collect { p ->
                ["g1000:${p}", 'magma/g1000_zip', params.magma_g1000_url.replace('{pop}', p), "g1000_${p}.zip", false] }))
            sheet_rows += g1000_pops.collect { p -> ['magma_g1000', "${outdir}/magma/g1000_hg38/${p.toUpperCase()}/g1000_${p}.chr{chr}", '38', p.toUpperCase(), 'bfile'] }
        }
        DOWNLOAD_MAGMA(magma_dl)
        // g1000: unpack (not published) -> per chromosome -> lift .bim -> sort -> published hg38 panel
        UNZIP_FLAT(DOWNLOAD_MAGMA.out.file.filter { it[0].startsWith('g1000:') }.map { k, f, m -> [k, '', f] })
        g1000_bfile = UNZIP_FLAT.out.files.map { k, files ->
            def pop = k.tokenize(':')[1]
            def f = files instanceof List ? files : [files]
            [k, "g1000_${pop}", ['.bed', '.bim', '.fam'].collect { ext -> f.find { it.name.endsWith(ext) } }]
        }
        SPLIT_BFILE_CHR(g1000_bfile.combine(Channel.fromList(chrs)).map { k, name, bf, c -> [k, name, c, bf] })
        LIFTOVER_G1000(SPLIT_BFILE_CHR.out.bfile.map { k, c, bf -> ["${k}:${c}", bf[1]] }, chain)
        SORT_PANEL(SPLIT_BFILE_CHR.out.bfile.map { k, c, bf -> ["${k}:${c}", k, c, bf] }
            .join(LIFTOVER_G1000.out.bim)
            .map { kc, k, c, bf, bim ->
                def pop = k.tokenize(':')[1]
                ["magma/g1000_hg38/${pop.toUpperCase()}", "g1000_${pop}", c, [bf[0], bim, bf[2]]] })
        ready = ready.mix(DOWNLOAD_MAGMA.out.file.filter { it[0] == 'gene_loc' }.map { 'gene_loc' }, SORT_PANEL.out.bfile.map { 'g1000' })

        // ── MSigDB (may need a login: failures are skipped, see DOWNLOAD_MSIGDB in nextflow.config) ────────────────
        if ('msigdb' in recipes) {
            def rel = params.msigdb_release
            DOWNLOAD_MSIGDB(Channel.fromList(paramValues(params.msigdb_collections).collect { c ->
                def name = "${c}.v${rel}.entrez.gmt"
                ["msigdb:${c}", 'msigdb', params.msigdb_base_url.replaceAll('/*$', '/') + "${rel}/${name}", name, false] }))
            ready = ready.mix(DOWNLOAD_MSIGDB.out.file.map { 'msigdb' })
            sheet_rows << ['gene_sets', "${outdir}/msigdb/*.entrez.gmt", 'NA', 'ALL', '']
        }

        // keep rows for things built by earlier references runs, so running one recipe doesn't drop the others
        def have = sheet_rows.collect { "${it[0]}:${it[3]}" } as Set
        def previous = []
        ['EUR', 'AFR', 'AMR', 'EAS', 'SAS'].each { p ->
            if (file("${outdir}/1kg_phase3_hg38/plink/${p}/1KG_${p}.chr1.bed").exists())
                previous << ['ld_panel', "${outdir}/1kg_phase3_hg38/plink/${p}/1KG_${p}.chr{chr}", '38', p, 'bfile']
            if (file("${outdir}/magma/g1000_hg38/${p}/g1000_${p.toLowerCase()}.chr1.bed").exists())
                previous << ['magma_g1000', "${outdir}/magma/g1000_hg38/${p}/g1000_${p.toLowerCase()}.chr{chr}", '38', p, 'bfile']
        }
        if (file("${outdir}/magma/NCBI38.gene.loc").exists()) previous << ['magma_gene_loc', "${outdir}/magma/NCBI38.gene.loc", '38', 'ALL', '']
        if (files("${outdir}/msigdb/*.entrez.gmt")) previous << ['gene_sets', "${outdir}/msigdb/*.entrez.gmt", 'NA', 'ALL', '']
        sheet_rows += previous.findAll { !("${it[0]}:${it[3]}" in have) }

        WRITE_REFERENCE_SHEET(sheet_rows, ready.collect().ifEmpty(['none']))

    emit:
        sheet = WRITE_REFERENCE_SHEET.out.sheet
}
