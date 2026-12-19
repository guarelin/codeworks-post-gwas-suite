/*
 * REFERENCES (--mode references): build reference files from clean public sources and write reference_sheet.csv
 * for the analysis mode. outdir is the references directory.
 *
 * Recipe kg_phase3_hg19 (1000 Genomes phase 3, hg19):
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
 */
include { KG_RESOLVE_FILES }      from '../../modules/kg_resolve_files'
include { DOWNLOAD_CHECKED }      from '../../modules/download_checked'
include { MD5_FILE }              from '../../modules/md5_file'
include { KG_CHECK_LOCK }         from '../../modules/kg_check_lock'
include { KG_POP_KEEP }           from '../../modules/kg_pop_keep'
include { KG_VCF_TO_BFILE; KG_VCF_TO_BFILE_X } from '../../modules/kg_vcf_to_bfile'
include { KG_SEX_FILE }           from '../../modules/kg_sex_file'
include { LIFTOVER_PANEL }        from '../../modules/liftover_panel'
include { KG_SORT_PANEL }         from '../../modules/kg_sort_panel'
include { WRITE_REFERENCE_SHEET } from '../../modules/write_reference_sheet'

// Complete BGZF file: gzip magic with the extra-field flag, and the 28-byte BGZF end-of-file block.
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
        def index = params.kg_index_html ? file(params.kg_index_html, checkIfExists: true) : file("${projectDir}/assets/NO_FILE_INDEX")
        // where existing VCFs are looked for: --kg_vcf_dir, then this references dir's own downloads
        def vcfDirs = ([params.kg_vcf_dir, "${params.outdir}/1kg_phase3_hg19/vcf"].findAll { it }).collect { it.toString() }
        def lockFile = vcfDirs.collect { file("${it}/checksums.md5") }.find { it.exists() } ?: file("${projectDir}/assets/NO_FILE_LOCK")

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
        chain = Channel.value(file(params.chain_hg19_to_hg38, checkIfExists: !params.chain_hg19_to_hg38.toString().contains('://')))
        LIFTOVER_PANEL(hg19.map { p, c, files -> ["${p}:${c}", files[1]] }, chain)
        KG_SORT_PANEL(
            hg19.map { p, c, files -> ["${p}:${c}", p, c, files] }
                .join(LIFTOVER_PANEL.out.bim)
                .map { k, p, c, files, bim -> [p, c, [files[0], bim, files[2]]] })
        bfiles = KG_SORT_PANEL.out.bfile

        def outdir = file(params.outdir).toAbsolutePath()
        def sheet_rows = pops.collect { p -> ['ld_panel', "${outdir}/1kg_phase3_hg38/plink/${p}/1KG_${p}.chr{chr}", '38', p, 'bfile'] }
        WRITE_REFERENCE_SHEET(sheet_rows, bfiles.collect())

    emit:
        sheet = WRITE_REFERENCE_SHEET.out.sheet
}
