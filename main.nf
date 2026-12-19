#!/usr/bin/env nextflow
/*
 * post-gwas-suite
 *
 * Takes a sheet of GWAS summary statistics and a sheet of reference files and runs whichever
 * post-GWAS analyses are switched on (--analyses). Every analysis starts from HARMONIZE output:
 * GWAS-SSF on hg38. An analysis whose references are missing, or that isn't implemented yet,
 * is skipped with a reason in run_plan.tsv instead of failing the run. See CLAUDE.md and README.md.
 */

nextflow.enable.dsl = 2

include { validateParameters } from 'plugin/nf-schema'
include { HARMONIZE }          from './subworkflows/harmonize'
include { WRITE_RUN_PLAN }     from './modules/write_run_plan'
include { LDSC }               from './subworkflows/ldsc'
include { CLUMP }              from './subworkflows/clump'
include { MAGMA }              from './subworkflows/magma'
include { LIFTOVER_PANEL }     from './modules/liftover_panel'
include { REFERENCES }         from './subworkflows/references'

/*
 * Analyses: the references each one needs (resource names in the reference sheet, matched to the
 * sumstats' ancestry, or 'ALL'), and whether it is implemented in this version. `needs` is a list of
 * resources that must all be present, or a list of such lists, any one of which is enough.
 * per = 'sumstats' runs once per sumstats row; 'group' needs two or more rows.
 */
def analysesSpec() { return [
    harmonize        : [needs: [],                                           per: 'sumstats', implemented: true ],
    qc_plots         : [needs: [],                                           per: 'sumstats', implemented: false],
    clump            : [needs: ['ld_panel'],                                 per: 'sumstats', implemented: true ],
    ldsc_h2          : [needs: [['ldsc_ref_ld'], ['ld_panel']],             per: 'sumstats', implemented: true ],
    ldsc_partitioned : [needs: ['ldsc_baseline', 'ldsc_w_ld', 'ldsc_frq'],   per: 'sumstats', implemented: false],
    ldsc_rg          : [needs: [['ldsc_ref_ld'], ['ld_panel']],             per: 'group',    implemented: true ],
    popcorn          : [needs: ['popcorn_scores'],                           per: 'group',    implemented: false],
    meta             : [needs: [],                                           per: 'group',    implemented: false],
    magma            : [needs: ['magma_gene_loc', params.magma_panel, 'magma_binary'], per: 'sumstats', implemented: true ],
    smr              : [needs: ['smr_bld', 'smr_besd'],                      per: 'sumstats', implemented: false],
    // PRS weights (P+T, PRS-CS, PRS-CSx, LDpred2) and scoring are out of scope: separate PRS pipeline / plink2-score.
] }

def formats() { return ['gwas-ssf', 'saige', 'jck_cox', 'wtcoxg'] }
def builds()  { return ['19': '19', '37': '19', 'hg19': '19', 'grch37': '19', '38': '38', 'hg38': '38', 'grch38': '38'] }

def readCsv(String path, String what) {
    def lines = file(path, checkIfExists: !path.contains('://')).readLines().findAll { it.trim() && !it.startsWith('#') }
    if (lines.size() < 2) error "${what} ${path} has no rows"
    def header = lines[0].split(',', -1)*.trim()
    return lines.drop(1).withIndex().collect { line, i ->
        def v = line.replace('${launchDir}', "${workflow.launchDir}").replace('${projectDir}', "${projectDir}").split(',', -1)*.trim()
        if (v.size() != header.size()) error "${what} line ${i + 2}: ${v.size()} fields, header has ${header.size()}"
        [header, v].transpose().collectEntries() + [_line: i + 2]
    }
}

/*
 * Sumstats sheet: analysis,sumstats,format,build  (required)
 *                 n,n_cases,n_controls,trait_type,ancestry,pop_prev,analyses  (optional)
 * analyses (semicolon-separated) limits which of the requested analyses use this row; empty = all.
 */
def readSumstatsSheet(String path, List formats, Map builds) {
    def rows = readCsv(path, 'sumstats_sheet')
    def missing = ['analysis', 'sumstats', 'format', 'build'].findAll { !(it in rows[0].keySet()) }
    if (missing) error "sumstats_sheet ${path} is missing columns ${missing}"
    rows = rows.collect { r ->
        def where = "sumstats_sheet line ${r._line}"
        if (!(r.analysis ==~ /[A-Za-z0-9_.-]+/)) error "${where}: analysis '${r.analysis}' may only hold letters, digits, '_', '.', '-'"
        if (!(r.format in formats)) error "${where}: format '${r.format}' must be one of ${formats}"
        def build = builds[r.build.toLowerCase()]
        if (!build) error "${where}: build '${r.build}' must be one of ${builds.keySet()}"
        def trait = r.trait_type ?: 'quantitative'
        if (!(trait in ['quantitative', 'binary', 'survival'])) error "${where}: trait_type must be quantitative, binary or survival"
        [analysis: r.analysis, sumstats: r.sumstats, format: r.format, build: build,
         n: r.n ?: null, n_cases: r.n_cases ?: null, n_controls: r.n_controls ?: null,
         trait_type: trait, ancestry: (r.ancestry ?: 'EUR').toUpperCase(), pop_prev: r.pop_prev ?: null,
         analyses: r.analyses ? r.analyses.split(';')*.trim().findAll { it } : []]
    }
    def dups = rows*.analysis.countBy { it }.findAll { it.value > 1 }.keySet()
    if (dups) error "sumstats_sheet: duplicate analysis names ${dups}"
    return rows
}

/*
 * Reference sheet: resource,path,build  (+ optional ancestry, default ALL; format, for PLINK filesets:
 * bfile (default) or pfile). Returns [resource: [ancestry: [path:, format:, build:]]].
 * Build-specific resources must be hg38 (or NA if build-free). The one exception is an hg19 ld_panel in bfile
 * format, whose .bim is lifted in the run (LIFTOVER_PANEL) without copying the genotypes.
 */
def readReferenceSheet(String path, Map builds) {
    if (!path) return [:]
    def refs = [:]
    readCsv(path, 'reference_sheet').each { r ->
        def b = r.build?.toLowerCase()
        def fmt = (r.format ?: 'bfile').replaceAll('^-+', '')
        if (!(fmt in ['bfile', 'pfile'])) error "reference_sheet line ${r._line}: format must be bfile or pfile, not '${r.format}'"
        def build = (!b || b == 'na') ? 'NA' : builds[b]
        if (!build) error "reference_sheet line ${r._line}: unknown build '${r.build}'"
        // hg19 allowed: an ld_panel bfile (its .bim is lifted in the run) and magma_g1000 (listed, not used)
        def liftable = (r.resource == 'ld_panel' && fmt == 'bfile' && build == '19') || r.resource == 'magma_g1000'
        if (build != 'NA' && build != '38' && !liftable)
            error "reference_sheet line ${r._line}: ${r.resource} is build ${r.build}; only hg38 resources are accepted, except an hg19 ld_panel in bfile format (lifted in the run)"
        // a local file (or glob) that isn't there counts as a missing reference: the analyses that need it are skipped
        // with the reason in run_plan.tsv, instead of the whole run failing
        if (!refExists(r.path, fmt, r.resource)) {
            log.warn "reference_sheet line ${r._line}: ${r.resource} not found at ${r.path}; analyses needing it will be skipped"
            return
        }
        refs.get(r.resource, [:])[(r.ancestry ?: 'ALL').toUpperCase()] = [path: r.path, format: fmt, build: build]
    }
    return refs
}

// Does a reference path exist? URLs are trusted; PLINK prefixes (ld_panel) are checked via their .bed/.pgen (first
// chromosome when the prefix has {chr}); globs need at least one match.
def refExists(String path, String fmt, String resource) {
    if (path.contains('://')) return true
    if (resource in ['ld_panel', 'magma_g1000']) {
        def p = path.replace('{chr}', '1')
        return file(p + (fmt == 'pfile' ? '.pgen' : '.bed')).exists()
    }
    if (path.contains('{chr}')) return file(path.replace('{chr}', '1')).exists()
    if (path.contains('*')) return files(path).size() > 0
    return file(path).exists()
}

def findRef(Map refs, String resource, String ancestry) {
    def m = refs[resource] ?: [:]
    return m[ancestry] ?: m['ALL']
}

// One row per requested (analysis, sumstats): [analysis, sumstats, status, note]
def planAnalyses(List requested, List rows, Map refs, Map analyses) {
    def plan = []
    requested.each { a ->
        def spec = analyses[a]
        if (!spec) error "--analyses: unknown analysis '${a}'. Known: ${analyses.keySet().join(', ')}"
        def wanted = { r -> a == 'harmonize' || !r.analyses || a in r.analyses }
        def members = rows.findAll { wanted(it) }
        def targets = spec.per == 'group' ? [[analysis: members*.analysis.join('+'), ancestry: null, group: members]] : rows
        targets.each { r ->
            def alts = (spec.needs && spec.needs[0] instanceof List) ? spec.needs : [spec.needs]
            def gaps = alts.collect { alt -> alt.findAll { res -> r.ancestry ? !findRef(refs, res, r.ancestry) : !refs[res] } }
            def missing = gaps.any { it.isEmpty() } ? [] : alts.collect { it.join('+') }
            def status = 'run', note = ''
            if (spec.per != 'group' && !wanted(r)) { status = 'skipped'; note = 'not in this sumstats row\'s analyses column' }
            else if (!spec.implemented) { status = 'skipped'; note = 'not implemented in this version' }
            else if (missing) { status = 'skipped'; note = "missing references: ${missing.join(' or ')}" + (r.ancestry ? " (ancestry ${r.ancestry})" : '') }
            else if (spec.per == 'group' && r.group.size() < 2) { status = 'skipped'; note = 'needs two or more sumstats' }
            plan << [a, r.analysis, status, note]
        }
    }
    return plan
}

// The files of one PLINK fileset for a chromosome; {chr} in the prefix is replaced (23 -> X).
def ldFiles(String prefix, String format, String chr) {
    def p = prefix.replace('{chr}', chr == '23' ? 'X' : chr)
    def exts = format == 'bfile' ? ['.bed', '.bim', '.fam'] : ['.pgen', '.pvar', '.psam']
    return exts.collect { ext -> file(p + ext, checkIfExists: !p.contains('://')) }
}

def optFile(Map ref, String placeholder) {
    return ref ? file(ref.path, checkIfExists: !ref.path.contains('://')) : file("${projectDir}/assets/${placeholder}")
}

/*
 * LD panel filesets per (resource, ancestry, chromosome): [resource, anc, chr, fmt, [files], lift_key]. resource is
 * ld_panel or magma_g1000; lift_key is the .bim path when the panel is hg19 (LIFTOVER_PANEL replaces the .bim), else null.
 */
def panelSpecs(String resource, List ancestries, Map refs, List chrs) {
    return ancestries.unique().collectMany { anc ->
        def panel = findRef(refs, resource, anc)
        chrs.collect { c ->
            def files = ldFiles(panel.path, panel.format, c)
            [resource, anc, c, panel.format, files, panel.build == '19' ? files[1].toString() : null]
        }
    }
}

/*
 * LD score inputs for each ancestry in `ancestries`: precomputed (ldsc_ref_ld, a path to the
 * .l2.ldscore.(parquet|gz) files, with {chr} if split by chromosome; M files sit next to them) wins over
 * computing from ld_panel (+ optional hm3_snps BED and ld_panel_keep sample list).
 * Returns [panel_ancestries: [anc], extras: [[anc, hm3, keep]], precomputed: [[anc, [ld], [m]]]].
 */
def ldscInputs(List ancestries, Map refs, List chrs) {
    def panel_ancestries = [], extras = [], precomputed = []
    ancestries.each { anc ->
        def pre = findRef(refs, 'ldsc_ref_ld', anc)
        if (pre) {
            def paths = pre.path.contains('{chr}') ? chrs.collect { c -> pre.path.replace('{chr}', c) } : [pre.path]
            def ld = paths.collect { file(it, checkIfExists: !it.contains('://')) }
            def m = paths.collect { file(it.replaceAll(/\.ldscore(\.gz|\.parquet)?$/, '.M'), checkIfExists: !it.contains('://')) }
            precomputed << [anc, ld, m]
        } else {
            panel_ancestries << anc
            extras << [anc, optFile(findRef(refs, 'hm3_snps', anc), 'NO_FILE_HM3'), optFile(findRef(refs, 'ld_panel_keep', anc), 'NO_FILE_KEEP')]
        }
    }
    return [panel_ancestries: panel_ancestries, extras: extras, precomputed: precomputed]
}

def hasLdscRef(Map refs, String anc) {
    return findRef(refs, 'ldsc_ref_ld', anc) || findRef(refs, 'ld_panel', anc)
}

/*
 * LDSC rg jobs: [ancestry, focal, [focal, others...]], within an ancestry only (cross-ancestry rg is Popcorn's job).
 * With focal traits (--ldsc_rg_focal), each focal is correlated with every non-focal trait of its ancestry
 * (one-vs-one, one-vs-many, few-vs-many). Without, all pairs: trait i against every later trait j > i.
 * Members are the rows whose analyses column allows ldsc_rg.
 */
def rgJobs(List rows, Map refs, List focal) {
    def members = rows.findAll { !it.analyses || 'ldsc_rg' in it.analyses }
    def unknown = focal.findAll { f -> !(f in members*.analysis) }
    if (unknown) error "--ldsc_rg_focal: ${unknown} are not sumstats rows that run ldsc_rg"
    def jobs = []
    members.groupBy { it.ancestry }.each { anc, rs ->
        def names = rs*.analysis
        if (!hasLdscRef(refs, anc)) { log.warn "ldsc_rg: no LD reference for ancestry ${anc}; skipping ${names}"; return }
        if (names.size() < 2) { log.warn "ldsc_rg: ${names} is the only ${anc} trait; skipping"; return }
        if (focal) {
            def others = names.findAll { !(it in focal) }
            names.findAll { it in focal }.each { f -> if (others) jobs << [anc, f, [f] + others] }
        } else {
            names.eachWithIndex { n, i -> if (i < names.size() - 1) jobs << [anc, n, names[i..-1]] }
        }
    }
    def ancestries = members*.ancestry.unique()
    if (ancestries.size() > 1) log.info "ldsc_rg: pairs are formed within ancestry only (${ancestries.join(', ')}); use popcorn across ancestries"
    return jobs
}

def runsFor(List plan, String analysis) {
    return plan.findAll { it[0] == analysis && it[2] == 'run' }*.get(1) as Set
}

def paramList(x) {
    return (x instanceof Collection ? x : x.toString().split(',')).collect { it.toString().trim() }.findAll { it }
}

workflow {
    validateParameters()
    if (!(params.mode in ['analysis', 'references'])) error "--mode must be analysis or references, not '${params.mode}'"
    if (params.mode == 'references') {
        log.info "post-gwas-suite ${workflow.manifest.version}: building references into ${params.outdir}"
        REFERENCES()
    } else {
        if (!params.sumstats_sheet) error '--sumstats_sheet is required (or use --mode references)'
        POST_GWAS()
    }
}

// The analysis mode: HARMONIZE, then every analysis the plan runs.
workflow POST_GWAS {
    log.info """\
        post-gwas-suite ${workflow.manifest.version}
        ==================================================
        sumstats_sheet  : ${params.sumstats_sheet}
        reference_sheet : ${params.reference_sheet ?: 'none'}
        analyses        : ${params.analyses}
        target build    : hg38
        outdir          : ${params.outdir}
        """.stripIndent()

    def rows = readSumstatsSheet(params.sumstats_sheet.toString(), formats(), builds())
    def refs = readReferenceSheet(params.reference_sheet ? params.reference_sheet.toString() : null, builds())
    // tools the user supplies (license forbids redistribution) count as resources for the plan
    if (params.magma_binary) refs['magma_binary'] = ['ALL': [path: params.magma_binary.toString(), format: 'bfile', build: 'NA']]
    def requested = (['harmonize'] + paramList(params.analyses)).unique()
    def plan = planAnalyses(requested, rows, refs, analysesSpec())
    def chrs = paramList(params.chromosome_list)
    plan.findAll { it[2] == 'skipped' }.each { log.warn "skipping ${it[0]} for ${it[1]}: ${it[3]}" }
    WRITE_RUN_PLAN(plan)

    sumstats_ch = Channel.fromList(rows.collect { r ->
        [r.subMap(['analysis', 'format', 'build', 'n', 'n_cases', 'n_controls', 'trait_type', 'ancestry', 'pop_prev']),
         file(r.sumstats, checkIfExists: !r.sumstats.contains('://'))]
    })
    chain_ch = Channel.value(file(params.chain_hg19_to_hg38, checkIfExists: !params.chain_hg19_to_hg38.toString().contains('://')))

    HARMONIZE(sumstats_ch, chain_ch)

    // Which rows run what (plan), and which ancestries need the ld_panel genotypes.
    def clump_runs = runsFor(plan, 'clump')
    def ldsc_h2_runs = runsFor(plan, 'ldsc_h2')
    def rg_jobs = runsFor(plan, 'ldsc_rg') ? rgJobs(rows, refs, paramList(params.ldsc_rg_focal ?: '')) : []
    def ldsc_rows = ldsc_h2_runs + (rg_jobs.collect { it[2] }.flatten() as Set)
    def ldsc_in = ldscInputs(rows.findAll { it.analysis in ldsc_rows }*.ancestry.unique(), refs, chrs)
    def magma_runs = runsFor(plan, 'magma')
    def magma_ancestries = rows.findAll { it.analysis in magma_runs }*.ancestry.unique()
    def magma_on_ld_panel = params.magma_panel == 'ld_panel'
    def panel_ancestries = rows.findAll { it.analysis in clump_runs }*.ancestry + ldsc_in.panel_ancestries +
                           (magma_on_ld_panel ? magma_ancestries : [])
    def panel_specs = panelSpecs('ld_panel', panel_ancestries, refs, chrs) +
                      (magma_on_ld_panel ? [] : panelSpecs('magma_g1000', magma_ancestries, refs, chrs))

    // ld_panel per (ancestry, chromosome): [anc, chr, fmt, [files]]; hg19 panels get a lifted .bim, nothing else copied
    LIFTOVER_PANEL(Channel.fromList(panel_specs.findAll { it[5] }.collect { [it[5], it[4][1]] }.unique { it[0] }), chain_ch)
    panel_split = Channel.fromList(panel_specs).branch { lift: it[5] != null; plain: true }
    all_panels = panel_split.plain.map { r, a, c, fmt, files, k -> [r, a, c, fmt, files] }
        .mix(panel_split.lift.map { r, a, c, fmt, files, k -> [k, r, a, c, fmt, files] }
            .combine(LIFTOVER_PANEL.out.bim, by: 0)
            .map { k, r, a, c, fmt, files, bim -> [r, a, c, fmt, [files[0], bim, files[2]]] })
    panels = all_panels.filter { it[0] == 'ld_panel' }.map { r, a, c, fmt, files -> [a, c, fmt, files] }
    magma_panels = all_panels.filter { it[0] == params.magma_panel }.map { r, a, c, fmt, files -> [a, c, fmt, files] }

    // Each analysis reads HARMONIZE.out.sumstats, filtered to the rows the plan runs it for.
    if (clump_runs) {
        clump_ld = Channel.fromList(rows.findAll { it.analysis in clump_runs }.collect { [it.ancestry, it.analysis] })
            .combine(panels, by: 0)
            .map { a, analysis, c, fmt, files -> [analysis, c, fmt, files] }
        // curated known-loci lists (reference sheet `known_loci`, any ancestry): looked up with the GWAS Catalog
        def curated = (refs['known_loci'] ?: [:]).values().collect { file(it.path, checkIfExists: !it.path.contains('://')) }.unique()
        CLUMP(HARMONIZE.out.sumstats.filter { m, f -> m.analysis in clump_runs }, clump_ld, curated)
    }

    if (magma_runs) {
        // gene locations (any ancestry); gene sets: reference sheet gene_sets, a GMT file or a glob of them (optional)
        def gene_loc = findRef(refs, 'magma_gene_loc', 'ALL') ?: refs['magma_gene_loc'].values().first()
        def gene_sets = (refs['gene_sets'] ?: [:]).values().collectMany { r ->
            r.path.contains('*') ? files(r.path) as List : [file(r.path, checkIfExists: !r.path.contains('://'))]
        }.unique()
        MAGMA(
            HARMONIZE.out.sumstats.filter { m, f -> m.analysis in magma_runs },
            magma_panels.filter { it[0] in magma_ancestries },
            file(gene_loc.path, checkIfExists: !gene_loc.path.contains('://')),
            gene_sets,
            file(params.magma_binary, checkIfExists: true))
    }

    if (ldsc_rows) {
        ldsc_panels = panels.filter { it[0] in ldsc_in.panel_ancestries }
            .combine(Channel.fromList(ldsc_in.extras), by: 0)
        LDSC(
            HARMONIZE.out.sumstats.filter { m, f -> m.analysis in ldsc_rows },
            ldsc_panels,
            Channel.fromList(ldsc_in.precomputed),
            ldsc_h2_runs as List,
            Channel.fromList(rg_jobs))
    }
}

// manifest.json per the I/O standard v0 (pmbb-geno-pheno-toolkit standards/v0/manifest.schema.json)
def writeRunManifest() {
    def outdir = file(params.outdir)
    def formatOf = { String rel ->
        def name = rel.tokenize('/').last().toLowerCase()
        if (name.endsWith('.harmonized.tsv.gz')) return 'gwas-ssf'
        def ext = name.endsWith('.gz') ? name.tokenize('.')[-2] : name.tokenize('.').last()
        ['tsv', 'csv', 'json', 'png', 'html'].contains(ext) ? ext : 'other'
    }
    def skip = ['manifest.json', 'pipeline_report.html', 'pipeline_timeline.html'] as Set
    def outputs = []
    outdir.eachFileRecurse(groovy.io.FileType.FILES) { f ->
        def rel = outdir.relativize(f).toString()
        if (!skip.contains(rel)) outputs << [path: rel, format: formatOf(rel)]
    }
    outputs.sort { it.path }
    def manifest = [
        pipeline   : workflow.manifest.name,
        version    : workflow.manifest.version,
        io_standard: 'v0',
        started    : workflow.start.toString(),
        params     : new TreeMap(params.findAll { k, v -> !(k instanceof String && k.contains('-')) && !(k in ['help', 'helpFull', 'showHidden']) }),
        outputs    : outputs,
    ]
    outdir.resolve('manifest.json').text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(manifest)) + '\n'
}

workflow.onComplete {
    if (workflow.success && !workflow.stubRun) writeRunManifest()
}
