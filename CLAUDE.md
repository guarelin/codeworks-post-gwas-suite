# post-gwas-suite

## Contract (PMBB geno-pheno toolkit)
- Every process: one resource label (process_single|low|medium|high|long|high_memory) and a `stub:` block.
- Every param is in nextflow_schema.json with type + description. Output goes to `outdir`; nothing is read back from it.
- No absolute paths, queue names, hostnames or PMBB identifiers. Site config lives in pmbb-nf-toolkit-site (LPC) or the
  user's project repo (e.g. SCG). `pre-commit run --all-files` runs the -actions scrub check.
- Docker build context is docker/ only. Never COPY pipeline code into the image. Image works under Singularity: tools on
  the image's ENV PATH (no entrypoint/activation), `procps` installed, `docker/smoke.sh` checks every tool and package.
- Follow pmbb-nf-toolkit-actions CONVENTIONS.md and VERSIONING.md (local clones in ALS_Survival_Analysis/geno-pheno-tk-repos).
- Overhaul plan (pmbb-nf-toolkit-site docs/OVERHAUL_PLAN.md): post-GWAS is Phase 7, one repo per module. How this
  suite maps onto it is an open question for Zach (docs/NOTE_for_Zach_phase7.md); don't port GWAMA (Phase 3) meanwhile.
- Nextflow 24.04.3 exactly. Inside a workflow block, don't `def` a variable whose initializer reads the
  workflow's undeclared variables (channels). Top-level constants are functions (`analysesSpec()`, `formats()`).
- manifest.version and process.container carry `// x-release-please-version`. Conventional Commits.

## Commands
- Python helpers: `pytest tests/bin`
- Stub: `nextflow run . -profile test -stub-run --outdir /tmp/stub`
- Images: `docker build -t guarelin/post-gwas-suite:0.1.0 docker/` and
  `docker build -t guarelin/post-gwas-suite-ldsc:0.1.0 docker/ldsc/` (polyfun fork, Python 3.8: keep bin/ldsc_*.py 3.8-compatible)
- Tests: `nf-test test --tag core`. The LDSC fixtures come from `tests/data/make_sim_sumstats.py` (see its docstring).

## Design
- List params (chromosome_list, kg_populations, references_recipes, ...) accept a list or a comma-separated string
  (schema type [array, string]); read them with paramList/paramValues, never iterate a param string directly.
- Inputs: `--sumstats_sheet` (analysis, sumstats, format, build [, n, n_cases, n_controls, trait_type, ancestry, pop_prev]),
  `--reference_sheet` (resource, path, build [, ancestry, format]), `--analyses`. A sumstats row's `analyses`
  column (semicolon-separated) limits which requested analyses use it.
- Everything is hg38. HARMONIZE = TO_GWAS_SSF → LIFTOVER_SUMSTATS (build != 38) → QC_SUMSTATS. Every analysis reads
  `HARMONIZE.out.sumstats` (GWAS-SSF, `harmonize/<analysis>.harmonized.tsv.gz`).
- `analysesSpec()` in main.nf lists each analysis, the reference resources it needs and whether it's implemented.
  `planAnalyses()` turns the request into run_plan.tsv; skipped analyses carry a reason, they never fail the run.
  To add an analysis: subworkflow under subworkflows/, flip `implemented`, gate it on the plan in the workflow block.
- Liftover (bin/liftover_sumstats.py): BED6 `[P-1, P)` with row IDs, strand recorded, alleles complemented on `-`,
  alt contigs / chromosome changes / post-lift collisions dropped. The old Snakemake `[P, P+1)` method was 2 bp low
  on reverse-strand chains and wrong at chain-block edges (checked against Ensembl, ../scripts/verify_liftover.py).
- hg19 ld_panel (bfile): LIFTOVER_PANEL (bin/liftover_bim.py) writes a lifted .bim with the same rows in the same order,
  staged next to the original .bed/.fam (no genotype copy). Dropped variants (unmapped, other chromosome, or outside the
  longest non-decreasing run of new positions per chromosome) keep their row with ID liftover_dropped_<row>, alleles N/.
  and the previous kept position. Everything downstream matches on position + A/C/G/T alleles, so they never match.
- Modes: `--mode analysis` (POST_GWAS in main.nf) or `--mode references` (subworkflows/references: build reference
  files into outdir, write reference_sheet.csv). Recipes resolve file names from server indexes, reuse complete local
  files in place (BGZF magic + EOF block), download the rest with checks (bin/download_checked.py), and keep an md5 lock.
- Never write to a staged input: with `stageAs: 'dir/*'`, `x.name` includes the dir prefix, and writing it goes
  through the symlink to the user's file (this overwrote a fixture once). Write outputs to their own directory.
- A `path` input given a list of one file arrives as a single Path: `.join()`/`.findAll()` then walk the path's
  components. Wrap first: `(x instanceof List ? x : [x])`. A one-item queue channel fed next to a many-item one is
  consumed once: use `.first()` (or Channel.value) for shared single inputs.
- publishDir `enabled:` is evaluated at definition time and can't use task inputs; to skip publishing per task, use
  `saveAs: { fn -> cond ? fn : null }` (saveAs runs per file with inputs in scope).
- Don't name script functions after Nextflow operators (toList, collect, map, ...): it shadows them
  (`toList` did; renamed `paramList`).
- Known loci: the GWAS Catalog and curated lists (reference sheet `known_loci`, hg38 TSV) are merged into one table
  in the catalog layout (bin/merge_known_loci.py; curated rows' STUDY ACCESSION = curated:<list>:<locus>), looked up
  by the unchanged ported script, then ADD_OVERLAP_PROVENANCE writes all_{clumps,loci}.known_overlap.csv with
  *_Sources / Known_From_Curated / Known_From_GWAS_Catalog. There is no separate known_loci analysis.
- CLUMP (subworkflows/clump): ported from pmbb-nf-toolkit-plink2-clump @ b50b4d0 (docs/provenance.md); keep its
  process names and bin/ scripts unchanged so fixes can move both ways. Runs in pennbiobank/plink2-clump:1.0.0.
- Out of scope: PRS weights (P+T, PRS-CS(x), LDpred2: separate PRS pipeline, see GenoPred) and plink2-score.
- MAGMA (subworkflows/magma): LD reference = ld_panel (hg38, bfile) by default, or MAGMA's own g1000 files with
  `--magma_panel magma_g1000` (references mode splits MAGMA's hg19 g1000 by chromosome, lifts and sorts it to hg38).
  liftover_bim.py works one chromosome at a time, so whole-genome hg19 panels fit in memory. Annotation per
  ancestry, gene test per (analysis, chr) with --batch, merge, gene sets per GMT collection (Entrez IDs), summary.
  MAGMA's license forbids redistribution: no MAGMA image; the user's binary (`--magma_binary`) is staged and copied
  into each MAGMA task (base image). Tests run MAGMA only when MAGMA_BINARY is set. `survival_n` (events/total) sets N for survival traits in LDSC and MAGMA.
- LDSC (subworkflows/ldsc): h2 and rg share the reference and LDSC_PREP_SUMSTATS. rg jobs (`rgJobs()` in main.nf)
  are within ancestry: focal traits (`--ldsc_rg_focal`) vs every non-focal trait, or all pairs when unset.
  External consortium sumstats are just more sheet rows. Cross-ancestry rg is Popcorn's job.
- LDSC h2: LD scores per ancestry, precomputed (`ldsc_ref_ld`) or computed from
  `ld_panel` per chromosome, merged into one reference (no {chr} pattern, so no chr 1-22 stub files). Sumstats are
  matched to the reference by chr/pos (+ alleles when present) and take the reference's SNP IDs. Same LD scores for
  --ref-ld and --w-ld. Liability scale only for binary traits with pop_prev + case/control counts.
- jck_cox: effect allele is the 4th field of `chr:pos:A:B` (= .bim A1). Still to confirm on UNC13A rs12608932.
- References are fetched from their original sources (URL defaults), never redistributed.
