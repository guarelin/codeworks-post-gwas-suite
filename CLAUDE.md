# post-gwas-suite

## Contract (PMBB geno-pheno toolkit)
- Every process: one resource label (process_single|low|medium|high|long|high_memory) and a `stub:` block.
- Every param is in nextflow_schema.json with type + description. Output goes to `outdir`; nothing is read back from it.
- No absolute paths, queue names, hostnames or PMBB identifiers. Site config lives elsewhere.
- Docker build context is docker/ only; tools on the image PATH; `docker/smoke.sh` checks every tool.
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
- LDSC (subworkflows/ldsc): h2 and rg share the reference and LDSC_PREP_SUMSTATS. rg jobs (`rgJobs()` in main.nf)
  are within ancestry: focal traits (`--ldsc_rg_focal`) vs every non-focal trait, or all pairs when unset.
  External consortium sumstats are just more sheet rows. Cross-ancestry rg is Popcorn's job.
- LDSC h2: LD scores per ancestry, precomputed (`ldsc_ref_ld`) or computed from
  `ld_panel` per chromosome, merged into one reference (no {chr} pattern, so no chr 1-22 stub files). Sumstats are
  matched to the reference by chr/pos (+ alleles when present) and take the reference's SNP IDs. Same LD scores for
  --ref-ld and --w-ld. Liability scale only for binary traits with pop_prev + case/control counts.
- jck_cox: effect allele is the 4th field of `chr:pos:A:B` (= .bim A1). Still to confirm on UNC13A rs12608932.
- References are fetched from their original sources (URL defaults), never redistributed.
