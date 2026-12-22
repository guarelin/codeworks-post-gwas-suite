# post-gwas-suite

One Nextflow pipeline for post-GWAS work. Give it a sheet of summary statistics and a sheet of reference files and
it harmonises every file to GWAS-SSF on hg38, then runs the analyses you switch on with `--analyses`. An analysis
whose references aren't there is skipped, with the reason in `run_plan.tsv`.

Status (0.1): HARMONIZE, clumping (+ known-loci lookup), LDSC h2 and rg, and MAGMA work. Partitioned h2, SMR, Popcorn and meta-analysis
are registered and come next. PRS weights and scoring are out of scope (separate PRS pipeline, plink2-score).

```bash
nextflow run . -profile docker \
    --sumstats_sheet sumstats_sheet.csv \
    --reference_sheet reference_sheet.csv \
    --analyses ldsc_h2,magma \
    --outdir results
```

Keep the pipeline in a path without spaces: Nextflow adds `bin/` to the container PATH unquoted, so a space in the
path breaks every `bin/` script under Docker.

## Building references (`--mode references`)

Builds reference files from clean public sources into `--outdir` and writes `reference_sheet.csv` for the
analysis mode. Recipe so far: 1000 Genomes phase 3 (hg19) to per-population PLINK panels.

```bash
nextflow run . -profile docker --mode references --outdir ~/references/post-gwas-suite \
    --kg_vcf_dir ~/path/to/existing/1kg/vcfs --kg_populations EUR,AFR -resume
```

Recipes (`--references_recipes`, default `kg_phase3,magma_gene_loc,magma_g1000`):

| Recipe | Builds | Source |
|---|---|---|
| `kg_phase3` | sorted, deduplicated hg38 PLINK panels per population (`--kg_populations`) | 1000 Genomes phase 3 VCFs (EBI), lifted |
| `magma_gene_loc` | `magma/NCBI38.gene.loc` | MAGMA GitHub repo, `auxiliary/` |
| `magma_g1000` | `magma/g1000_hg38/<POP>/g1000_<pop>.chr<chr>.*`: MAGMA's 1000G reference split by chromosome, lifted and sorted to hg38 (rsIDs kept); MAGMA's LD reference with `--magma_panel magma_g1000` | MAGMA's Zenodo record |
| `msigdb` | `msigdb/<collection>.v<release>.entrez.gmt` (`--msigdb_collections`) | Broad MSigDB release directory; may need a login, failures are skipped |

`reference_sheet.csv` lists everything built by this or earlier references runs in the same folder.

- File names come from the release's index page (chrX's version tag differs from the autosomes').
- VCFs already in `--kg_vcf_dir` (or downloaded by a previous references run) are used in place when the VCF and its
  `.tbi` are complete BGZF files; anything missing or broken (e.g. an HTML error page saved as `.vcf.gz`) is
  downloaded again and checked.
- `checksums.md5` is a lock: once written, any md5 change fails the run.
- Use `--publish_dir_mode link` to hard-link instead of copy when the work directory is on the same disk.

## Sumstats sheet

| Column | Required | Notes |
|---|---|---|
| analysis | yes | Unique name: letters, digits, `_ . -` |
| sumstats | yes | Path or URL |
| format | yes | `gwas-ssf`, `saige` (raw step 2), `jck_cox`, `wtcoxg` (not yet) |
| build | yes | `19`/`37`/`hg19`/`GRCh37` (lifted to hg38) or `38`/`hg38`/`GRCh38` |
| n, n_cases, n_controls | no | Used when the file has no sample size |
| trait_type | no | `quantitative` (default), `binary`, `survival` |
| ancestry | no | Default `EUR`; picks ancestry-matched references |
| pop_prev | no | Population prevalence, for liability-scale h2 |
| analyses | no | Semicolon-separated: only these requested analyses use this row (empty = all) |

## Reference sheet

`resource,path,build[,ancestry,format]`. Builds must be hg38 (`NA` for build-free resources). Resource names each
analysis needs are listed in `analysesSpec()` in `main.nf`. `ancestry` defaults to `ALL` (used for any sumstats
ancestry without its own entry); `format` is `bfile` (default) or `pfile` for PLINK filesets.

| Resource | Used by | Path |
|---|---|---|
| `ldsc_ref_ld` | ldsc_h2, ldsc_rg | Precomputed LD scores, `.l2.ldscore.parquet` or `.l2.ldscore.gz`, `{chr}` if split; `.l2.M` alongside |
| `ld_panel` | clump; ldsc_h2, ldsc_rg (when no `ldsc_ref_ld`) | PLINK prefix, `{chr}` if split; LD scores are computed per chromosome. May be hg19 (bfile): only the `.bim` is lifted, genotypes are not copied |
| `hm3_snps` | ldsc_h2 (optional) | UCSC BED of SNPs to compute LD scores on (e.g. HapMap3 b38) |
| `known_loci` | clump (optional) | Curated hg38 TSV: `chromosome`, `base_pair_location`, `trait` (+ `locus`, `rsid`, `efo`, `pmid`); looked up with the GWAS Catalog |
| (`--magma_binary`) | magma | Your own MAGMA executable (Linux x86-64, https://github.com/cadeleeuw/MAGMA). MAGMA may not be redistributed, so the suite ships no MAGMA image |
| `magma_gene_loc` | magma | MAGMA gene locations, hg38 (`NCBI38.gene.loc` from https://ctg.cncr.nl/software/magma) |
| `gene_sets` | magma (optional) | Entrez-ID GMT file or glob (e.g. MSigDB `*.entrez.gmt`); one MAGMA gene-set run per file |
| `ld_panel_keep` | ldsc_h2 (optional) | Sample list to subset the panel to one ancestry |

## Outputs

- `harmonize/<analysis>.harmonized.tsv.gz`: GWAS-SSF, hg38, QC'd; `harmonize/<analysis>.qc.json`
- `harmonize/liftover/<analysis>.liftover.json`: counts of unmapped, complemented and dropped variants
- `ldsc/ldsc_h2_results.tsv`: h2 (observed; liability for binary traits with `pop_prev`), intercept, ratio, λGC per analysis;
  `ldsc/h2/*.log`, `ldsc/sumstats/*.ldsc_prep.json` (SNP filtering counts), `ldsc/reference/*.json`
- `ldsc/ldsc_rg_results.tsv`: rg, SE, p, h2 and intercepts per trait pair (within ancestry); `ldsc/rg/*.log`.
  `--ldsc_rg_focal a,b` correlates a and b with every other trait; unset, all pairs. Add consortium sumstats as rows.
- `clump/summary/all_clumps.csv`, `all_loci.csv`, min-p table and (with `--gwas_catalog_lookup`) catalog overlaps;
  `clump/{Output,LD,Results}/`, `clump/plots/`. Same layout as pmbb-nf-toolkit-plink2-clump.
  `all_{clumps,loci}.known_overlap.csv` adds which source matched each locus (`gwas_catalog`, `curated:<list>`).
  `--traits_of_interest` matches trait names and EFO/MONDO IDs (for ALS: EFO_0000253, MONDO_0004976).
- `known_loci/<analysis>.known_loci_replication.{tsv,json}`: every curated variant and every catalog row for the
  traits of interest looked up in the full sumstats (clumped or not): found, beta/SE/p, effect aligned to the reported
  risk allele, direction concordance and a sign test; the JSON also counts catalog rows per trait.
- `references/liftover/*.liftover.json`: per hg19 panel `.bim`, variants kept, unmapped, moved chromosome or out of order
- `magma/<analysis>.magma_genes.tsv` (genes with symbols, Bonferroni flag), `magma/<analysis>.magma_gene_sets.tsv`
  (all collections, Bonferroni within collection and across sets), `magma/<analysis>.magma_summary.json`;
  `magma/genes/*.genes.{out,raw}`. LD reference = `ld_panel`; annotation window `--magma_window` (default 35,10 kb).
- `run_plan.tsv`: every requested analysis × sumstats, run or skipped and why
- `manifest.json` (I/O standard v0)
