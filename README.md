# post-gwas-suite

One Nextflow pipeline for post-GWAS work. Give it a sheet of summary statistics and a sheet of reference files and
it harmonises every file to GWAS-SSF on hg38, then runs the analyses you switch on with `--analyses`. An analysis
whose references aren't there is skipped, with the reason in `run_plan.tsv`.

Status (0.1): HARMONIZE, LDSC h2 and LDSC rg work. Partitioned h2, MAGMA, SMR, Popcorn, meta-analysis, clumping
and PRS are registered and come next.

```bash
nextflow run . -profile docker \
    --sumstats_sheet sumstats_sheet.csv \
    --reference_sheet reference_sheet.csv \
    --analyses ldsc_h2,magma \
    --outdir results
```

Keep the pipeline in a path without spaces: Nextflow adds `bin/` to the container PATH unquoted, so a space in the
path breaks every `bin/` script under Docker.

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
| `ld_panel` | ldsc_h2, ldsc_rg (when no `ldsc_ref_ld`) | PLINK prefix, `{chr}` if split; LD scores are computed per chromosome |
| `hm3_snps` | ldsc_h2 (optional) | UCSC BED of SNPs to compute LD scores on (e.g. HapMap3 b38) |
| `ld_panel_keep` | ldsc_h2 (optional) | Sample list to subset the panel to one ancestry |

## Outputs

- `harmonize/<analysis>.harmonized.tsv.gz`: GWAS-SSF, hg38, QC'd; `harmonize/<analysis>.qc.json`
- `harmonize/liftover/<analysis>.liftover.json`: counts of unmapped, complemented and dropped variants
- `ldsc/ldsc_h2_results.tsv`: h2 (observed; liability for binary traits with `pop_prev`), intercept, ratio, λGC per analysis;
  `ldsc/h2/*.log`, `ldsc/sumstats/*.ldsc_prep.json` (SNP filtering counts), `ldsc/reference/*.json`
- `ldsc/ldsc_rg_results.tsv`: rg, SE, p, h2 and intercepts per trait pair (within ancestry); `ldsc/rg/*.log`.
  `--ldsc_rg_focal a,b` correlates a and b with every other trait; unset, all pairs. Add consortium sumstats as rows.
- `run_plan.tsv`: every requested analysis × sumstats, run or skipped and why
- `manifest.json` (I/O standard v0)
