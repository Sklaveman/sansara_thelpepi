# SANSARA on PRJNA1188017: splice-aware expression of human CD4+ T cells

Pipeline that computes **splice-aware gene expression matrices (saGEX)** with [SANSARA](https://github.com/EvgenEgorov/SANSARA) from the RNA part of a public 10x Multiome data set, to compare naive and effector CD4+ T cells:

- **activated naive vs activated effector**
- **resting naive vs resting effector**

## Data

- SRA BioProject **PRJNA1188017**, GEO series GSE282266: single-nucleus 10x Multiome (RNA + ATAC) of human CD4+ T cells, anti-CD3/CD28 activation time course (resting, 2.5 h, 5 h, 15 h) in 4 donors, 16 libraries. Only the 16 RNA runs are used; the ATAC and ChIP-seq runs are ignored.
- Article: Katko et al., *Gene regulatory network determinants of rapid recall in human memory CD4+ T cells*, Cell Reports 45, 117103 (2026) (`biblio/data_article.pdf`).
- Every library also contains ~8% cells from an unstimulated spike-in donor ("Donor0"). They are **kept in the SANSARA run as their own group `Donor0`** (technical control). Exclude them from every DE.
- Cell labels come from the authors' processed data (`data/metadata/th_metadata.csv`, 53,049 cells, already filtered by the repo owner). Effectors are Th1, Th2, Th17 and the two TEM clusters (`TEM_act`, `TEM_act2`); naive are `Naive_rest` / `Naive_act`; `Treg` is kept for later analyses; TCM is excluded. SANSARA runs once on all of them, resting and activated together. There is no resting TEM label, so the resting contrast is naive vs Th1/Th2/Th17.

## Pipeline

A Snakemake workflow in two parts (`workflow/rules/library.smk`: per library; `workflow/rules/sansara.smk`: the SANSARA stage), tied together by `workflow/Snakefile`, settings in `config/config.yaml`:

```
per library:  sra (prefetch) -> fastq (fasterq-dump, gzip) -> cellranger count (BAM kept) -> velocyto -> check_library
all libraries: barcodes (from th_metadata) -> merged_loom + sansara_inputs -> sansara (one run, all cells)
```

Barcode matching and UMI deduplication happen inside `cellranger count`. BAM files are never filtered or deleted; cells are selected only through the barcode lists given to velocyto. The `.sra`, FASTQ and velocyto's sorted BAM are `temp()` and deleted after use, leaving about 12 GB per library.

| Path | Purpose |
|---|---|
| `workflow/Snakefile` | shared definitions, tool check, final target; includes the two files below |
| `workflow/rules/library.smk` | per library: `sra`, `fastq`, `cellranger`, `barcodes`, `velocyto`, `check_library` (with `temp()`, `benchmark:` and resource limits) |
| `workflow/rules/sansara.smk` | all libraries: `merged_loom`, `sansara_inputs`, `sansara` |
| `config/config.yaml` | `data_root`, `cr_ref`, `chemistry`, `sansara_dir`, `sansara_args`, `threads` |
| `scripts/select_runs.py` | keep the 16 RNA-Seq runs from `SraRunTable.csv` (run once) |
| `scripts/barcodes.py` | per-run barcode lists from `th_metadata.csv` |
| `scripts/make_sansara_inputs.py` | `counts.mtx`, `gene_names.csv`, `metadata.csv` for the SANSARA run, and `merged.loom` |
| `scripts/check_library.py` | validate the results of one library |
| `scripts/check_adapters.sh` | standalone: FastQC on the cDNA read and soft-clipping in the BAM (is trimming needed?) |

Full usage, settings and caveats: **[`doc/TUTORIAL.md`](doc/TUTORIAL.md)**.

## Quick start

```bash
# one environment for everything, Snakemake included (Linux server; macOS: envs/sansara_env_mac.yml)
mamba env create -f envs/sansara_env_linux.yml
conda activate sansara_env                         # activate it: the rules use its samtools, velocyto, sra-tools
# existing env without Snakemake: see the Setup section of doc/TUTORIAL.md (mamba install -n sansara_env snakemake=7.32.4)

# not conda-installable: Cell Ranger (on PATH), a refdata-gex-GRCh38 reference, a clone of SANSARA -> set cr_ref / sansara_dir in config/config.yaml

python tests/smoke.py                              # ~2 min, no downloads: synthetic data through the whole workflow
snakemake -n --rerun-triggers mtime               # dry run
snakemake results/SRR31395150/check_library.ok --cores 8 --rerun-triggers mtime --resources downloads=1 disk_gb=300   # try one library first
snakemake libraries --cores 40 --rerun-triggers mtime --resources downloads=4 disk_gb=400 mem_mb=230000   # stage 1: all libraries, no SANSARA
snakemake all --cores 8 --rerun-triggers mtime                                              # stage 2: SANSARA (+ whatever is missing)
# the target goes right after `snakemake`: options like --resources swallow what follows them
```

The rest is in the tutorial.

## Repository layout

| Path | Content |
|---|---|
| `workflow/`, `config/`, `scripts/` | the Snakemake workflow, its settings, the Python scripts it calls |
| `tests/smoke.py` | local smoke test (synthetic fixtures, real velocyto on tiny BAMs, the whole workflow with fake download and Cell Ranger tools) |
| `R/make_seurat.R`, `tests/test_make_seurat.py` | one Seurat v5 object (53,049 cells; RNA counts + spliced/unspliced layers + saGEX assay) saved to `<data_root>/seurat/th_multiome.rds`; run `Rscript R/make_seurat.R` on the server (needs R packages Seurat, Matrix, data.table, rhdf5); local test on synthetic data |
| `envs/` | the one conda environment (`sansara_env_mac.yml`, `sansara_env_linux.yml`; both include Snakemake 7.32.4) |
| `data/metadata/` | `SraRunTable.csv`, `SRR_Acc_List.txt` (also lists ATAC/ChIP runs, do not use directly), `th_metadata.csv`, `library_map.csv` (SRR to library index, from GEO sample titles), `rna_runs.{csv,txt}` |
| `data/barcodes/` | per-run cell lists from `barcodes.py`, git-ignored |
| `<data_root>/{fastq,cellranger,loom}` | heavy data, outside the repo; `data_root` defaults to `/projects/splicing/th_multiome_GSE282266` (`config/config.yaml`) |
| `log/` | log files of every step: `log/<SRR>/{prefetch,fasterq,cellranger,velocyto}.log`, `log/sansara_all.log` |
| `results/<SRR>/` | per-library benchmarks (time, peak memory), check reports; `results/sansara_all/` holds the SANSARA inputs and saGEX |
| `biblio/` | the data article |
| `doc/` | `TUTORIAL.md` |
| `fig/`, `eval/` | placeholders, currently empty |
| `CLAUDE.md` | notes for Claude Code sessions (decisions, verified/unverified facts) |

## Status

Developed on a laptop. On the server, one library (SRR31395150) has been run end to end with the earlier bash scripts: Cell Ranger 11.0.0 with the 2020-A reference (`ARC-v1`, introns on), velocyto and `check_library.py` passed (0 FAIL), and no adapter trimming is needed (see `CLAUDE.md` for the numbers). The Snakemake workflow replacing those scripts is tested locally only (`tests/smoke.py`, fake download and Cell Ranger tools); it has not run on the server yet. Not tested, to check on the server:

- the workflow itself on the server, first by a dry run on the finished first library, then one fresh library;
- the other 15 libraries, and SANSARA's runtime and memory on tens of thousands of cells;
- whether `TEM_act` / `TEM_act2` correspond to the paper's MHC class II and CTL clusters (assumed, not checked);
- the final DE design (donor as covariate or pseudobulk) is not decided.

## References

- SANSARA: Lukyanov et al., *Splicing-aware scRNA-Seq resolution reveals execution-ready programs in effector Tregs*, PLoS Comput Biol 2025, doi:10.1371/journal.pcbi.1013682.
- Data: Katko et al., Cell Reports 45, 117103 (2026), doi:10.1016/j.celrep.2026.117103.
