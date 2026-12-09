# SANSARA on PRJNA1188017: splice-aware expression of human CD4+ T cells

Pipeline that computes **splice-aware gene expression matrices (saGEX)** with [SANSARA](https://github.com/EvgenEgorov/SANSARA) from the RNA part of a public 10x Multiome data set, to compare naive and effector CD4+ T cells:

- **activated naive vs activated effector**
- **resting naive vs resting effector**

## Data

- SRA BioProject **PRJNA1188017**, GEO series GSE282266: single-nucleus 10x Multiome (RNA + ATAC) of human CD4+ T cells, anti-CD3/CD28 activation time course (resting, 2.5 h, 5 h, 15 h) in 4 donors, 16 libraries. Only the 16 RNA runs are used; the ATAC and ChIP-seq runs are ignored.
- Article: Katko et al., *Gene regulatory network determinants of rapid recall in human memory CD4+ T cells*, Cell Reports 45, 117103 (2026) (`biblio/data_article.pdf`).
- Every library also contains ~8% cells from an unstimulated spike-in donor ("Donor0"). Those cells are **dropped** from the SANSARA inputs.
- Cell labels come from the authors' processed data (`data/metadata/th_metadata.csv`, 53,049 cells, already filtered by the repo owner). Effectors are Th1, Th2, Th17 and the two TEM clusters (`TEM_act`, `TEM_act2`); naive are `Naive_rest` / `Naive_act`; TCM and Treg are excluded. There is no resting TEM label, so the resting contrast is naive vs Th1/Th2/Th17.

## Pipeline

```
00 select RNA runs -> 01 download (SRA) -> 02 QC -> 03 cellranger count (BAMs kept)
 -> 04 per-run cell lists (from th_metadata) -> 05 velocyto -> 06 SANSARA inputs (+ merged loom) -> 07 SANSARA
```

Barcode matching and UMI deduplication happen inside `cellranger count`. BAM files are never filtered or deleted; cells are selected only through the barcode lists given to velocyto.

| Script | Purpose |
|---|---|
| `scripts/00_select_runs.py` | keep the 16 RNA-Seq runs from `SraRunTable.csv` |
| `scripts/01_download.sh` | `prefetch` + `fasterq-dump` |
| `scripts/02_qc.sh` | FastQC + MultiQC |
| `scripts/03_cellranger.sh` | `cellranger count` per run |
| `scripts/04_barcodes.py` | per-run barcode lists from `th_metadata.csv` |
| `scripts/05_velocyto.sh` | `velocyto run` per run |
| `scripts/06_make_sansara_inputs.py` | `counts.mtx`, `gene_names.csv`, `metadata.csv` per contrast, plus `merged.loom` |
| `scripts/07_run_sansara.sh` | run SANSARA; extra arguments are passed to it |
| `scripts/check_library.py` | validate the full-run results of one library (run after `05`) |
| `scripts/check_adapters.sh` | FastQC on the cDNA read and soft-clipping in the BAM (is adapter trimming needed?) |
| `scripts/config.sh` | shared settings (paths, threads, `CR_REF`, `DRY_RUN`), overridable via environment variables |

Full usage, every flag and caveats: **[`doc/TUTORIAL.md`](doc/TUTORIAL.md)**.

## Quick start

```bash
# environment: Linux server
conda env create -f envs/sansara_env_linux.yml     # (macOS: envs/sansara_env.yml)
conda activate sansara_env                          # activate, don't just call its python: velocyto needs samtools on PATH

# not conda-installable, needed on the server: Cell Ranger, a refdata-gex-GRCh38 reference, a clone of SANSARA
export CR_REF=/path/to/refdata-gex-GRCh38-...
export SANSARA_DIR=/path/to/SANSARA

python tests/smoke.py                               # ~100 s, no downloads: synthetic data through the Python scripts and velocyto

python scripts/00_select_runs.py
DRY_RUN=1 scripts/01_download.sh SRR31395150        # preview a stage; drop DRY_RUN to run it. Try one run first.
```

The rest of the run order is in the tutorial.

## Repository layout

| Path | Content |
|---|---|
| `scripts/` | pipeline scripts |
| `tests/smoke.py` | local smoke test (synthetic fixtures, real velocyto on tiny BAMs, dry runs of the shell stages) |
| `envs/` | conda environments (`sansara_env.yml` for macOS, `sansara_env_linux.yml` for Linux) |
| `data/metadata/` | `SraRunTable.csv`, `SRR_Acc_List.txt` (also lists ATAC/ChIP runs, do not use directly), `th_metadata.csv`, `library_map.csv` (SRR to library index, from GEO sample titles), `rna_runs.{csv,txt}` |
| `data/barcodes/` | per-run cell lists from `04`, git-ignored |
| `$DATA_ROOT/{fastq,cellranger,loom}` | heavy data, outside the repo; `DATA_ROOT` defaults to `/projects/splicing/th_multiome_GSE282266` (`scripts/config.sh`) |
| `results/` | pipeline outputs (QC, SANSARA inputs and saGEX), git-ignored |
| `biblio/` | the data article |
| `doc/` | `TUTORIAL.md` |
| `fig/`, `eval/` | placeholders, currently empty |
| `CLAUDE.md` | notes for Claude Code sessions (decisions, verified/unverified facts) |

## Status

Developed on a laptop; **the full pipeline has not been run on the real data yet**. Tested so far: the Python scripts and velocyto on synthetic data (`tests/smoke.py`); SANSARA end to end on a small synthetic object; and, on the server with `scripts/check_cellranger.sh`, the download of a 5M-spot subset, Cell Ranger 11.0.0 with the 2020-A reference (`ARC-v1`, introns on) and velocyto on its BAM. Not tested, to check on the first server run:

- whether Cell Ranger 11's per-sample BAM covers all reads of the cells, and the runtime of the full run (only a 5M-spot subset has been run);
- SANSARA's runtime and memory on tens of thousands of cells;
- whether `TEM_act` / `TEM_act2` correspond to the paper's MHC class II and CTL clusters (assumed, not checked);
- the final DE design (donor as covariate or pseudobulk) is not decided.

## References

- SANSARA: Lukyanov et al., *Splicing-aware scRNA-Seq resolution reveals execution-ready programs in effector Tregs*, PLoS Comput Biol 2025, doi:10.1371/journal.pcbi.1013682.
- Data: Katko et al., Cell Reports 45, 117103 (2026), doi:10.1016/j.celrep.2026.117103.
