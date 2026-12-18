# Pipeline tutorial

How to run the Snakemake workflow, what each rule does, and what can go wrong. Background and decisions are in `CLAUDE.md`; this file is the "how to".

## Overview

```
SraRunTable.csv --scripts/select_runs.py--> data/metadata/rna_runs.{csv,txt}      (run once, already done)

per library (16x):
  sra ----> fastq ----> cellranger ----> velocyto ----> check_library
  prefetch  fasterq-dump  count, BAM kept  loom of the     report + .ok flag
  (temp)    + gzip (temp)                  authors' cells

all libraries:
  barcodes (th_metadata + library_map -> data/barcodes/<SRR>.tsv, feeds velocyto)
  merged_loom ----------------------------------------------+
  sansara_inputs (needs every check_library.ok) --+--> sansara --> results/sansara_all/splice_aware_matrix.csv
```

The workflow is split by stage: `workflow/Snakefile` holds the shared settings, the tool check and the final target; `workflow/rules/library.smk` has the per-library rules (`sra`, `fastq`, `cellranger`, `barcodes`, `velocyto`, `check_library`); `workflow/rules/sansara.smk` has the SANSARA stage (`merged_loom`, `sansara_inputs`, `sansara`).

Log files go to `log/` (`log/<SRR>/{prefetch,fasterq,cellranger,velocyto}.log`, `log/sansara_all.log`), not to `results/`. Benchmarks (`benchmark_<step>.tsv`) and `check_library_<SRR>.txt` go to `results/<SRR>/`; SANSARA inputs and output to `results/sansara_all/`. All of these stay in the repo. Heavy data goes to `data_root` (default `/projects/splicing/th_multiome_GSE282266`): `fastq/`, `cellranger/<SRR>/`, `loom/`.

## Setup

One conda env, `sansara_env`, holds everything, Snakemake included.

```bash
mamba env create -f envs/sansara_env_linux.yml
```

Then:

1. Install Cell Ranger (unpack from 10x, put it on `PATH`), download the `refdata-gex-GRCh38-*` reference, clone https://github.com/EvgenEgorov/SANSARA next to this repo. Set `cr_ref` and `sansara_dir` in `config/config.yaml` if the defaults are wrong.
2. In your `srun` session, activate the env before running anything: `conda activate sansara_env`. Not just calling its python: the rules' shell commands need `samtools`, `velocyto`, `fasterq-dump` and `python` from the env on `PATH`. At start the workflow checks that `prefetch`, `fasterq-dump`, `cellranger`, `samtools` and `velocyto` are found and stops otherwise (not on a dry run `-n`).

## Running

Always from the repo root, always with `--rerun-triggers mtime`.

Snakemake decides whether a job must run again by checking *triggers*. By default there are five: `mtime` (an output is missing or older than an input, like `make`), `input` (the set of input files changed since the last run), `params` (a rule parameter or config value changed), `code` (the rule's shell command or code text changed) and `software-env`. The last four compare against a record Snakemake keeps in `.snakemake/` of what it ran. With `--rerun-triggers mtime` only the first one is used.

Why that matters here: a rerun of `cellranger` is 1.5 h per library and of `velocyto` 1.6 h. With the default triggers a small edit, such as a comment inside a shell block, `threads` or `chemistry`, would mark all 16 libraries of that rule as out of date. Library 1 was also produced outside Snakemake, so it has no record at all; with `mtime` its files count as up to date as long as no input is newer. The price: Snakemake will **not** notice real changes you make, such as a different `--chemistry` or `--include-introns`. For those, ask for the rerun yourself: `--forcerun cellranger` (and `--forcerun velocyto`, and so on). Only the `mtime` behaviour was tested on this workflow, not the default triggers.

```bash
snakemake -n --rerun-triggers mtime                                   # dry run of everything: lists jobs and why they would run
snakemake results/SRR31395150/check_library.ok --cores 8 --rerun-triggers mtime --resources downloads=1 disk_gb=300   # one library
snakemake all --cores 40 --rerun-triggers mtime --resources downloads=4 disk_gb=400 mem_mb=230000 --keep-going                      # all libraries + SANSARA
```

**Put the target first** (right after `snakemake`). `--rerun-triggers`, `--resources` and `--config` take several values, so a target written after them is swallowed as one of their values: `--resources downloads=1 disk_gb=300 results/x.ok` fails with `not enough values to unpack`, and `--rerun-triggers mtime libraries` with `invalid choice: 'libraries'`. Alternatively end the options with `--` and list the targets after it. No target means `all`.

### Running the stages separately

The workflow has two stages, each with its own target. SANSARA never starts unless you ask for it.

| Stage | Target | What runs |
|---|---|---|
| 1. libraries (`rules/library.smk`) | `libraries` | all 16 libraries: download -> FASTQ -> Cell Ranger -> velocyto -> check. No SANSARA job. |
| 1, one library | `results/<SRR>/check_library.ok` | the same for one library (plus the shared `barcodes` job) |
| 2. SANSARA (`rules/sansara.smk`) | `all` | merged loom, SANSARA inputs, SANSARA. Libraries that are done are skipped. |
| 2, inputs only | `results/sansara_all/counts.mtx` | `merged_loom` is not needed for these, only `sansara_inputs` |

```bash
# stage 1 now, e.g. overnight in tmux
snakemake libraries --cores 40 --rerun-triggers mtime --resources downloads=4 disk_gb=400 mem_mb=230000 --keep-going

# a few libraries only: list several targets
snakemake results/SRR31395148/check_library.ok results/SRR31395146/check_library.ok --cores 40 --rerun-triggers mtime --resources downloads=4 disk_gb=400 mem_mb=230000

# later, stage 2: check the plan first, it should list only merged_loom, sansara_inputs, sansara (and all)
snakemake all -n --rerun-triggers mtime
snakemake all --cores 8 --rerun-triggers mtime
```

Stage 2 needs the `check_library.ok` flag of **all 16** libraries (they gate the inputs). If a library is unfinished or failed, `snakemake all` will start its jobs too: read the dry-run before running. Running stage 1 first and stage 2 later is safe because finished outputs count as up to date (with `mtime`), and nothing is re-downloaded: the deleted `temp()` files are not needed for jobs that are already done.

- `--cores N`: total CPUs Snakemake may use at once; keep it within your `srun` allocation. Heavy jobs use `threads` from the config (8), so `--cores 16` runs two at a time (`--cores 40`: five, memory permitting).
- `--resources downloads=1 disk_gb=N`: `sra` takes one `downloads`; `fastq` takes `disk_gb=160` (its peak disk use). With `disk_gb=300` at most one `fastq` job runs at a time, with 400 two. This only limits concurrent FASTQ conversions; it does not count BAMs or gzipped files waiting for Cell Ranger, so choose N with the free space in mind. Later rules have higher `priority`, so a started library is finished before a new one starts.
- `--resources mem_mb=N`: `cellranger` claims `cr_mem_gb` GB (config, default 64; also passed to Cell Ranger as `--localmem`), `velocyto` claims 24 GB (measured peak 20 GB). Use N = node memory minus ~25 GB, e.g. `mem_mb=230000` for `srun --mem=256gb`. Without it Snakemake does not limit memory.
- `downloads=N` only limits parallel `prefetch` jobs. Downloads can run ahead of processing (the `.sra` files wait on disk, ~9 GB each), so with `--cores` = heavy jobs x 8 + N a single library is processed at a time while several download. One download took 67 min, another 5.6 h, so more parallel downloads may help; not tested.
- `--keep-going`: continue with other libraries when one fails.
- Run it inside `tmux` or with `nohup` so it survives a dropped connection. If it was killed, the next start may say the directory is locked: `snakemake --unlock`.
- Targets: a stage (`libraries`, `all`) or any output file, e.g. `results/SRR31395148/check_library.ok`, `<data_root>/loom/merged.loom`, `results/sansara_all/splice_aware_matrix.csv`; see the table below. No target means `all`.
- `--forcerun <rule>` redoes one rule. If `th_metadata.csv` or `library_map.csv` really change, use `--forcerun barcodes velocyto` (barcode lists and the GTF are `ancient()` inputs of velocyto, so merely rewriting them does not trigger a rerun).

### First test: the finished library 1

SRR31395150 was run with the earlier bash scripts and cleaned, so its BAM, matrices and loom exist but its `.sra`, FASTQ and `cellsorted` BAM do not. That is fine: missing `temp()` files are not needed while their downstream outputs exist. Check first:

```bash
snakemake results/SRR31395150/check_library.ok -n --rerun-triggers mtime
```

Expected jobs: `barcodes` (writes all 16 lists; the content for the first is unchanged) and `check_library`. Nothing for `sra`, `fastq`, `cellranger` or `velocyto`. If it lists `velocyto` or `cellranger` anyway, do not run it: read the printed `reason:` lines. A file is probably older than one of its inputs; once you understand why, `snakemake <target> --touch --rerun-triggers mtime` marks the existing outputs as up to date without running anything. Then run the real command; it should reproduce `check_library_SRR31395150.txt` with 0 FAIL.

### Second test: one fresh library

`snakemake results/SRR31395148/check_library.ok --cores 8 --rerun-triggers mtime --resources downloads=1 disk_gb=300`. Done (2026-12-10): prefetch 5 h 37 min, fasterq-dump + gzip 16 min, cellranger 1 h 59 min, velocyto 1 h 22 min with a peak of 20 GB (`max_rss`) and 1.8 cores on average. The `cellranger` benchmark is useless (44 MB, 0.2 s CPU): Cell Ranger's worker processes are not tracked, only the wall time is real; measure its memory with `top`/`ps` or `sacct` while it runs.

## Settings (`config/config.yaml`)

Override on the command line, e.g. `--config data_root=/other/path sansara_args="--n-top-genes 3000"`.

| Key | Default | Meaning |
|---|---|---|
| `data_root` | `/projects/splicing/th_multiome_GSE282266` | big-disk folder for `fastq/`, `cellranger/`, `loom/` |
| `cr_ref` | `/projects/cdr3_common/reference/single_cell/human_GRCh38_ver_2020-A` | Cell Ranger reference; `genes/genes.gtf` in it is also the velocyto GTF |
| `chemistry` | `ARC-v1` | `cellranger count --chemistry`; verified on the server for this data |
| `sansara_dir` | `../SANSARA` | clone of SANSARA, relative to the repo or absolute |
| `sansara_args` | empty | extra SANSARA flags; they go last and override the defaults |
| `threads` | `8` | threads per heavy job |
| `runs_file` | `data/metadata/rna_runs.txt` | the 16 RNA runs |

## Rules

### `sra`, `fastq`

`prefetch <SRR> -O <data_root>/fastq`, then `fasterq-dump <dir> -O <dir> -t <tmp> --split-files --include-technical -e <threads>` and gzip of each FASTQ into `fastq/<SRR>/cr/<SRR>_S1_L001_R{1,2}_001.fastq.gz` (the naming Cell Ranger expects; `pigz` if installed). Each raw FASTQ is deleted right after it is gzipped. `_1` is the 28 bp barcode+UMI read, `_2` the 90 bp cDNA read (verified).

- `-t` puts fasterq-dump's temp files on the big disk. Without it they go to the current directory and the run can stop with `disk-limit exeeded!` (error `rcTooBig` in `ncbi_error_report.txt`). If that appears again, check `df -h` and your quota.
- `--include-technical` keeps the barcode+UMI read, which SRA can store as a technical read.
- The raw FASTQ is huge: for SRR31395150 the `.sra` is 8.4 GB and the FASTQ are 45 GB + 73 GB (about 14x), which is why `fastq` declares `disk_gb=160`.
- `prefetch` of one run took about 67 minutes (about 9 GB).
- `.sra` and gzipped FASTQ are `temp()`: deleted when the job that consumes them has succeeded. The `.sra` goes after `fastq`; the gzipped FASTQ after `cellranger`. If a job fails, its inputs stay.

### `cellranger`

```bash
cellranger count --id=<SRR> --sample=<SRR> --fastqs=<fastq/SRR/cr> --transcriptome=<cr_ref> \
  --chemistry=ARC-v1 --localcores=<threads> --localmem=<cr_mem_gb> --create-bam=true --include-introns=true
```

run from inside `data_root/cellranger`. This is where barcode matching and UMI deduplication happen. Outputs the workflow tracks: `outs/per_sample_outs/<SRR>/{sample_alignments.bam,.bai,metrics_summary.csv}` and `outs/filtered_feature_bc_matrix/{matrix.mtx.gz,barcodes.tsv.gz,features.tsv.gz}`.

- `--create-bam=true` must be explicit in Cell Ranger 11. The BAM is **never filtered or deleted**.
- `--include-introns=true`: the data are nuclei (authors used cellranger-arc 2.0.2).
- Measured for SRR31395150: 1 h 30 min including gzip; `outs` 25 GB including the velocyto copy (BAM 11 GB), everything else under 1 GB.
- Snakemake creates the empty `outs/...` folders before the job, which Cell Ranger refuses (`is not a pipestance directory`). The rule therefore deletes `data_root/cellranger/<SRR>` unless it contains `_invocation` (a real run, which Cell Ranger resumes; the marker name is unverified).
- Memory use is not known: `--localmem` is `cr_mem_gb` (64, the 10x-docs figure from memory) and the benchmark does not see Cell Ranger's workers. Measure it on the server, then lower or raise `cr_mem_gb`. The Cell Ranger output is in `log/<SRR>/cellranger.log` after the first run.

### `barcodes`

`scripts/barcodes.py` writes `data/barcodes/<SRR>.tsv` (one `ACGT...-1` per line) for all 16 libraries from `th_metadata.csv`, `rna_runs.csv` and `library_map.csv`. The authors' barcodes end in `-N`, N = library index 1-16; `library_map.csv` (`Run,library_index`, from GEO sample titles) says which SRR is library N. There is no cell-type or Donor0 filter here: every cell of the library is listed.

Safety checks: duplicate barcodes, `library_map` not covering exactly the 16 RNA runs, a timepoint mismatch between a run and its library. Two cells whose donor/timepoint label disagrees with their suffix are reported and kept in the library given by the suffix. The timepoint check cannot detect a donor swap, so do not edit `library_map.csv` without re-checking GEO.

### `velocyto`

`velocyto run -b data/barcodes/<SRR>.tsv -o <loom> -e <SRR> -@ <threads> <BAM> <GTF>`. Cell filtering happens here (only the authors' cells are counted); the BAM stays unfiltered. Output `loom/<SRR>.loom` with layers `spliced`, `unspliced`, `ambiguous` and cell IDs `<SRR>:<BC>x`.

velocyto first writes a barcode-sorted copy of the BAM (`cellsorted_sample_alignments.bam`, 13 GB for SRR31395150) next to the original; it is `temp()` and deleted after the loom exists. It needs `samtools` on `PATH`. Measured: 1 h 38 min (sorting about 33 min, counting about 65 min), loom 63 MB for 3,725 cells.

### `check_library`

```bash
python scripts/check_library.py SRR31395150 [--cr-out ...] [--loom-dir ...] [--barcodes ...] [--out ...]
```

Checks that the BAM (+ index), filtered matrix, loom and barcode list exist; what fraction of the authors' cells are in Cell Ranger's filtered cells and in the loom; that loom cells have spliced/unspliced counts; and prints key Cell Ranger metrics. The PASS/WARN/FAIL thresholds (90% / 50%) are rough guesses: read the numbers. The report is always written to `results/<SRR>/check_library_<SRR>.txt`; the flag `results/<SRR>/check_library.ok` is created only when nothing FAILed, and `sansara_inputs` needs all 16 flags.

### `merged_loom`, `sansara_inputs`

`scripts/make_sansara_inputs.py` has three modes: `--loom-only` builds `merged.loom` (all 16 looms, `CellID` renamed to `<SRR>_<BC>-1`, because the loom drops the sample name); `--skip-loom` builds the SANSARA inputs.

- Cells: `naive` = `Naive_rest`/`Naive_act`; `effector` = `Th1/Th2/Th17_rest`/`_act` + `TEM_act` + `TEM_act2`; `Treg`. TCM is excluded. Resting and activated cells go into one run, so their values share one model and one scale; `metadata.csv` has `group`, `condition` (`rest`/`act`/`Treg`) and `timepoint` to subset later.
- Donor0 spike-in cells (`celltype_donor0 == "Donor0"`): all 1,527 are kept as group `Donor0` whatever their celltype (TCM_rest included), as a technical control that must be excluded from DE. They are in the looms and BAMs too.
- Writes `counts.mtx` (genes x cells), `gene_names.csv` (one name per line; duplicates get `-1`, `-2`), `metadata.csv` (`barcode` column, all `th_metadata` columns, `group` = `naive`/`effector`).
- Warns per run about authors' cells missing from the filtered matrix (they are dropped).
- `merged.loom` contains all cells (also TCM, Donor0); only the counts and metadata are filtered. Snakemake deletes the old file before rebuilding, so a stale merge cannot be reused.

### `sansara`

`python <sansara_dir>/pipeline/SANSARA_pipeline.py --loom-file merged.loom -wd results/sansara_all --gene-names-file gene_names.csv --barcode-prefix "" --barcode-postfix "" <sansara_args>`. The empty prefix/postfix is deliberate (cells already have the same names in loom and metadata); the gene names file is passed explicitly because SANSARA's README gives a wrong default.

SANSARA flags (from its CLI): `--n-top-genes` (default 20000), `--n-pcs` (30), `--n-neighbors` (30), `--n-samples` (25), `--latent-time-scaling` (20), `--min-shared-counts` (1), `--output-file` (`splice_aware_matrix.csv`). `python <sansara_dir>/pipeline/SANSARA_pipeline.py --help` is authoritative. It trains VeloVI on all cells in the folder; runtime and memory at tens of thousands of cells are untested.

## Disk use

Per library only the working set stays: Cell Ranger BAM (+ index, about 11 GB for the first library), filtered matrix, metrics, loom (about 12 GB in all; about 190 GB for 16 by scaling, not measured). The `.sra` (9 GB), the raw and gzipped FASTQ (about 118 GB raw) and the velocyto sorted BAM (13 GB) are deleted by `temp()`. Consequence: re-running Cell Ranger with other settings needs a new download (about 67 min) and `fasterq-dump`.

## Diagnostics outside the workflow

`scripts/check_adapters.sh <SRR>` (`DRY_RUN=1` to preview, `ONLY=fastqc` or `ONLY=bam`): FastQC on the first `N_SPOTS` (default 1,000,000) spots of the cDNA read, read from the `.sra`, and soft-clipping statistics from a random `SAMPLE` fraction (default 0.001) of the BAM. Report `results/<SRR>/check_adapters_<SRR>.txt`, FastQC html/zip in `results/<SRR>/fastqc_<SRR>/`. Result for SRR31395150: no trimming needed (see `CLAUDE.md`). If the `.sra` was deleted, `fastq-dump` fetches those spots by accession, which needs network access. FastQC's built-in adapter list does not know 10x sequences, so the BAM part matters too.

## Testing locally

```bash
conda activate sansara_env
python tests/smoke.py
```

About 2 minutes. It builds a synthetic dataset (fake `th_metadata`, `library_map`, Cell Ranger matrices, tiny BAMs), runs `select_runs.py`, `barcodes.py`, real `velocyto run` and `make_sansara_inputs.py` and checks the outputs (barcode counts, no Donor0 cells, metadata barcodes in the merged loom, a wrong `library_map` is rejected). Then it runs the whole Snakemake workflow on 16 fake libraries with fake `prefetch`, `fasterq-dump` and `cellranger` (they copy the fixtures), real velocyto, and checks that temp files are gone, outputs match the direct run, a second run is a no-op (also after touching the barcode lists) and the SANSARA rule resolves. Without `snakemake` or velocyto the workflow part is skipped. It prints `SMOKE OK <tmp dir>`.

Not covered: real downloads, Cell Ranger, real data sizes, SANSARA itself (tested once separately on a synthetic 300-cell object).

## velocyto build on Linux (needed on the Ubuntu 20.04 server)

After `mamba env create`, `import velocyto` can fail with `undefined symbol: __log10_finite` (or `__sqrt_finite`). velocyto's `setup.py` compiles with `-ffast-math`, which makes gcc emit calls to functions that glibc 2.31 no longer exports. Setting `CFLAGS` is not enough, because `setup.py` appends `-ffast-math` after it. Rebuild from the source without that flag (on a node with internet):

```bash
conda activate sansara_env
mkdir -p ~/velocyto_build && cd ~/velocyto_build
pip download velocyto==0.17.17 --no-deps --no-binary :all: --no-build-isolation -d .
tar xzf velocyto-0.17.17.tar.gz && cd velocyto-0.17.17
sed -i 's/, *"-ffast-math"//' setup.py
pip install --no-build-isolation --no-cache-dir --force-reinstall --no-deps .
cd ~ && python -c "import velocyto; print('ok', velocyto.__file__)"   # test from another folder, not the source folder
```

Without fast-math the compiled helper routines are slightly slower; `velocyto run` (the only part this pipeline uses) is not affected as far as we saw.

## Troubleshooting

| Symptom | Likely cause |
|---|---|
| `not on PATH: [...]` at start | `sansara_env` not activated in this shell, or Cell Ranger not on `PATH` |
| `snakemake: command not found` | `sansara_env` not activated, or Snakemake not installed in it yet (see Setup) |
| `snakemake -n` lists `cellranger` or `velocyto` for a finished library | a file is older than an input (mtime); read the `reason:` lines before running anything |
| `Directory cannot be locked` | an earlier Snakemake run was killed: `snakemake --unlock` |
| `fasterq-dump`: `disk-limit exeeded!` | temp/output disk too small or over quota; check `df -h`, quota |
| `import velocyto`: `undefined symbol: __log10_finite` / `__sqrt_finite` | pip build with `-ffast-math` on glibc >= 2.31; rebuild as above |
| `velocyto: [Errno 2] ... 'samtools'` | env not activated; `samtools` not on `PATH` |
| `import scanpy/scvelo` fails with a `libc++` / `__vector_base_common` error | `libcxx` too new; `conda install -n sansara_env "libcxx<19"` |
| `barcodes.py`: `timepoint mismatch for library N` | `library_map.csv` is wrong for that run |
| velocyto: `Main matrix cannot be empty` | no reads matched the barcode list, or the BAM lacks `CB`/`UB`/`NH` tags |
| `make_sansara_inputs.py`: `library_map does not cover all library indexes` | `library_map.csv` incomplete |
| it warns about cells missing from a filtered matrix | the authors' cell calling differs from your Cell Ranger run; those cells are dropped |
| SANSARA: "No overlapping cell barcodes" | cell naming mismatch between `metadata.csv` and `merged.loom`; `--forcerun merged_loom` and check the empty prefix/postfix is passed |
