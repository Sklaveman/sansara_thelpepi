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
  sansara_inputs (rest, act; needs every check_library.ok) --+--> sansara (rest, act) --> results/sansara_<cond>/splice_aware_matrix.csv
```

Files in `results/<SRR>/` (logs, `benchmark_*.tsv`, `check_library_<SRR>.txt`) and `results/sansara_<cond>/` stay in the repo; heavy data goes to `data_root` (default `/projects/splicing/th_multiome_GSE282266`): `fastq/`, `cellranger/<SRR>/`, `loom/`.

## Setup (server)

1. Two envs. `sansara_env` holds every tool (`mamba env create -f envs/sansara_env_linux.yml`, then the velocyto build below). `snakemake_env` holds only Snakemake (`mamba env create -f envs/snakemake_env.yml`).
2. Install Cell Ranger (unpack from 10x, put it on `PATH`), download the `refdata-gex-GRCh38-*` reference, clone https://github.com/EvgenEgorov/SANSARA next to this repo. Set `cr_ref` and `sansara_dir` in `config/config.yaml` if the defaults are wrong.
3. Inside your `srun` session, activate `sansara_env` and call Snakemake by its full path. The rules' shell commands inherit `sansara_env`'s `PATH` (samtools, velocyto, sra-tools, python); the workflow checks at start that `prefetch`, `fasterq-dump`, `cellranger`, `samtools` and `velocyto` are on `PATH` and stops otherwise.

```
conda activate sansara_env
SM=~/miniforge3/envs/snakemake_env/bin/snakemake      # path of the snakemake in snakemake_env
```

Alternative, one env only: Snakemake can be installed into `sansara_env` itself. A dry-run solve of the Linux yml (conda part, linux-64, glibc 2.28) with `snakemake` added picks **Snakemake 7.32.4** (the version that fits python 3.9; I did not check why newer ones are excluded) and leaves every conda pin unchanged (python, numpy, pandas, scipy, scikit-learn, matplotlib, seaborn, scanpy, scvelo, anndata, pytorch, samtools, pysam, sra-tools, cython). Side effects: 98 more packages, `urllib3` 2.5.0 -> 1.26.19, and `h2`, `hpack`, `hyperframe`, `zstandard` removed. The pip packages (scvi-tools, velovi, velocyto) cannot be solved in a dry run, so their effect is unknown. The workflow passes its smoke test under both 7.32.4 and 9.27.2. On the server, look at the real diff first (`mamba install -n sansara_env snakemake=7.32.4 --dry-run`), save `conda env export -n sansara_env > sansara_env_backup.yml`, and run `pip check` afterwards. If you do this, call plain `snakemake` instead of `$SM`.

4. Local Mac: do not run the workflow for real (140 GB of downloads, hours of mapping). Use `python tests/smoke.py` or `-n`.

## Running

Always from the repo root, always with `--rerun-triggers mtime`.

Snakemake decides whether a job must run again by checking *triggers*. By default (Snakemake 7.8 and later) there are five: `mtime` (an output is missing or older than an input, like `make`), `input` (the set of input files changed since the last run), `params` (a rule parameter or config value changed), `code` (the rule's shell command or code text changed) and `software-env`. The last four compare against a record Snakemake keeps in `.snakemake/` of what it ran. With `--rerun-triggers mtime` only the first one is used. Why that matters here: a rerun of `cellranger` is 1.5 h per library, of `velocyto` 1.6 h, and with default triggers a small edit such as changing a comment inside the shell block, `threads` or `chemistry` would mark all 16 libraries of that rule as out of date. Also, library 1 was produced outside Snakemake, so it has no record at all; with `mtime` its files simply count as up to date as long as no input is newer. The price: with `mtime` Snakemake will **not** notice real changes you make, such as a different `--chemistry` or `--include-introns`. For those you must ask for the rerun yourself: `--forcerun cellranger` (and `--forcerun velocyto`, etc.). This explanation comes from the Snakemake docs as I know them; I have only tested the `mtime` behaviour on this workflow, not the default triggers.

```
$SM -n --rerun-triggers mtime                                  # dry run: lists jobs and why they would run
$SM --cores 8 --rerun-triggers mtime --resources downloads=1 disk_gb=300 results/SRR31395150/check_library.ok
$SM --cores 16 --rerun-triggers mtime --resources downloads=1 disk_gb=400 --keep-going     # all libraries + SANSARA
```

- `--cores N`: total CPUs Snakemake may use at once; keep it within your `srun` allocation. Heavy jobs use `threads` from the config (8), so `--cores 16` runs two at a time.
- `--resources downloads=1 disk_gb=N`: `sra` takes one `downloads`; `fastq` takes `disk_gb=160` (its peak disk use). With `disk_gb=300` at most one `fastq` job runs at a time, with 400 two. This only limits concurrent FASTQ conversions; it does not count BAMs or gzipped files waiting for Cell Ranger, so choose N with the free space in mind. Later rules have higher `priority`, so a started library is finished before a new one starts.
- `--keep-going`: continue with other libraries when one fails.
- Run it inside `tmux`/`nohup` so it survives a dropped connection. If it was killed, the next start may say the directory is locked: `$SM --unlock`.
- Single targets: any file, e.g. `$SM ... results/SRR31395148/check_library.ok` for one library, `.../loom/merged.loom`, `results/sansara_act/splice_aware_matrix.csv`.
- `--forcerun <rule>` redoes one rule. If `th_metadata.csv` or `library_map.csv` really change, use `--forcerun barcodes velocyto` (barcode lists and the GTF are `ancient()` inputs of velocyto, so touching them does not trigger a rerun).

### Testing on the first library (already finished before the workflow existed)

SRR31395150 was run with the old scripts and cleaned, so its BAM, matrices and loom exist but its `.sra`, FASTQ and the `cellsorted` BAM do not. That is fine: missing `temp()` files are not needed while their downstream outputs exist. Check first:

```
$SM -n --rerun-triggers mtime results/SRR31395150/check_library.ok
```

Expected jobs: `barcodes` (writes all 16 lists, content of the first unchanged) and `check_library`. Nothing for `sra`, `fastq`, `cellranger` or `velocyto`. If it lists `velocyto` or `cellranger` anyway, read the printed `reason:` and do not run; a file is probably older than one of its inputs (mtime), which `$SM --touch ... <target>` can fix after you have looked at it. Then run the real command; it should reproduce `check_library_SRR31395150.txt` with 0 FAIL.

For a library with nothing done, the first real test is a full run of one library: `$SM --cores 8 --rerun-triggers mtime --resources downloads=1 disk_gb=300 results/SRR31395148/check_library.ok`. Its `benchmark_*.tsv` files give time and peak memory per step.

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

```
cellranger count --id=<SRR> --sample=<SRR> --fastqs=<fastq/SRR/cr> --transcriptome=<cr_ref> \
  --chemistry=ARC-v1 --localcores=<threads> --create-bam=true --include-introns=true
```

run from inside `data_root/cellranger`. This is where barcode matching and UMI deduplication happen. Outputs the workflow tracks: `outs/per_sample_outs/<SRR>/{sample_alignments.bam,.bai,metrics_summary.csv}` and `outs/filtered_feature_bc_matrix/{matrix.mtx.gz,barcodes.tsv.gz,features.tsv.gz}`.

- `--create-bam=true` must be explicit in Cell Ranger 11. The BAM is **never filtered or deleted**.
- `--include-introns=true`: the data are nuclei (authors used cellranger-arc 2.0.2).
- Measured for SRR31395150: 1 h 30 min including gzip, `outs` 25 GB with the velocyto copy (BAM 11 GB), everything else under 1 GB.
- A killed run leaves `data_root/cellranger/<SRR>`; Cell Ranger decides whether it can resume it. Look at its message, delete the folder if it refuses.
- Memory use is not known yet: read `benchmark_03_cellranger.tsv` (`max_rss`) after the first run.

### `barcodes`

`scripts/barcodes.py` writes `data/barcodes/<SRR>.tsv` (one `ACGT...-1` per line) for all 16 libraries from `th_metadata.csv`, `rna_runs.csv` and `library_map.csv`. The authors' barcodes end in `-N`, N = library index 1-16; `library_map.csv` (`Run,library_index`, from GEO sample titles) says which SRR is library N. There is no cell-type or Donor0 filter here: every cell of the library is listed.

Safety checks: duplicate barcodes, `library_map` not covering exactly the 16 RNA runs, a timepoint mismatch between a run and its library. Two cells whose donor/timepoint label disagrees with their suffix are reported and kept in the library given by the suffix. The timepoint check cannot detect a donor swap, so do not edit `library_map.csv` without re-checking GEO.

### `velocyto`

`velocyto run -b data/barcodes/<SRR>.tsv -o <loom> -e <SRR> -@ <threads> <BAM> <GTF>`. Cell filtering happens here (only the authors' cells are counted); the BAM stays unfiltered. Output `loom/<SRR>.loom` with layers `spliced`, `unspliced`, `ambiguous` and cell IDs `<SRR>:<BC>x`.

velocyto first writes a barcode-sorted copy of the BAM (`cellsorted_sample_alignments.bam`, 13 GB for SRR31395150) next to the original; it is `temp()` and deleted after the loom exists. It needs `samtools` on `PATH`. Measured: 1 h 38 min (sorting about 33 min, counting about 65 min), loom 63 MB for 3,725 cells.

### `check_library`

```
python scripts/check_library.py SRR31395150 [--cr-out ...] [--loom-dir ...] [--barcodes ...] [--out ...]
```

Checks that the BAM (+ index), filtered matrix, loom and barcode list exist; what fraction of the authors' cells are in Cell Ranger's filtered cells and in the loom; that loom cells have spliced/unspliced counts; and prints key Cell Ranger metrics. The PASS/WARN/FAIL thresholds (90% / 50%) are rough guesses: read the numbers. The report is always written to `results/<SRR>/check_library_<SRR>.txt`; the flag `results/<SRR>/check_library.ok` is created only when nothing FAILed, and `sansara_inputs` needs all 16 flags.

### `merged_loom`, `sansara_inputs`

`scripts/make_sansara_inputs.py` has three modes: `--loom-only` builds `merged.loom` (all 16 looms, `CellID` renamed to `<SRR>_<BC>-1`, because the loom drops the sample name); `--cond {rest,act} --skip-loom` builds one contrast.

- `rest`: `Naive_rest` vs `Th1/Th2/Th17_rest`. `act`: `Naive_act` vs `Th1/Th2/Th17_act` + `TEM_act` + `TEM_act2`. Treg and TCM are excluded.
- Donor0 spike-in cells (`celltype_donor0 == "Donor0"`) are dropped from the inputs (they stay in the looms and BAMs).
- Writes `counts.mtx` (genes x cells), `gene_names.csv` (one name per line; duplicates get `-1`, `-2`), `metadata.csv` (`barcode` column, all `th_metadata` columns, `group` = `naive`/`effector`).
- Warns per run about authors' cells missing from the filtered matrix (they are dropped).
- `merged.loom` contains all cells (also Treg, TCM, Donor0); only the counts and metadata are filtered. Snakemake deletes the old file before rebuilding, so a stale merge cannot be reused.

### `sansara`

`python <sansara_dir>/pipeline/SANSARA_pipeline.py --loom-file merged.loom -wd results/sansara_<cond> --gene-names-file gene_names.csv --barcode-prefix "" --barcode-postfix "" <sansara_args>`. The empty prefix/postfix is deliberate (cells already have the same names in loom and metadata); the gene names file is passed explicitly because SANSARA's README gives a wrong default.

SANSARA flags (from its CLI): `--n-top-genes` (default 20000), `--n-pcs` (30), `--n-neighbors` (30), `--n-samples` (25), `--latent-time-scaling` (20), `--min-shared-counts` (1), `--output-file` (`splice_aware_matrix.csv`). `python <sansara_dir>/pipeline/SANSARA_pipeline.py --help` is authoritative. It trains VeloVI on all cells in the folder; runtime and memory at tens of thousands of cells are untested.

## Disk use

Per library only the working set stays: Cell Ranger BAM (+ index, about 11 GB for the first library), filtered matrix, metrics, loom (about 12 GB in all; about 190 GB for 16 by scaling, not measured). The `.sra` (9 GB), the raw and gzipped FASTQ (about 118 GB raw) and the velocyto sorted BAM (13 GB) are deleted by `temp()`. Consequence: re-running Cell Ranger with other settings needs a new download (about 67 min) and `fasterq-dump`.

## Diagnostics outside the workflow

`scripts/check_adapters.sh <SRR>` (`DRY_RUN=1` to preview, `ONLY=fastqc` or `ONLY=bam`): FastQC on the first `N_SPOTS` (default 1,000,000) spots of the cDNA read, read from the `.sra`, and soft-clipping statistics from a random `SAMPLE` fraction (default 0.001) of the BAM. Report `results/<SRR>/check_adapters_<SRR>.txt`, FastQC html/zip in `results/<SRR>/fastqc_<SRR>/`. Result for SRR31395150: no trimming needed (see `CLAUDE.md`). If the `.sra` was deleted, `fastq-dump` fetches those spots by accession, which needs network access. FastQC's built-in adapter list does not know 10x sequences, so the BAM part matters too.

## Testing locally

```
SNAKEMAKE=~/miniforge3/envs/snakemake_env/bin/snakemake python tests/smoke.py
```

About 2 minutes, with `sansara_env` activated. It builds a synthetic dataset (fake `th_metadata`, `library_map`, Cell Ranger matrices, tiny BAMs), runs `select_runs.py`, `barcodes.py`, real `velocyto run` and `make_sansara_inputs.py` and checks the outputs (barcode counts, no Donor0 cells, metadata barcodes in the merged loom, a wrong `library_map` is rejected). Then it runs the whole Snakemake workflow on 16 fake libraries with fake `prefetch`, `fasterq-dump` and `cellranger` (they copy the fixtures), real velocyto, and checks that temp files are gone, outputs match the direct run, a second run is a no-op (also after touching the barcode lists) and the SANSARA rule resolves. Without `snakemake` or velocyto the workflow part is skipped. It prints `SMOKE OK <tmp dir>`.

Not covered: real downloads, Cell Ranger, real data sizes, SANSARA itself (tested once separately on a synthetic 300-cell object).

## velocyto build on Linux (needed on the Ubuntu 20.04 server)

After `mamba env create`, `import velocyto` can fail with `undefined symbol: __log10_finite` (or `__sqrt_finite`). velocyto's `setup.py` compiles with `-ffast-math`, which makes gcc emit calls to functions that glibc 2.31 no longer exports. Setting `CFLAGS` is not enough, because `setup.py` appends `-ffast-math` after it. Rebuild from the source without that flag (on a node with internet):

```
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
| `$SM -n` lists `cellranger` or `velocyto` for a finished library | a file is older than an input (mtime); read the `reason:` lines before running anything |
| `Directory cannot be locked` | an earlier Snakemake run was killed: `$SM --unlock` |
| `fasterq-dump`: `disk-limit exeeded!` | temp/output disk too small or over quota; check `df -h`, quota |
| `import velocyto`: `undefined symbol: __log10_finite` / `__sqrt_finite` | pip build with `-ffast-math` on glibc >= 2.31; rebuild as above |
| `velocyto: [Errno 2] ... 'samtools'` | env not activated; `samtools` not on `PATH` |
| `import scanpy/scvelo` fails with a `libc++` / `__vector_base_common` error | `libcxx` too new; `conda install -n sansara_env "libcxx<19"` |
| `barcodes.py`: `timepoint mismatch for library N` | `library_map.csv` is wrong for that run |
| velocyto: `Main matrix cannot be empty` | no reads matched the barcode list, or the BAM lacks `CB`/`UB`/`NH` tags |
| `make_sansara_inputs.py`: `library_map does not cover all library indexes` | `library_map.csv` incomplete |
| it warns about cells missing from a filtered matrix | the authors' cell calling differs from your Cell Ranger run; those cells are dropped |
| SANSARA: "No overlapping cell barcodes" | cell naming mismatch between `metadata.csv` and `merged.loom`; `--forcerun merged_loom` and check the empty prefix/postfix is passed |
