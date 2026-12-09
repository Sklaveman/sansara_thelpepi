# Pipeline tutorial

How to run the scripts in `scripts/`, what each flag does, and what can go wrong. Background and decisions are in `CLAUDE.md`; this file is the "how to".

## Overview

```
SraRunTable.csv --00--> rna_runs.{csv,txt}
                              |
 01 download -> 02 QC -> 03 cellranger count -> $DATA_ROOT/cellranger/<SRR>/outs/{per_sample_outs/<SRR>/sample_alignments.bam, filtered_feature_bc_matrix/}
                              |
 th_metadata.csv + library_map.csv --04--> data/barcodes/<SRR>.tsv
                              |
 BAM + barcodes --05 velocyto--> $DATA_ROOT/loom/<SRR>.loom
                              |
 filtered matrices + looms + th_metadata --06--> $DATA_ROOT/loom/merged.loom + results/sansara_{rest,act}/{counts.mtx,gene_names.csv,metadata.csv}
                              |
                         07 SANSARA --> results/sansara_<cond>/splice_aware_matrix.csv
```

## Before you start

1. Activate the env **before** running anything (`conda activate sansara_env`). Calling its python directly is not enough: `velocyto` shells out to `samtools`, which must be on `PATH`.
2. On the server only: install Cell Ranger (unpack from 10x, add to `PATH`), download the `refdata-gex-GRCh38-*` reference, and clone https://github.com/EvgenEgorov/SANSARA next to this repo (or set `SANSARA_DIR`).
3. Local Mac: do not run `01`, `03` or `05` for real (140 GB of downloads, hours of mapping). Use `DRY_RUN=1` or the smoke test.

## Settings shared by the shell scripts (`scripts/config.sh`)

Every value can be overridden from the environment, e.g. `THREADS=32 scripts/03_cellranger.sh`.

| Variable | Default | Meaning |
|---|---|---|
| `ROOT` | repo root | base for the defaults below |
| `META` | `$ROOT/data/metadata` | metadata folder |
| `RUNS` | `$META/rna_runs.txt` | list of SRR accessions to process (written by `00`) |
| `DATA_ROOT` | `/projects/splicing/th_multiome_GSE282266` | big-disk folder for all heavy data (`fastq`, `cellranger`, `loom` below). Reports (`results/`), logs, barcode lists and the SANSARA inputs/results stay in the repo folder |
| `FASTQ` | `$DATA_ROOT/fastq` | downloads and FASTQs, one folder per SRR |
| `CR_OUT` | `$DATA_ROOT/cellranger` | Cell Ranger output, one folder per SRR |
| `BARCODES` | `$ROOT/data/barcodes` | per-run cell lists from `04` |
| `LOOM` | `$DATA_ROOT/loom` | velocyto output and `merged.loom` |
| `THREADS` | `8` | threads for each tool |
| `CR_REF` | empty | path to the Cell Ranger reference; **required** for `03` |
| `GTF` | `$CR_REF/genes/genes.gtf` | annotation for velocyto (should be the same as the Cell Ranger reference) |
| `CHEMISTRY` | `ARC-v1` | passed to `cellranger count --chemistry`; unverified (see caveats) |
| `FORCE` | `0` | stages `01`, `03`, `05` skip a run whose output already exists (FASTQ pair, Cell Ranger BAM + metrics, `<SRR>.loom`) and print `skip ...`; `FORCE=1` redoes it |
| `CLEAN_FASTQ` | `0` | `1`: `03` deletes each raw FASTQ right after gzipping it, and the gzipped FASTQ once the BAM exists (the `.sra` stays). Cuts the peak disk use; re-making FASTQ later needs `fasterq-dump` again |
| `DRY_RUN` | `0` | `1` prints each command prefixed with `+ ` instead of running it |

The shell scripts (`01`, `02`, `03`, `05`) take optional SRR accessions as arguments. With none they process every run in `RUNS`. **Always try one run first.**

Every script prints its wall-clock time when it ends: `[time] 05_velocyto.sh finished in 0h 12m 07s (exit 0)` for shell stages (also on failure, with the exit code), `[time] 04_barcodes.py finished in 3s` for Python ones. A script given several runs prints one total, so call it once per SRR (or one scheduler job per run) to time each run.

## Step by step

### `00_select_runs.py`: choose the RNA runs

```
python scripts/00_select_runs.py [--meta data/metadata]
```

Reads `SraRunTable.csv`, keeps `Assay Type == RNA-Seq` and writes `rna_runs.csv` (Run, Sample Name, timepoint, treatment, Bytes) and `rna_runs.txt` (accessions only). Asserts there are exactly 16 runs.

Caveat: `SRR_Acc_List.txt` contains 34 runs, including 16 scATAC and 2 ChIP-seq runs. Never feed it to the download step. Already run once; the outputs are in `data/metadata/`.

### `01_download.sh`: download

```
scripts/01_download.sh [SRR ...]          # DRY_RUN=1 to preview
```

For each run: `prefetch` into `$FASTQ`, then `fasterq-dump --split-files --include-technical -e $THREADS` into `$FASTQ/<SRR>/`. `--include-technical` is there because the 10x barcode+UMI read can be stored as a "technical" read; `--split-files` writes one file per read.

Caveats:
- **Disk use is much larger than the download.** SRA is a compressed binary format; FASTQ is plain text with a header line per read and one quality character per base. For SRR31395150 the `.sra` is 8.4 GB and the two FASTQ are 45 GB + 73 GB (about 14x). `03` then makes gzipped copies (compressed FASTQ is typically a third or a quarter of the text size; not measured here), and Cell Ranger adds a BAM and its own work files. Per library, keep the `.sra`, use `CLEAN_FASTQ=1`, and process libraries one after another (`01` then `03` per SRR) instead of downloading all 16 first.
- `fasterq-dump` needs scratch space of several times the FASTQ size and writes its temp files to the current directory by default; the script passes `-t $FASTQ/tmp` so they go to the big disk. If it stops with `disk-limit exeeded!` (error `rcTooBig` in `ncbi_error_report.txt`), the temp or output disk is too small or over quota: check `df -h` and your quota; `-x` (as the message suggests) shows the limits.
- `prefetch` of one run (about 9 GB) took about 67 minutes on the server (2026-12-07).
- ~7-10 GB per SRA file, ~140 GB total, and the FASTQs will need more space than the SRA files. Check disk space.
- **Check the output before continuing**: expect a 28 bp barcode+UMI read and a 90 bp cDNA read (118 bp per spot). If SRA did not keep the barcode read, nothing downstream works. File names (`<SRR>_1.fastq`, `<SRR>_2.fastq`, maybe `_3`) are assumed by `03`; if `_3` exists, the read order must be checked by length.

### `02_qc.sh`: FastQC and MultiQC

```
scripts/02_qc.sh
```

Runs FastQC on every `*.fastq*` under `$FASTQ` and MultiQC into `results/qc/`. Look at read lengths and the barcode read structure before mapping. Note it processes all FASTQs found, not a subsample, so it is slow on the full data.

### `03_cellranger.sh`: map, demultiplex, deduplicate

```
CR_REF=/path/to/refdata-gex-GRCh38-... scripts/03_cellranger.sh [SRR ...]
```

For each run: gzips `<SRR>_1/_2.fastq` into `$FASTQ/<SRR>/cr/<SRR>_S1_L001_R{1,2}_001.fastq.gz` (the naming Cell Ranger expects) and runs

```
cellranger count --id=<SRR> --sample=<SRR> --fastqs=... --transcriptome=$CR_REF \
  --chemistry=$CHEMISTRY --localcores=$THREADS --create-bam=true --include-introns=true
```

from inside `$CR_OUT`. This is the step that does barcode matching and UMI deduplication.

Flags that matter:
- `--create-bam=true`: velocyto needs the BAM (Cell Ranger 11: `outs/per_sample_outs/<SRR>/sample_alignments.bam`; older versions: `outs/possorted_genome_bam.bam`; `05_velocyto.sh` tries both). Keep all BAMs and their `.bai`; never delete or subset them.
- `--include-introns=true`: the data are nuclei and the authors used cellranger-arc 2.0.2, which counts intronic reads. The flag exists in newer Cell Ranger versions only; check yours.
- `--chemistry` (`CHEMISTRY` variable): multiome GEX libraries use the ARC whitelist, so `ARC-v1` is probably right for plain `cellranger count`, but this was **not verified**. If Cell Ranger autodetect or a different value works better, override with `CHEMISTRY=...`.

Caveats: the script processes runs one after another. To parallelize, call it once per SRR (e.g. one scheduler job per run). Memory/time per run were not measured; check 10x's current requirements for your Cell Ranger version. Fails early without `CR_REF` (unless `DRY_RUN=1`).

### `04_barcodes.py`: which cells to keep, per run

```
python scripts/04_barcodes.py [--meta data/metadata] [--th <th_metadata.csv>] [--out data/barcodes]
```

- `--meta`: folder with `th_metadata.csv`, `rna_runs.csv`, `library_map.csv`.
- `--th`: alternative path to the cell metadata (default `<meta>/th_metadata.csv`).
- `--out`: output folder; writes `<SRR>.tsv`, one barcode per line.

`th_metadata.csv` barcodes look like `ACGT...-N`, where N (1-16) is the authors' library index. `library_map.csv` (`Run,library_index`) says which SRR is library N. The script strips `-N` and writes `ACGT...-1`, the form Cell Ranger puts in the `CB` tag.

Safety checks: duplicate barcodes, `library_map` not covering exactly the 16 RNA runs, and timepoint mismatch between a run (from SRA) and its library (from `th_metadata`). Two cells whose donor/timepoint label disagrees with their suffix are reported; they stay in the library given by their suffix.

Caveat: the timepoint check cannot detect a donor swap. The mapping in `library_map.csv` came from GEO sample titles; do not edit it by hand without re-checking GEO.

### `05_velocyto.sh`: spliced/unspliced counts

```
scripts/05_velocyto.sh [SRR ...]
```

For each run: `velocyto run -b data/barcodes/<SRR>.tsv -o $LOOM -e <SRR> -@ $THREADS <bam> $GTF`.

- `-b`: restricts counting to the cells from `04` (this is where cell filtering happens; the BAM itself stays unfiltered).
- `-e <SRR>`: sample name; it ends up in loom cell IDs (`<SRR>:<BC>x`).
- Output: `$LOOM/<SRR>.loom` (layers `spliced`, `unspliced`, `ambiguous`).

Caveats: needs `samtools` on `PATH` (activate the env); velocyto sorts the BAM by cell barcode and writes `cellsorted_*.bam` next to the original (large; whether it is safe to delete afterwards was not checked, and never touch the original BAM). Expect it to be slow and memory hungry on full-size BAMs (not measured here, only tested on tiny BAMs). Use the same GTF as the Cell Ranger reference.

### `06_make_sansara_inputs.py`: build SANSARA inputs

```
python scripts/06_make_sansara_inputs.py --cond {rest,act} \
    [--meta data/metadata] [--cr-out $DATA_ROOT/cellranger] [--loom-dir $DATA_ROOT/loom] [--out results/sansara_<cond>]
```

- `--cond` (required): `rest` builds resting naive vs resting effectors (Th1/Th2/Th17_rest); `act` builds activated naive vs activated effectors (Th1/Th2/Th17_act + TEM_act + TEM_act2). Treg and TCM are excluded. Naive = `Naive_<cond>`.
- `--meta`: folder with `th_metadata.csv` and `library_map.csv`.
- `--cr-out`: Cell Ranger output folder; reads `<SRR>/outs/filtered_feature_bc_matrix/`.
- `--loom-dir`: folder with the 16 `<SRR>.loom` files; `merged.loom` is written here.
- `--out`: output folder (default `results/sansara_<cond>`).

What it writes to `--out`: `counts.mtx` (genes x cells), `gene_names.csv` (one name per line; duplicate gene symbols get a `-1`, `-2` suffix), `metadata.csv` (with a `barcode` column plus all `th_metadata` columns and a `group` column: `naive` / `effector`).

Cells are renamed `<SRR>_<BC>-1` everywhere (metadata, counts, merged loom), so SANSARA needs no barcode prefix/postfix.

Things it does on purpose:
- Drops **Donor0 spike-in cells** (`celltype_donor0 == "Donor0"`) from the inputs.
- Warns, per run, about cells in `th_metadata` that are missing from the filtered matrix (they are dropped from the output).
- Builds `merged.loom` once by combining the 16 looms and renaming cell IDs. If `merged.loom` already exists it is reused, **so delete it whenever the per-run looms change**.

Caveats: needs all 16 looms and filtered matrices (run it only after `03` and `05` are complete for every run); the two conditions are written separately, run it twice.

### `07_run_sansara.sh`: run SANSARA

```
scripts/07_run_sansara.sh <contrast_dir> [loom_file] [extra SANSARA flags...]
```

- `<contrast_dir>` (required): folder produced by `06`.
- `[loom_file]` (optional): used only if the second argument does not start with `-`; default `$LOOM/merged.loom`.
- Everything after that is passed straight to SANSARA and goes **last**, so it overrides the defaults below.
- `SANSARA_DIR` defaults to `../SANSARA` relative to the repo.

```
SANSARA_DIR=/path/to/SANSARA scripts/07_run_sansara.sh results/sansara_act
scripts/07_run_sansara.sh results/sansara_act --n-top-genes 3000 --n-pcs 20
scripts/07_run_sansara.sh results/sansara_act /other/merged.loom --n-samples 50
```

It always passes `--loom-file ... -wd <dir> --gene-names-file gene_names.csv --barcode-prefix "" --barcode-postfix ""`. The empty prefix/postfix is deliberate: it stops SANSARA from trying to infer them. The gene names file is passed explicitly (SANSARA's README gives the wrong default). Under `DRY_RUN=1` the empty `""` arguments are not visible in the printed command, but they are passed in a real run.

SANSARA flags (from its CLI): `--n-top-genes` (default 20000), `--n-pcs` (30), `--n-neighbors` (30), `--n-samples` (25), `--latent-time-scaling` (20), `--min-shared-counts` (1), `--output-file` (`splice_aware_matrix.csv`), plus `--counts-file`, `--metadata-file`, `--gene-names-file`. Run `python $SANSARA_DIR/pipeline/SANSARA_pipeline.py --help` for the authoritative list.

Output: `<dir>/splice_aware_matrix.csv`, cells x (`<gene>_unspliced`, `<gene>_spliced`). Caveat: it trains VeloVI (up to 500 epochs; the synthetic run used about 2 minutes on CPU for 300 cells) on all cells in the folder; runtime and memory at tens of thousands of cells are untested.

## Check one finished library (`check_library.py`)

After `01`, `03`, `04`, `05` for one run:

```
python scripts/check_library.py SRR31395150      # saves results/check_library_SRR31395150.txt, exit 1 on any FAIL
```

It checks that the BAM (+ index), filtered matrix, loom and author barcode list exist; what fraction of the authors' cells for this library are in Cell Ranger's filtered cells and in the loom; that loom cells have spliced/unspliced counts; and prints key Cell Ranger metrics. The PASS/WARN/FAIL thresholds (90% / 50%) are rough guesses, not 10x or SANSARA rules: read the numbers, not only the labels.

Skipping: `01`, `03` and `05` skip runs whose output already exists, so re-running the same command after a crash or for more runs is safe. The check is only "output file exists and is non-empty", so a half-written file from a killed job is not detected: delete it or use `FORCE=1`. A half-finished `cellranger count` folder has no BAM and is not skipped; `cellranger` itself then refuses or resumes depending on the state of that folder, so look at its message.

## Adapter and alignment check (`check_adapters.sh`)

Is trimming needed? For one finished library:

```
scripts/check_adapters.sh SRR31395150          # DRY_RUN=1 to preview; ONLY=fastqc or ONLY=bam for one part
```

1. FastQC on the first `N_SPOTS` (default 1,000,000) spots of the cDNA read, read from the `.sra` (no big FASTQ needed): module verdicts, adapter content, overrepresented sequences. FastQC's built-in adapter list does not know the 10x sequences, so a clean result there is only a partial answer.
2. Soft-clipping in the Cell Ranger BAM on a random `SAMPLE` fraction (default 0.001) of aligned reads: share of reads with 3'/5' clips of 10 or more bases, a histogram of 3' clip lengths, and the most common first 12 bases of clipped 3' ends (forward-strand reads). Reading the whole BAM takes minutes.

Report: `results/check_adapters_<SRR>.txt` (FastQC files in `results/fastqc_<SRR>/`). One dominant adapter-like clipped sequence or high FastQC adapter content would mean trimming is worth considering; poly-A or template-switch sequence at clipped ends is normal for 10x libraries. No thresholds from 10x are built in: read the numbers.

## Pre-flight check on the server (`check_cellranger.sh`)

Run this once after installing Cell Ranger and before the first real run. It answers the open questions in one go: does this Cell Ranger accept the reference, does the SRA FASTQ contain the 28 bp barcode+UMI read, and does `--chemistry ARC-v1` work.

```
export CR_REF=/path/to/human_GRCh38_ver_2020-A
DRY_RUN=1 scripts/check_cellranger.sh            # preview the steps
scripts/check_cellranger.sh                      # default run SRR31395150, first 5,000,000 spots
MAX_SPOTS=10000000 scripts/check_cellranger.sh SRR31395126
```

It (1) prints the Cell Ranger version, whether the CPU has `avx2` and the flags of `cellranger count`, plus the reference's `reference.json`; (2) downloads only the first `MAX_SPOTS` spots with `fastq-dump -X`; (3) prints the read lengths of each FASTQ (expect 28 and 90; this also shows which file is the barcode read, which `03_cellranger.sh` assumes is `_1`); (4) runs `03_cellranger.sh` on the subset, writing into `data/fastq/check` and `data/cellranger/check`; (5) prints `metrics_summary.csv`.

Everything it prints is also saved to `results/check_cellranger_<SRR>.txt` (the full Cell Ranger output goes to `results/check_cellranger_<SRR>_cellranger.log`, only its tail is in the report). That one small text file is what to send back when asking for help.

How to read it: it passes if Cell Ranger gets through alignment with your reference. A "too few cells" message at the end on a subset is expected. If it fails at the start with a reference error, the reference is not compatible and needs rebuilding with `cellranger mkref` (inputs: `$CR_REF/fasta/genome.fa` and `$CR_REF/genes/genes.gtf`). If the read lengths are not 28/90, or only one FASTQ file appears, stop and fix the download step before anything else. Delete `data/fastq/check` and `data/cellranger/check` afterwards.

## Running everything (server)

```
conda activate sansara_env
export CR_REF=/path/to/refdata-gex-GRCh38-...
export SANSARA_DIR=/path/to/SANSARA
python scripts/00_select_runs.py

# 1. try ONE run end to end first
scripts/01_download.sh SRR31395150
#    inspect FASTQ read lengths here (28 bp + 90 bp expected)
scripts/03_cellranger.sh SRR31395150
python scripts/04_barcodes.py
scripts/05_velocyto.sh SRR31395150

# 2. then all runs (one job per SRR on a cluster is better than a loop)
scripts/01_download.sh && scripts/02_qc.sh && scripts/03_cellranger.sh
python scripts/04_barcodes.py && scripts/05_velocyto.sh

# 3. inputs and SANSARA, once per contrast
python scripts/06_make_sansara_inputs.py --cond rest
python scripts/06_make_sansara_inputs.py --cond act
scripts/07_run_sansara.sh results/sansara_rest      # add SANSARA flags at the end if needed
scripts/07_run_sansara.sh results/sansara_act
```

Note `06` needs every run finished, so it cannot be tested on one run with the real `library_map.csv`.

## Testing locally

```
python tests/smoke.py
```

Takes ~100 s. It builds a synthetic dataset in a temp folder (fake `th_metadata`, `library_map`, Cell Ranger matrices, tiny BAMs) and runs `00`, `04`, a real `velocyto run`, and `06` on it, then checks outputs (barcode counts, no Donor0 cells, metadata barcodes present in the merged loom, a wrong `library_map` is rejected). It also runs `bash -n` on every shell script and a `DRY_RUN=1` pass of `01`, `02`, `03`, `05`, `07`. It prints `SMOKE OK <tmp dir>` on success.

What it does **not** cover: real downloads, Cell Ranger, real data sizes, SANSARA itself. SANSARA was tested separately once on a synthetic 300-cell object.

Preview any shell stage without running it:

```
DRY_RUN=1 CR_REF=/ref scripts/03_cellranger.sh SRR31395150
```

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

Without fast-math the compiled helper routines are slightly slower; `velocyto run` (the only part this pipeline uses) is not affected as far as we saw. Verified on the server: `velocyto run` then works on the Cell Ranger 11 BAM.

## Troubleshooting

| Symptom | Likely cause |
|---|---|
| `import velocyto`: `undefined symbol: __log10_finite` / `__sqrt_finite` | pip build with `-ffast-math` on glibc >= 2.31; rebuild as in the velocyto build section |
| `velocyto: [Errno 2] ... 'samtools'` | env not activated; `samtools` not on `PATH` |
| `import scanpy/scvelo` fails with a `libc++` / `__vector_base_common` error | `libcxx` too new; `conda install -n sansara_env "libcxx<19"` |
| `04_barcodes.py: missing .../library_map.csv` | the file is deleted or moved; it is tracked in `data/metadata/` |
| `04`: `timepoint mismatch for library N` | `library_map.csv` is wrong for that run |
| velocyto: `Main matrix cannot be empty` | no reads matched the barcode list, or the BAM lacks `CB`/`UB`/`NH` tags |
| `06`: `library_map does not cover all library indexes` | `library_map.csv` incomplete |
| `06` warns about cells missing from a filtered matrix | authors' cell calling differs from your Cell Ranger run; those cells are dropped |
| SANSARA: "No overlapping cell barcodes" | cell naming mismatch between `metadata.csv` and `merged.loom`; delete `merged.loom` and rerun `06`, check `07` still passes empty prefix/postfix |
