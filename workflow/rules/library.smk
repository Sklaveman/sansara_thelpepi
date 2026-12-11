# Per-library part: download -> FASTQ -> Cell Ranger (BAM kept) -> velocyto loom -> check.
# Included by workflow/Snakefile, which defines D, SCRIPTS, SRRS, SAMPLE, OUTS, THREADS and config.
# Logs go to log/<SRR>/, benchmarks and the check report to results/<SRR>/.


rule libraries:
    # stage target: all 16 libraries through velocyto and the check, without SANSARA (snakemake libraries)
    input: expand("results/{srr}/check_library.ok", srr=SRRS)


rule sra:
    output: temp(D + "/fastq/{srr}/{srr}.sra")
    log: "log/{srr}/prefetch.log"
    benchmark: "results/{srr}/benchmark_prefetch.tsv"
    resources: downloads=1          # snakemake --resources downloads=1 keeps one SRA download at a time
    priority: 1
    shell: "prefetch {wildcards.srr} -O {D}/fastq > {log} 2>&1"


rule fastq:
    # fasterq-dump needs -t on the big disk (default is the current dir); 28 bp barcode+UMI read = _1, 90 bp cDNA read = _2.
    # Raw text FASTQ is ~118 GB for one library, so each raw file is removed right after it is gzipped.
    input: D + "/fastq/{srr}/{srr}.sra"
    output:
        r1=temp(D + "/fastq/{srr}/cr/{srr}_S1_L001_R1_001.fastq.gz"),
        r2=temp(D + "/fastq/{srr}/cr/{srr}_S1_L001_R2_001.fastq.gz"),
    params: dir=D + "/fastq/{srr}", tmp=D + "/fastq/tmp/{srr}"
    threads: THREADS
    resources: disk_gb=160          # peak use of one library; with --resources disk_gb=N this limits parallel FASTQ jobs
    log: "log/{srr}/fasterq.log"
    benchmark: "results/{srr}/benchmark_fasterq.tsv"
    priority: 2
    shell:
        """
        mkdir -p {params.tmp} {params.dir}/cr
        fasterq-dump {params.dir} -O {params.dir} -t {params.tmp} --split-files --include-technical -e {threads} > {log} 2>&1
        z=gzip; command -v pigz >/dev/null && z="pigz -p {threads}"
        for r in 1 2; do
          $z -c {params.dir}/{wildcards.srr}_$r.fastq > {params.dir}/cr/{wildcards.srr}_S1_L001_R${{r}}_001.fastq.gz
          rm {params.dir}/{wildcards.srr}_$r.fastq
        done
        rm -r {params.tmp}
        """


rule cellranger:
    # --create-bam must be explicit in Cell Ranger 11. Introns counted because the data are nuclei. The BAM stays unfiltered.
    input: rules.fastq.output
    output:
        bam=SAMPLE + "/sample_alignments.bam",
        bai=SAMPLE + "/sample_alignments.bam.bai",
        metrics=SAMPLE + "/metrics_summary.csv",
        matrix=[OUTS + f"/filtered_feature_bc_matrix/{f}" for f in ("matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz")],
    params: fastqs=D + "/fastq/{srr}/cr", out=D + "/cellranger", ref=config["cr_ref"], chem=config["chemistry"]
    threads: THREADS
    resources: mem_mb=config["cr_mem_gb"] * 1000    # also passed as --localmem; peak memory not measured yet (benchmark misses Cell Ranger's workers)
    log: "log/{srr}/cellranger.log"
    benchmark: "results/{srr}/benchmark_cellranger.tsv"
    priority: 3
    shell:
        # Snakemake pre-creates the empty output dirs {params.out}/{wildcards.srr}/outs/..., and Cell Ranger refuses a dir that is not a pipestance
        # ("is not a pipestance directory"); wipe the dir unless it holds a real pipestance (_invocation, unverified marker name), which Cell Ranger resumes
        """
        L=$PWD/{log}; mkdir -p {params.out}; cd {params.out}
        [ -e {wildcards.srr}/_invocation ] || rm -rf {wildcards.srr}
        cellranger count --id={wildcards.srr} --sample={wildcards.srr} --fastqs={params.fastqs} --transcriptome={params.ref} \
          --chemistry={params.chem} --localcores={threads} --localmem={config[cr_mem_gb]} --create-bam=true --include-introns=true > $L 2>&1
        """


rule barcodes:
    # authors' cells per library (from th_metadata.csv and library_map.csv); all 16 at once, it takes seconds
    input: "data/metadata/th_metadata.csv", "data/metadata/library_map.csv", "data/metadata/rna_runs.csv"
    output: expand("data/barcodes/{srr}.tsv", srr=SRRS)
    shell: "python {SCRIPTS}/barcodes.py --meta data/metadata --out data/barcodes"


rule velocyto:
    # only the authors' cells; velocyto also writes a barcode-sorted copy of the BAM next to it, deleted afterwards (temp).
    # ancient(): rewriting the (unchanged) barcode lists or touching the GTF must not trigger a 1.5 h velocyto rerun;
    # if th_metadata.csv or library_map.csv really change, use --forcerun barcodes velocyto
    input:
        bam=rules.cellranger.output.bam,
        bc=ancient("data/barcodes/{srr}.tsv"),
        gtf=ancient(config["cr_ref"] + "/genes/genes.gtf"),
    output:
        loom=D + "/loom/{srr}.loom",
        sorted=temp(SAMPLE + "/cellsorted_sample_alignments.bam"),
    threads: THREADS
    resources: mem_mb=24000         # measured peak 20 GB (SRR31395148)
    log: "log/{srr}/velocyto.log"
    benchmark: "results/{srr}/benchmark_velocyto.tsv"
    priority: 4
    shell: "mkdir -p {D}/loom && velocyto run -b {input.bc} -o {D}/loom -e {wildcards.srr} -@ {threads} {input.bam} {input.gtf} > {log} 2>&1"


rule check_library:
    # the report is written even when a check FAILs; the .ok flag exists only if none failed, which gates the steps below
    input: bam=rules.cellranger.output.bam, matrix=rules.cellranger.output.matrix, loom=rules.velocyto.output.loom, bc="data/barcodes/{srr}.tsv"
    output: "results/{srr}/check_library.ok"
    params: report="results/{srr}/check_library_{srr}.txt"
    shell:
        "python {SCRIPTS}/check_library.py {wildcards.srr} --cr-out {D}/cellranger --loom-dir {D}/loom --barcodes data/barcodes"
        " --out {params.report} && touch {output}"
