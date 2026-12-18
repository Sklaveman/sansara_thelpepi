# SANSARA stage, needs all libraries: merged loom -> one set of inputs (rest and act together) -> one SANSARA run.
# Included by workflow/Snakefile after library.smk (it needs the check_library flags). Logs go to log/.

rule merged_loom:
    # all cells of all libraries, CellIDs renamed to <SRR>_<BC>-1
    input: expand(D + "/loom/{srr}.loom", srr=SRRS), "data/metadata/library_map.csv"
    output: D + "/loom/merged.loom"
    shell: "python {SCRIPTS}/make_sansara_inputs.py --loom-only --meta data/metadata --loom-dir {D}/loom"


rule sansara_inputs:
    # counts.mtx / gene_names.csv / metadata.csv for all naive, effector and Treg cells plus the Donor0 spike-in cells (group Donor0, technical control)
    input:
        expand("results/{srr}/check_library.ok", srr=SRRS),
        "data/metadata/th_metadata.csv", "data/metadata/library_map.csv",
    output: expand("results/sansara_all/{f}", f=["counts.mtx", "gene_names.csv", "metadata.csv"])
    shell:
        "python {SCRIPTS}/make_sansara_inputs.py --skip-loom --meta data/metadata"
        " --cr-out {D}/cellranger --loom-dir {D}/loom --out results/sansara_all"


rule sansara:
    # empty prefix/postfix: cells are already named <SRR>_<BC>-1 in the loom and metadata. sansara_args go last and override.
    input:
        loom=D + "/loom/merged.loom",
        data=rules.sansara_inputs.output,
    output: "results/sansara_all/splice_aware_matrix.csv"
    params: sansara=config["sansara_dir"], extra=config["sansara_args"], wd="results/sansara_all"
    threads: THREADS    # snakemake sets OMP_NUM_THREADS to this (1 if unset)
    log: "log/sansara_all.log"
    benchmark: "results/sansara_all/benchmark_sansara.tsv"
    shell:
        """
        python {params.sansara}/pipeline/SANSARA_pipeline.py --loom-file {input.loom} -wd {params.wd} \
          --gene-names-file gene_names.csv --barcode-prefix "" --barcode-postfix "" {params.extra} > {log} 2>&1
        """
