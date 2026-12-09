# SANSARA stage, needs all libraries: merged loom -> per-contrast inputs (rest, act) -> SANSARA.
# Included by workflow/Snakefile after library.smk (it needs the check_library flags). Logs go to log/.

rule merged_loom:
    # all cells of all libraries, CellIDs renamed to <SRR>_<BC>-1
    input: expand(D + "/loom/{srr}.loom", srr=SRRS), "data/metadata/library_map.csv"
    output: D + "/loom/merged.loom"
    shell: "python {SCRIPTS}/make_sansara_inputs.py --loom-only --meta data/metadata --loom-dir {D}/loom"


rule sansara_inputs:
    # counts.mtx / gene_names.csv / metadata.csv for one contrast; Donor0 cells are dropped here
    input:
        expand("results/{srr}/check_library.ok", srr=SRRS),
        "data/metadata/th_metadata.csv", "data/metadata/library_map.csv",
    output: expand("results/sansara_{{cond}}/{f}", f=["counts.mtx", "gene_names.csv", "metadata.csv"])
    shell:
        "python {SCRIPTS}/make_sansara_inputs.py --cond {wildcards.cond} --skip-loom --meta data/metadata"
        " --cr-out {D}/cellranger --loom-dir {D}/loom --out results/sansara_{wildcards.cond}"


rule sansara:
    # empty prefix/postfix: cells are already named <SRR>_<BC>-1 in the loom and metadata. sansara_args go last and override.
    input:
        loom=D + "/loom/merged.loom",
        data=rules.sansara_inputs.output,
    output: "results/sansara_{cond}/splice_aware_matrix.csv"
    params: sansara=config["sansara_dir"], extra=config["sansara_args"], wd="results/sansara_{cond}"
    log: "log/sansara_{cond}.log"
    benchmark: "results/sansara_{cond}/benchmark_sansara.tsv"
    shell:
        """
        python {params.sansara}/pipeline/SANSARA_pipeline.py --loom-file {input.loom} -wd {params.wd} \
          --gene-names-file gene_names.csv --barcode-prefix "" --barcode-postfix "" {params.extra} > {log} 2>&1
        """
