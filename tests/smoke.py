"""Local smoke test: synthetic fixtures through 00, 04, 06 and DRY_RUN of the shell stages. No downloads, no cellranger."""
import gzip, os, subprocess, sys, tempfile
from pathlib import Path

import loompy
import numpy as np
import pandas as pd
from scipy import io, sparse

root = Path(__file__).resolve().parents[1]
S = root / "scripts"
tmp = Path(tempfile.mkdtemp(prefix="smoke_"))
meta, cr, loomd = tmp / "meta", tmp / "cr", tmp / "loom"
meta.mkdir(); loomd.mkdir()
def py(script, *args):
    r = subprocess.run([sys.executable, str(S / script), *map(str, args)], capture_output=True, text=True)
    assert r.returncode == 0, f"{script} failed:\n{r.stderr[-1500:]}"
    return r.stdout


# 00: real SraRunTable -> 16 RNA runs, no ATAC/ChIP
(meta / "SraRunTable.csv").write_bytes((root / "data/metadata/SraRunTable.csv").read_bytes())
py("select_runs.py", "--meta", meta)
runs = pd.read_csv(meta / "rna_runs.csv")
assert len(runs) == 16 and set(runs["Run"]).isdisjoint({"SRR31395119", "SRR36097050"})

# fake 16 libraries: index N -> (donor, timepoint); run assigned by matching timepoint (fixture only, not the real mapping)
tps = ["0h", "2.5h", "5h", "15h"]
libs = {4 * d + t + 1: (f"d{d+1}", tp) for d in range(4) for t, tp in enumerate(tps)}
by_tp = {tp: list(runs.loc[runs["timepoint"] == tp, "Run"]) for tp in tps}
lib_map = pd.DataFrame([(by_tp[tp].pop(), n) for n, (_, tp) in libs.items()], columns=["Run", "library_index"])
lib_map.to_csv(meta / "library_map.csv", index=False)

rng = np.random.default_rng(0)
types = ["Naive_rest", "Naive_act", "Th1_rest", "Th17_act", "TEM_act", "TEM_act2", "TCM_act", "Treg"]
rows = []
for n, (donor, tp) in libs.items():
    for i, ct in enumerate(types * 2):
        bc = "".join(rng.choice(list("ACGT"), 12)) + f"{i:04d}"[:0]
        rows.append((f"{bc}{i:02d}-{n}", ct, "rest" if tp == "0h" else "act", tp, donor))
th = pd.DataFrame(rows, columns=["barcode", "celltype", "condition", "timepoint", "donor"]).set_index("barcode")
th["celltype_donor0"] = th["celltype"]
th.loc[th.index[::7], "celltype_donor0"] = "Donor0"  # fake spike-in cells
th.index.name = None
th.to_csv(meta / "th_metadata.csv")
assert th.index.is_unique

# fake cellranger matrices and velocyto looms (3 genes + 1 duplicate name)
genes = ["G1", "G2", "G3", "G3"]
for run, n in zip(lib_map["Run"], lib_map["library_index"]):
    cells = th.index[th.index.str.endswith(f"-{n}")].str.rsplit("-", n=1).str[0] + "-1"
    d = cr / run / "outs/filtered_feature_bc_matrix"; d.mkdir(parents=True)
    X = sparse.csr_matrix(rng.integers(0, 5, (len(genes), len(cells))))
    io.mmwrite(str(d / "matrix.mtx"), X)
    with open(d / "matrix.mtx", "rb") as f, gzip.open(d / "matrix.mtx.gz", "wb") as g: g.write(f.read())
    (d / "matrix.mtx").unlink()
    with gzip.open(d / "barcodes.tsv.gz", "wt") as f: f.write("\n".join(cells) + "\n")
    with gzip.open(d / "features.tsv.gz", "wt") as f: f.write("".join(f"E{i}\t{g}\tGene\n" for i, g in enumerate(genes)))
    layers = {"": X.toarray().astype("float32"), "spliced": X.toarray().astype("float32"), "unspliced": X.toarray().astype("float32")}
    loompy.create(str(loomd / f"{run}.loom"), layers, {"Gene": np.array(genes), "Accession": np.array([f"E{i}" for i in range(4)])},
                  {"CellID": np.array([f"{run}:{c.removesuffix('-1')}x" for c in cells])})

# 04
py("barcodes.py", "--meta", meta, "--out", tmp / "bc")

# real velocyto on tiny synthetic BAMs (replaces the fake looms) when velocyto + samtools are installed
import shutil
if shutil.which("velocyto") and shutil.which("samtools"):
    import pysam
    (tmp / "genes.gtf").write_text(
        'chr1\tt\tgene\t1001\t3000\t.\t+\t.\tgene_id "G1"; gene_name "GENE1";\n'
        'chr1\tt\ttranscript\t1001\t3000\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_name "GENE1";\n'
        'chr1\tt\texon\t1001\t1500\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; exon_number "1"; gene_name "GENE1";\n'
        'chr1\tt\texon\t2501\t3000\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; exon_number "2"; gene_name "GENE1";\n')
    for run in lib_map["Run"]:
        cells = (tmp / "bc" / f"{run}.tsv").read_text().split()
        reads = []
        for ci, cb in enumerate(cells):
            for j in range(80):  # velocyto peeks at >1000 reads to detect CB/UB tags, keep >1000 per BAM
                a = pysam.AlignedSegment(); a.query_name = f"{cb}_{j}"; a.query_sequence = "A" * 50; a.flag = 0; a.reference_id = 0
                a.reference_start, a.cigartuples = (1451, [(0, 49), (3, 1000), (0, 1)]) if j % 2 == 0 else (1600 + j, [(0, 50)])
                a.mapping_quality = 255; a.query_qualities = pysam.qualitystring_to_array("I" * 50)
                for k, v in (("CB", cb), ("UB", f"{ci:04d}{j:08d}"), ("NH", 1)): a.set_tag(k, v)
                reads.append(a)
        reads.sort(key=lambda r: r.reference_start)
        bam = tmp / f"{run}.bam"
        with pysam.AlignmentFile(str(bam), "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 10000}]}) as f:
            for r in reads: f.write(r)
        pysam.index(str(bam))
        (loomd / f"{run}.loom").unlink()
        r = subprocess.run(["velocyto", "run", "-b", str(tmp / "bc" / f"{run}.tsv"), "-o", str(loomd), "-e", run, "-@", "1", str(bam), str(tmp / "genes.gtf")],
                           capture_output=True, text=True, stdin=subprocess.DEVNULL, cwd=tmp)
        assert r.returncode == 0, r.stderr[-1500:]
    with loompy.connect(str(loomd / f"{lib_map['Run'][0]}.loom")) as ds:
        assert ds.ca.CellID[0].startswith(lib_map["Run"][0] + ":") and ds.ca.CellID[0].endswith("x")
        assert ds.layers["spliced"][:, :].sum() > 0 and ds.layers["unspliced"][:, :].sum() > 0
    print("real velocyto OK")
    REAL_LOOM = True
else:
    REAL_LOOM = False
total = sum(len((tmp / "bc" / f"{r}.tsv").read_text().split()) for r in lib_map["Run"])
assert total == len(th), (total, len(th))

# 04 must refuse a wrong mapping (swap two libraries with different timepoints)
bad = lib_map.copy(); bad.loc[[0, 1], "library_index"] = bad.loc[[1, 0], "library_index"].values
bad.to_csv(meta / "library_map.csv", index=False)
r = subprocess.run([sys.executable, str(S / "barcodes.py"), "--meta", str(meta), "--out", str(tmp / "bc2")], capture_output=True)
assert r.returncode != 0, "04 accepted a timepoint-mismatched library_map"
lib_map.to_csv(meta / "library_map.csv", index=False)

# 06 for both contrasts
for cond in ("rest", "act"):
    out = tmp / f"out_{cond}"
    py("make_sansara_inputs.py", "--cond", cond, "--meta", meta, "--cr-out", cr, "--loom-dir", loomd, "--out", out)
    md = pd.read_csv(out / "metadata.csv")
    X = io.mmread(out / "counts.mtx")
    names = (out / "gene_names.csv").read_text().split()
    assert X.shape == (len(names), len(md)) and names == ["G1", "G2", "G3", "G3-1"], (X.shape, names)
    assert "Donor0" not in set(md["celltype_donor0"])
    assert set(md["group"]) == {"naive", "effector"} and md["barcode"].is_unique
    bad = {"Treg", "TCM_act"} & set(md["celltype"]); assert not bad
    assert ("TEM_act2" in set(md["celltype"])) == (cond == "act")
with loompy.connect(str(loomd / "merged.loom")) as ds:
    ids = set(ds.ca.CellID)
assert set(md["barcode"]) <= ids, "metadata barcodes not found in merged loom"

# Snakemake workflow end to end: fake prefetch / fasterq-dump / cellranger (they copy the fixtures above), real velocyto and 04/06.
# Needs snakemake (installed in sansara_env) and real velocyto; skipped otherwise.
snk = shutil.which("snakemake")
if not (snk and REAL_LOOM):
    print("workflow test SKIPPED (needs snakemake and velocyto)")
else:
    proj, bindir = tmp / "proj", tmp / "bin"
    bindir.mkdir(); (proj / "data").mkdir(parents=True); (tmp / "ref/genes").mkdir(parents=True)
    shutil.copytree(meta, proj / "data/metadata"); shutil.copy(tmp / "genes.gtf", tmp / "ref/genes/genes.gtf")
    fakes = {
        "prefetch": 'mkdir -p "$3/$1"; echo sra > "$3/$1/$1.sra"',
        "fasterq-dump": 'srr=$(basename "$1"); for r in 1 2; do printf "@r\\nACGT\\n+\\nIIII\\n" > "$3/${srr}_$r.fastq"; done',
        "cellranger": ('for a; do case $a in --id=*) id=${a#--id=};; esac; done; s=$id/outs/per_sample_outs/$id; mkdir -p $s\n'
                       'cp "$FIX/$id.bam" $s/sample_alignments.bam; cp "$FIX/$id.bam.bai" $s/sample_alignments.bam.bai\n'
                       'printf "Category,Library Type,Grouped By,Group Name,Metric Name,Metric Value\\nCells,Gene Expression,,,Cells,10\\n" > $s/metrics_summary.csv\n'
                       'cp -r "$FIX/cr/$id/outs/filtered_feature_bc_matrix" $id/outs/'),
    }
    for name, body in fakes.items():
        (bindir / name).write_text("#!/bin/bash\nset -e\n" + body + "\n"); (bindir / name).chmod(0o755)
    wenv = {**os.environ, "PATH": f"{bindir}:{os.environ['PATH']}", "FIX": str(tmp)}
    base = [snk, "-d", str(proj), "-s", str(root / "workflow/Snakefile"), "--rerun-triggers", "mtime", "--config",
            f"data_root={proj / 'big'}", f"cr_ref={tmp / 'ref'}", "threads=1"]
    targets = [str(proj / "big/loom/merged.loom"), "results/sansara_rest/counts.mtx", "results/sansara_act/counts.mtx"]
    def snake(*extra, targets=targets):
        r = subprocess.run([*base, *extra, "--", *targets], env=wenv, capture_output=True, text=True, stdin=subprocess.DEVNULL)
        assert r.returncode == 0, "snakemake failed:\n" + (r.stdout + r.stderr)[-3000:]
        return r.stdout + r.stderr
    stage1 = snake("-n", targets=["libraries"])   # the library stage alone must not pull in any SANSARA job
    assert "check_library" in stage1 and not any(r in stage1 for r in ("sansara_inputs", "merged_loom", "rule sansara")), "libraries target includes SANSARA jobs"
    snake("--cores", "4", "--resources", "downloads=1", "disk_gb=1000")
    big = proj / "big"
    for run in lib_map["Run"]:
        assert (big / f"cellranger/{run}/outs/per_sample_outs/{run}/sample_alignments.bam").exists()
        assert (big / f"loom/{run}.loom").exists() and (proj / f"results/{run}/check_library.ok").exists()
        assert (proj / f"results/{run}/check_library_{run}.txt").exists()
        assert not (big / f"fastq/{run}/{run}.sra").exists(), "temp .sra not removed"
        assert not list((big / f"fastq/{run}").rglob("*.fastq*")), "temp FASTQ not removed"
        assert not (big / f"cellranger/{run}/outs/per_sample_outs/{run}/cellsorted_sample_alignments.bam").exists(), "temp sorted BAM not removed"
        assert (proj / f"results/{run}/benchmark_cellranger.tsv").exists()
        for step in ("prefetch", "fasterq", "cellranger", "velocyto"):
            assert (proj / f"log/{run}/{step}.log").exists(), f"missing log/{run}/{step}.log"
        assert not list((proj / f"results/{run}").glob("*.log")), "logs belong in log/, not results/"
    for cond in ("rest", "act"):
        assert (proj / f"results/sansara_{cond}/metadata.csv").read_bytes() == (tmp / f"out_{cond}/metadata.csv").read_bytes()
    assert "Nothing to be done" in snake("-n"), "second run is not a no-op (temp files missing must not trigger reruns)"
    for f in (proj / "data/barcodes").glob("*.tsv"): f.touch()   # newer barcode lists must not trigger velocyto reruns
    assert "Nothing to be done" in snake("-n"), "touching barcode lists triggers reruns"
    snake("-n", targets=["results/sansara_rest/splice_aware_matrix.csv"])   # the SANSARA rule resolves (not run: no SANSARA locally)
    print("snakemake workflow OK")
print("SMOKE OK", tmp)
