"""Local test of R/make_seurat.R on tiny synthetic fixtures (no server data). Skipped without Rscript + Seurat + rhdf5."""
import gzip, subprocess, sys, tempfile
from pathlib import Path

import loompy
import numpy as np
import pandas as pd
from scipy import io, sparse

root = Path(__file__).resolve().parents[1]
probe = subprocess.run(["Rscript", "-e", "for (p in c('Seurat','Matrix','data.table','rhdf5')) library(p, character.only=TRUE)"], capture_output=True, text=True)
if probe.returncode:
    print("make_seurat test SKIPPED (needs Rscript with Seurat, Matrix, data.table, rhdf5)"); sys.exit(0)

tmp = Path(tempfile.mkdtemp(prefix="seurat_")); meta, big, san = tmp / "meta", tmp / "big", tmp / "san"
for d in (meta, big / "loom", san): d.mkdir(parents=True)
rng = np.random.default_rng(1)
runs = [f"SRR{i:03d}" for i in range(1, 5)]
pd.DataFrame({"Run": runs, "library_index": [1, 2, 3, 4]}).to_csv(meta / "library_map.csv", index=False)
genes, acc = ["G1", "G2", "G3", "G3"], ["E0", "E1", "E2", "E3"]  # duplicate symbol on purpose
rows, loom_ids, spl, uns = [], [], [], []
for run, n in zip(runs, range(1, 5)):
    bcs = ["".join(rng.choice(list("ACGT"), 8)) + f"{i:02d}" for i in range(6)]
    d = big / "cellranger" / run / "outs/filtered_feature_bc_matrix"; d.mkdir(parents=True)
    X = sparse.csr_matrix(rng.integers(1, 5, (4, 7)))  # 6 th cells + 1 cell th_metadata does not list
    io.mmwrite(str(d / "m.mtx"), X)
    with open(d / "m.mtx", "rb") as f, gzip.open(d / "matrix.mtx.gz", "wb") as g: g.write(f.read())
    with gzip.open(d / "barcodes.tsv.gz", "wt") as f: f.write("\n".join([f"{b}-1" for b in bcs] + ["TTTTTTTT99-1"]) + "\n")
    with gzip.open(d / "features.tsv.gz", "wt") as f: f.write("".join(f"{a}\t{g}\tGene Expression\n" for a, g in zip(acc, genes)))
    for i, b in enumerate(bcs):
        rows.append((f"{b}-{n}", 100 + i, 10 + i, 0.05, "Naive_rest" if i < 3 else "Th1_act", "Donor0" if i == 5 else ("Naive_rest" if i < 3 else "Th1_act"), "rest", "0h", f"d{n}"))
        loom_ids.append(f"{run}_{b}-1")
    spl.append(rng.integers(0, 9, (4, 6)).astype("float32")); uns.append(rng.integers(0, 9, (4, 6)).astype("float32"))
th = pd.DataFrame(rows, columns=["", "nCount_RNA", "nFeature_RNA", "mitoRatio", "celltype", "celltype_donor0", "condition", "timepoint", "donor"]).set_index("")
th.to_csv(meta / "th_metadata.csv")
S, U = np.hstack(spl), np.hstack(uns)
perm = [2, 0, 3, 1]  # loom rows in another order than Cell Ranger: must be matched by Accession
loompy.create(str(big / "loom/merged.loom"), {"": S[perm], "spliced": S[perm], "unspliced": U[perm]},
              {"Gene": np.array(genes)[perm], "Accession": np.array(acc)[perm]}, {"CellID": np.array(loom_ids)})
# SANSARA outputs: SRR-based names, the Donor0 cell dropped
keep = [i for i, c in enumerate(th["celltype_donor0"]) if c != "Donor0"]
sid = [loom_ids[i] for i in keep]
pd.DataFrame({"barcode": sid, "group": ["naive" if th["celltype"].iloc[i] == "Naive_rest" else "effector" for i in keep]}).to_csv(san / "metadata.csv", index=False)
sa = pd.DataFrame(rng.random((len(keep), 4)), index=pd.Index(sid, name="barcode"), columns=["G1_unspliced", "G1_spliced", "G2_unspliced", "G2_spliced"])
sa.to_csv(san / "splice_aware_matrix.csv")

r = subprocess.run(["Rscript", str(root / "R/make_seurat.R"), "--data-root", str(big), "--meta", str(meta), "--sansara", str(san)], capture_output=True, text=True)
assert r.returncode == 0, r.stderr[-2500:]
Path(tmp / "check.R").write_text(f"""
suppressPackageStartupMessages(library(Seurat))
o <- readRDS('{big}/seurat/th_multiome.rds'); th <- read.csv('{meta}/th_metadata.csv', row.names = 1)
stopifnot(identical(sort(colnames(o)), sort(rownames(th))), all(c('celltype','celltype_donor0','condition','timepoint','donor','mitoRatio','group','author_nCount_RNA') %in% names(o@meta.data)))
stopifnot(sum(is.na(o$group)) == 4, !anyNA(o$group[o$celltype_donor0 != 'Donor0']), all(unname(o$author_nCount_RNA) == th[colnames(o), 'nCount_RNA']))
stopifnot(identical(rownames(o), c('G1','G2','G3','G3-1')), all(unname(o$nCount_RNA) == unname(colSums(LayerData(o, layer = 'counts')))))
stopifnot(identical(sort(Layers(o[['RNA']])), c('counts','spliced','unspliced')), dim(o[['saGEX']])[2] == 20, ncol(o) == 24)
stopifnot(identical(rownames(o[['saGEX']]), c('G1-unspliced','G1-spliced','G2-unspliced','G2-spliced')), !any(grepl('^SRR', Cells(o[['saGEX']]))))
# layer values follow the cell: first cell of SRR001 is column 1 of the loom, row G1 (E0)
c1 <- rownames(th)[1]
stopifnot(LayerData(o, layer = 'spliced')['G1', c1] == {int(S[0, 0])}, LayerData(o, layer = 'unspliced')['G3', c1] == {int(U[2, 0])})
stopifnot(abs(LayerData(o[['saGEX']], layer = 'data')['G2-spliced', c1] - {sa.iloc[0]['G2_spliced']}) < 1e-6)
""")
c = subprocess.run(["Rscript", str(tmp / "check.R")], capture_output=True, text=True)
assert c.returncode == 0, c.stderr[-2500:]
print("make_seurat OK", tmp)
