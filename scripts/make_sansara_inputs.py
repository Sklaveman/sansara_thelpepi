"""Build SANSARA inputs (counts.mtx, gene_names.csv, metadata.csv) for one contrast, plus the merged loom.

Cells are named <SRR>_<BC>-1 in metadata, counts and merged loom, so SANSARA needs no prefix/postfix.
Donor0 spike-in cells are excluded. Groups: naive = Naive_<cond>; effector = Th1/Th2/Th17_<cond> and, for act, TEM_act + TEM_act2.
"""
import argparse
import os
import atexit, time; _t0, _n = time.time(), __file__.split("/")[-1]; atexit.register(lambda: print(f"[time] {_n} finished in {time.time() - _t0:.0f}s"))
from pathlib import Path

import anndata
import loompy
import numpy as np
import pandas as pd
from scipy import io, sparse

root = Path(__file__).resolve().parents[1]
data = Path(os.environ.get("DATA_ROOT", "/projects/splicing/th_multiome_GSE282266"))  # same default as data_root in config/config.yaml
ap = argparse.ArgumentParser()
ap.add_argument("--cond", choices=["rest", "act"], help="contrast; required unless --loom-only")
ap.add_argument("--loom-only", action="store_true", help="only build merged.loom (no contrast)")
ap.add_argument("--skip-loom", action="store_true", help="build the contrast inputs but not merged.loom")
ap.add_argument("--meta", default=str(root / "data/metadata"))
ap.add_argument("--cr-out", default=os.environ.get("CR_OUT", str(data / "cellranger")))
ap.add_argument("--loom-dir", default=os.environ.get("LOOM", str(data / "loom")))
ap.add_argument("--out", default=None, help="default results/sansara_<cond>")
a = ap.parse_args()
if not a.loom_only and not a.cond:
    ap.error("--cond is required unless --loom-only")
meta, loom_dir = Path(a.meta), Path(a.loom_dir)
lib_map = pd.read_csv(meta / "library_map.csv")


def merge_loom():
    # velocyto CellID is <sample>:<BC>x; rename to <SRR>_<BC>-1 to keep libraries distinct
    merged = loom_dir / "merged.loom"
    if not merged.exists():
        files = [str(loom_dir / f"{r}.loom") for r in lib_map["Run"]]
        loompy.combine(files, str(merged), key="Accession")
        with loompy.connect(str(merged)) as ds:
            # tolerate a "-1" already in the velocyto barcode
            ids = [c.split(":", 1)[0] + "_" + c.split(":", 1)[1].rstrip("x").removesuffix("-1") + "-1" for c in ds.ca.CellID]
            ds.ca.CellID = np.array(ids)
        print("wrote", merged)


if a.loom_only:
    merge_loom()
    raise SystemExit
out = Path(a.out or root / f"results/sansara_{a.cond}"); out.mkdir(parents=True, exist_ok=True)

th = pd.read_csv(meta / "th_metadata.csv", index_col=0)
run_of = dict(zip(lib_map["library_index"], lib_map["Run"]))
th["bc"] = th.index.str.rsplit("-", n=1).str[0]
th["run"] = th.index.str.rsplit("-", n=1).str[1].astype(int).map(run_of)
assert th["run"].notna().all(), "library_map does not cover all library indexes in th_metadata"
th["barcode"] = th["run"] + "_" + th["bc"] + "-1"

effector = {f"{t}_{a.cond}" for t in ("Th1", "Th2", "Th17")} | ({"TEM_act", "TEM_act2"} if a.cond == "act" else set())
th["group"] = np.where(th["celltype"] == f"Naive_{a.cond}", "naive", np.where(th["celltype"].isin(effector), "effector", ""))
# spike-in donor cells (celltype_donor0 == "Donor0") are dropped: one other individual, resting only
sel = th[(th["group"] != "") & (th["celltype_donor0"] != "Donor0")].set_index("barcode", drop=False)
assert set(sel["group"]) == {"naive", "effector"}, f"missing group, got {set(sel['group'])}"

# counts from each run's filtered matrix (genes x cells); keep only selected cells
blocks, names, genes = [], [], None
for run, g in sel.groupby("run"):
    d = Path(a.cr_out) / run / "outs/filtered_feature_bc_matrix"
    X = io.mmread(d / "matrix.mtx.gz").tocsc()
    bcs = pd.read_csv(d / "barcodes.tsv.gz", header=None)[0].tolist()
    feat = pd.read_csv(d / "features.tsv.gz", sep="\t", header=None)[1].tolist()
    assert genes is None or genes == feat, f"{run}: features differ between runs"
    genes = feat
    idx = {b: i for i, b in enumerate(bcs)}
    keep = [b for b in g["bc"] + "-1" if b in idx]
    if len(keep) < len(g): print(f"warn {run}: {len(g)-len(keep)} of {len(g)} cells not in filtered matrix")
    blocks.append(X[:, [idx[b] for b in keep]]); names += [f"{run}_{b}" for b in keep]
X = sparse.hstack(blocks).tocoo()
io.mmwrite(out / "counts.mtx", X)
(out / "gene_names.csv").write_text("\n".join(anndata.utils.make_index_unique(pd.Index(genes))) + "\n")
sel.loc[names].drop(columns=["bc"]).reset_index(drop=True).to_csv(out / "metadata.csv", index=False)
print(f"{a.cond}: {X.shape[1]} cells x {X.shape[0]} genes -> {out}", sel.loc[names, "group"].value_counts().to_dict())

if not a.skip_loom:
    merge_loom()
