"""Per-run barcode lists (cells to keep) from th_metadata.csv.

th_metadata barcodes look like ACGT...-N where N is the authors' library index.
Needs data/metadata/library_map.csv (Run,library_index): which SRR is library N. This is NOT derivable
from the files here (SraRunTable has no donor), fill it from GEO and keep it under version control.
Cell Ranger barcodes end in -1, so the output is ACGT...-1.
"""
import argparse
import atexit, time; _t0, _n = time.time(), __file__.split("/")[-1]; atexit.register(lambda: print(f"[time] {_n} finished in {time.time() - _t0:.0f}s"))
from pathlib import Path

import pandas as pd

root = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser()
ap.add_argument("--meta", default=str(root / "data/metadata"))
ap.add_argument("--th", default=None, help="default <meta>/th_metadata.csv")
ap.add_argument("--out", default=str(root / "data/barcodes"))
a = ap.parse_args()
meta = Path(a.meta)

th = pd.read_csv(a.th or meta / "th_metadata.csv", index_col=0)
assert th.index.is_unique, "duplicate barcodes in th_metadata"
th["bc"], th["lib"] = th.index.str.rsplit("-", n=1).str[0], th.index.str.rsplit("-", n=1).str[1].astype(int)

lib_map = meta / "library_map.csv"
if not lib_map.exists():
    raise SystemExit(f"missing {lib_map}: columns Run,library_index (confirm from GEO, do not guess)")
m = pd.read_csv(lib_map)
runs = pd.read_csv(meta / "rna_runs.csv").set_index("Run")
assert m["Run"].is_unique and m["library_index"].is_unique, "library_map has duplicates"
assert set(m["Run"]) == set(runs.index), "library_map must cover exactly the RNA runs"

# one library index = one (donor, timepoint); its timepoint must match the run's SRA timepoint
# majority label per library: a couple of cells carry a donor/timepoint label that disagrees with their suffix
dt = th.groupby("lib")[["donor", "timepoint"]].agg(lambda s: [s.mode()[0]])
for col in ("donor", "timepoint"):
    stray = th[th[col] != th["lib"].map(dt[col].str[0])]
    if len(stray): print(f"note: {len(stray)} cell(s) whose {col} differs from their library's majority:", list(stray.index))
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
for run, n in zip(m["Run"], m["library_index"]):
    assert dt.loc[n, "timepoint"] == [runs.loc[run, "timepoint"]], f"{run}: timepoint mismatch for library {n}"
    bcs = th.loc[th["lib"] == n, "bc"] + "-1"
    (out / f"{run}.tsv").write_text("\n".join(bcs) + "\n")
    print(run, f"lib {n}", dt.loc[n, "donor"][0], dt.loc[n, "timepoint"][0], len(bcs), "cells")
