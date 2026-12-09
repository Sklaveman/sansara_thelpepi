"""Keep only the RNA-Seq runs from SraRunTable.csv (the table also holds ATAC and ChIP runs)."""
import argparse
import atexit, time; _t0, _n = time.time(), __file__.split("/")[-1]; atexit.register(lambda: print(f"[time] {_n} finished in {time.time() - _t0:.0f}s"))
from pathlib import Path

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--meta", default=str(Path(__file__).resolve().parents[1] / "data/metadata"))
meta = Path(ap.parse_args().meta)

t = pd.read_csv(meta / "SraRunTable.csv")
rna = t[t["Assay Type"] == "RNA-Seq"].sort_values("Run")
assert len(rna) == 16, f"expected 16 RNA runs, got {len(rna)}"
rna[["Run", "Sample Name", "timepoint", "treatment", "Bytes"]].to_csv(meta / "rna_runs.csv", index=False)
(meta / "rna_runs.txt").write_text("\n".join(rna["Run"]) + "\n")
print(f"{len(rna)} RNA runs -> {meta/'rna_runs.txt'}")
