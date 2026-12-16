"""Per-gene summary of the saGEX matrix: how often each gene is non-zero in its _unspliced / _spliced column (SANSARA splits velocity*expression by velocity sign), overall and per group."""
import sys
import numpy as np
import pandas as pd

d = sys.argv[1] if len(sys.argv) > 1 else "results/sansara_all"
m = pd.read_csv(f"{d}/splice_aware_matrix.csv", index_col=0).astype(np.float32)
grp = pd.read_csv(f"{d}/metadata.csv").set_index("barcode").loc[m.index, "group"]
genes = sorted({c.rsplit("_", 1)[0] for c in m.columns})
u = m[[g + "_unspliced" for g in genes]] > 0
s = m[[g + "_spliced" for g in genes]] > 0
u.columns = s.columns = genes
out = pd.DataFrame({"frac_unspliced": u.mean(), "frac_spliced": s.mean(),
                    "mean_unspliced": m[[g + "_unspliced" for g in genes]].mean().values,
                    "mean_spliced": m[[g + "_spliced" for g in genes]].mean().values})
out["frac_nonzero"] = (u | s).mean()
for name, idx in grp.groupby(grp).groups.items():
    out[f"nonzero_{name}"] = (u | s).loc[idx].mean()
out.index.name = "gene"
out.sort_values("frac_nonzero", ascending=False).round(5).to_csv(f"{d}/gene_summary.csv")
print(out.shape, (out.frac_nonzero < 0.01).sum(), "genes nonzero in <1% cells")
