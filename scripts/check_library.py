"""Check the full-run results of ONE library (run after 01, 03, 04, 05 for that SRR).

Usage: python scripts/check_library.py SRR31395150 [--cr-out $DATA_ROOT/cellranger] [--loom-dir $DATA_ROOT/loom]
                                        [--barcodes data/barcodes] [--out results/<SRR>/check_library_<SRR>.txt]
Prints and saves a report; exit code 1 if any check FAILs. Thresholds are rough heuristics, not 10x or SANSARA rules.
"""
import argparse
import os
import atexit, time; _t0, _n = time.time(), __file__.split("/")[-1]; atexit.register(lambda: print(f"[time] {_n} finished in {time.time() - _t0:.0f}s"))
import csv
import gzip
import sys
from pathlib import Path

import loompy
import numpy as np

root = Path(__file__).resolve().parents[1]
data = Path(os.environ.get("DATA_ROOT", "/projects/splicing/th_multiome_GSE282266"))  # same default as data_root in config/config.yaml
ap = argparse.ArgumentParser()
ap.add_argument("srr")
ap.add_argument("--cr-out", default=os.environ.get("CR_OUT", str(data / "cellranger")))
ap.add_argument("--loom-dir", default=os.environ.get("LOOM", str(data / "loom")))
ap.add_argument("--barcodes", default=str(root / "data/barcodes"))
ap.add_argument("--out", default=None)
a = ap.parse_args()
srr = a.srr
out_path = Path(a.out or root / f"results/{srr}/check_library_{srr}.txt")
lines, status = [], {"FAIL": 0, "WARN": 0}


def say(level, msg):
    status[level] = status.get(level, 0) + 1
    lines.append(f"[{level}] {msg}")
    print(lines[-1])


def info(msg):
    lines.append(f"       {msg}"); print(lines[-1])


def graded(frac, what, ok=0.9, warn=0.5):
    level = "PASS" if frac >= ok else "WARN" if frac >= warn else "FAIL"
    say(level, f"{what}: {frac:.1%} (PASS >= {ok:.0%}, WARN >= {warn:.0%})")


outs = Path(a.cr_out) / srr / "outs"
# 1. files
bam_new = outs / "per_sample_outs" / srr / "sample_alignments.bam"
bam = bam_new if bam_new.exists() else outs / "possorted_genome_bam.bam"
mtx = outs / "filtered_feature_bc_matrix"
loom_file = Path(a.loom_dir) / f"{srr}.loom"
bc_file = Path(a.barcodes) / f"{srr}.tsv"
for name, p in [("BAM", bam), ("BAM index", Path(str(bam) + ".bai")), ("filtered barcodes", mtx / "barcodes.tsv.gz"),
                ("filtered matrix", mtx / "matrix.mtx.gz"), ("loom", loom_file), ("author barcode list", bc_file)]:
    if p.exists() and p.stat().st_size > 0:
        say("PASS", f"{name}: {p} ({p.stat().st_size / 1e6:.1f} MB)")
    else:
        say("FAIL", f"{name} missing or empty: {p}")
if status["FAIL"]:
    info("stopping: files missing")
    out_path.parent.mkdir(parents=True, exist_ok=True); out_path.write_text("\n".join(lines) + "\n"); sys.exit(1)

# 2. Cell Ranger cells vs the authors' cells for this library
authors = set(bc_file.read_text().split())
with gzip.open(mtx / "barcodes.tsv.gz", "rt") as f:
    cr_cells = set(f.read().split())
info(f"authors' cells: {len(authors)}; Cell Ranger filtered cells: {len(cr_cells)}")
graded(len(authors & cr_cells) / len(authors), "authors' cells found among Cell Ranger cells")
info(f"Cell Ranger cells not in the authors' list: {len(cr_cells - authors)} (expected: Donor0, doublets, cells the authors removed)")

# 3. Cell Ranger metrics (new per-sample layout), informational
mfile = outs / "per_sample_outs" / srr / "metrics_summary.csv"
if mfile.exists():
    want = {"Cells", "Median UMI counts per cell", "Median genes per cell", "Mean reads per cell", "Sequencing saturation",
            "Valid barcodes", "Confidently mapped to intronic regions", "Confidently mapped to exonic regions"}
    seen = set()
    with open(mfile, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            m = r["Metric Name"]
            if m in want and m not in seen:
                seen.add(m); info(f"{m}: {r['Metric Value']}")

# 4. loom
with loompy.connect(str(loom_file), validate=False) as ds:
    ids = [c.split(":", 1)[-1].rstrip("x").removesuffix("-1") for c in ds.ca.CellID]
    layers = list(ds.layers.keys())
    info(f"loom: {ds.shape[0]} genes x {ds.shape[1]} cells; layers {layers}; first ids {list(ds.ca.CellID[:2])}")
    if not {"spliced", "unspliced"} <= set(layers):
        say("FAIL", "loom lacks spliced/unspliced layers")
    sp = np.asarray(ds.layers["spliced"].sparse().sum(axis=0)).ravel()
    un = np.asarray(ds.layers["unspliced"].sparse().sum(axis=0)).ravel()
wanted = {b.removesuffix("-1") for b in authors}
graded(len(wanted & set(ids)) / len(wanted), "authors' cells present in the loom")
nz = (sp + un) > 0
graded(nz.mean(), "loom cells with any spliced/unspliced count")
info(f"median spliced / unspliced counts per cell: {np.median(sp):.0f} / {np.median(un):.0f}; total unspliced/spliced = {un.sum() / max(sp.sum(), 1):.2f} (nuclei: more unspliced than spliced is normal)")
if np.median(sp + un) < 500:
    say("WARN", f"median spliced+unspliced counts per cell is only {np.median(sp + un):.0f}")

info(f"summary: {status['FAIL']} FAIL, {status['WARN']} WARN")
out_path.parent.mkdir(parents=True, exist_ok=True)
out_path.write_text("\n".join(lines) + "\n")
print("saved", out_path)
sys.exit(1 if status["FAIL"] else 0)
