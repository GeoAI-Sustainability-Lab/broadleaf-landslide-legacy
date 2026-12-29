"""Recomputes every estimate from the tables in data/ and compares it with results/.

    python code/run_all.py                 recompute and compare (about 30 minutes on two cores)
    python code/run_all.py --draws 100     quick run with fewer bootstrap draws, only the estimates are compared
    python code/run_all.py --write         recompute and write results/
"""
import argparse
import importlib
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):          # the modules run side by side
    os.environ.setdefault(name, "1")

import numpy as np
import pandas as pd

import common

MODULES = ["site_classes", "terrain_susceptibility", "concentration", "settings", "distance_and_time", "recovery", "renewed_failure", "prediction", "statutory_areas", "forest_types"]
TOLERANCE = 1e-4


def run(name, draws):
    common.N_BOOT = draws
    module = importlib.import_module(name)
    if hasattr(module, "N_BOOT"):
        module.N_BOOT = draws
    start = time.time()
    E = module.main()
    return name, E.frame(), getattr(E, "tables", {}), time.time() - start


def compare(new, old, label, intervals=True):
    """Largest relative difference between two tables with the same rows."""
    assert list(new.columns) == list(old.columns) and len(new) == len(old), f"{label}: other rows or columns"
    n, worst = 0, 0.0
    for c in new.columns:
        a, b = new[c], old[c]
        if not pd.api.types.is_numeric_dtype(b):
            assert (a.fillna("").astype(str).to_numpy() == b.fillna("").astype(str).to_numpy()).all(), f"{label}: other text in {c}"
            continue
        if c in ("low", "high") and not intervals:
            continue
        a, b = a.to_numpy(float), b.to_numpy(float)
        assert (np.isnan(a) == np.isnan(b)).all(), f"{label}: missing values in {c}"
        k = ~np.isnan(a)
        n += int(k.sum())
        if k.any():
            worst = max(worst, float((np.abs(a[k] - b[k]) / np.maximum(np.abs(b[k]), 1e-3)).max()))
    print(f"{label:38s} {n:6d} values, largest relative difference {worst:.1e}", "OK" if worst <= TOLERANCE else "DIFFERENT")
    return worst <= TOLERANCE


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--draws", type=int, default=2000)
    p.add_argument("--write", action="store_true")
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--only", nargs="*", choices=MODULES, default=MODULES)
    a = p.parse_args()
    out, tables = {}, {}
    with ProcessPoolExecutor(a.jobs) as pool:
        for f in as_completed([pool.submit(run, m, a.draws) for m in a.only]):
            name, frame, extra, seconds = f.result()
            out[name], tables = frame, {**tables, **extra}
            print(f"{name:38s} {len(frame):6d} estimates in {seconds:.0f} s", flush=True)
    if a.write:
        common.RESULTS.mkdir(exist_ok=True)
        assert list(a.only) == MODULES, "results are written for all modules together"
        pd.concat([out[m] for m in MODULES]).to_csv(common.RESULTS / "estimates.csv", index=False, float_format="%.6g", lineterminator="\n")
        for name, t in tables.items():
            t.to_csv(common.RESULTS / name, index=False, float_format="%.6g", lineterminator="\n")
        return 0
    old, ok = pd.read_csv(common.RESULTS / "estimates.csv"), True
    for m in MODULES:
        if m in out:
            f = out[m].reset_index(drop=True)
            ok &= compare(f, old[old.section == f.section[0]].reset_index(drop=True), f.section[0], a.draws == 2000)
    for name, t in tables.items():
        ok &= compare(t.reset_index(drop=True), pd.read_csv(common.RESULTS / name), name)
    print("all values agree" if ok else "some values differ")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
