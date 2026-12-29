"""Calibrate shift detection: simulate gradual evolution on the GTDB trees and run the whole iterative detection on every simulation.

Usage: python run_null_calibration.py [data_dir] [tree_dir] [simulations] [output.csv]
Defaults: 1,000 simulations under each of three models, about 10 minutes on one core. Needs gcc, numpy, pandas.
The robust scale is estimated again from every simulated data set, as in the real analysis.
"""
import ctypes
import subprocess
import sys
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from numpy.ctypeslib import ndpointer as nd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gcshift as g  # noqa: E402

DATA = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / "data"
TREES = Path(sys.argv[2]) if len(sys.argv) > 2 else DATA
N = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
OUT = sys.argv[4] if len(sys.argv) > 4 else "null_calibration.csv"
NUG, EPS, THR = 1e-3, 1e-4, np.array([4.0, 5.0, 6.0])

so = Path(tempfile.mkdtemp()) / "nc.so"
subprocess.run(["gcc", "-O3", "-w", "-shared", "-fPIC", "-o", str(so), str(HERE / "null_calibration.c"), "-lm"], check=True)
lib = ctypes.CDLL(str(so)); I, D, P = ctypes.c_int, ctypes.c_double, ctypes.POINTER
i4, f8, u1 = nd(np.int32), nd(np.float64), nd(np.uint8)
lib.detect.argtypes = [I, i4, f8, f8, u1, D, D, I, P(D), u1, f8, f8, P(I)]
lib.nullsim.argtypes = [I, i4, f8, u1, u1, D, D, D, I, I, f8, I, ctypes.c_uint64, I, f8, I, f8, I, P(I)]

sp = pd.read_csv(DATA / "species_table.csv.gz"); index = {a: i for i, a in enumerate(sp.accession)}
ok = ((sp.checkm2_completeness >= 70) & (sp.checkm2_contamination <= 5) & (sp.checkm_contamination <= 5)).values
gc = sp.gc_percentage.values; values = {0: gc, 1: np.log(gc / (100 - gc))}


def scale_and_root(t, v):
    """Robust scale of the branch contrasts and the Brownian-motion estimate at the root."""
    r = t["r"]; n = len(r); x = np.where((r >= 0) & ok[r], v[r], np.nan); s, k = D(0), I()
    lib.detect(n, t["p"].astype(np.int32), t["l"] + EPS, x, t["tip"].astype(np.uint8), NUG, 5.0, 0, ctypes.byref(s), np.zeros(n, np.uint8), np.zeros(n), np.zeros(n), ctypes.byref(k))
    p, length = t["p"], t["l"] + EPS; w1, w2 = np.zeros(n), np.zeros(n)
    for i in range(n):
        if t["tip"][i]:
            if x[i] != x[i]:
                continue
            m, var = x[i], NUG
        elif w1[i] > 0:
            m, var = w2[i] / w1[i], 1 / w1[i]
        else:
            continue
        if p[i] < 0:
            return s.value, m
        w = 1 / (var + length[i]); w1[p[i]] += w; w2[p[i]] += w * m


trees = {d: g.load_tree(TREES / f"{d}_r232.tree", index) for d in ("bac120", "ar53")}
rows = []; job = 0
for sim, det, label in ((0, 0, ("Brownian motion in GC", "GC")), (1, 1, ("Brownian motion in logit GC", "logit GC")), (1, 0, ("Brownian motion in logit GC", "GC"))):
    total = None
    for d, t in trees.items():
        n = len(t["p"]); r = t["r"]; s, root = scale_and_root(t, values[sim]); out = np.zeros((N, 16)); ev = np.zeros((200000, 3)); k = I()
        lib.nullsim(n, t["p"].astype(np.int32), t["l"] + EPS, t["tip"].astype(np.uint8), ((r >= 0) & ok[r]).astype(np.uint8), NUG, s, root, sim, det, THR, 3, 20260 + 1000 * (job // 2), N, out, 16, ev, 200000, ctypes.byref(k))
        job += 1
        total = out if total is None else np.where(np.isin(np.arange(16), (6, 9, 12, 15)), np.maximum(total, out), total + out)
    for h, th in enumerate((4, 5, 6)):
        rows += [(*label, th, i + 1, int(total[i, 4 + 3 * h]), int(total[i, 5 + 3 * h]), round(total[i, 6 + 3 * h], 3)) for i in range(N)]
        print(label, "threshold", th, "mean false shifts per simulation", total[:, 4 + 3 * h].mean(), "maximum", int(total[:, 4 + 3 * h].max()), flush=True)
pd.DataFrame(rows, columns=["simulated_model", "detection_scale", "threshold_SD", "simulation", "false_shifts", "false_shifts_at_least_10_points", "largest_change_points"]).to_csv(OUT, index=False)
