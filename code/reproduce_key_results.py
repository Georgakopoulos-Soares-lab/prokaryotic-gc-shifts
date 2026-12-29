"""Reproduce the main results from the GTDB trees and the tables in data/.

Usage: python reproduce_key_results.py [data_dir] [tree_dir]
tree_dir must hold ar53_r232.tree and bac120_r232.tree (see download_trees.sh).
Runs in about 10-20 minutes on one core. Needs numpy, pandas, scipy.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gcshift as g  # noqa: E402

DATA = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / "data"
TREES = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE.parent / "data"
report = []


def check(name, got, expected, tol=0):
    ok = abs(got - expected) <= tol; report.append(ok)
    print(f"{'ok  ' if ok else 'DIFF'} {name}: {got:.4g} (manuscript {expected})", flush=True)


sp = pd.read_csv(DATA / "species_table.csv.gz"); index = {a: i for i, a in enumerate(sp.accession)}
trees = [g.load_tree(TREES / f"{d}_r232.tree", index) for d in ("ar53", "bac120")]
for t in trees:
    t["tips"] = np.where(t["tip"])[0]
ok = ((sp.checkm2_completeness >= 70) & (sp.checkm2_contamination <= 5) & (sp.checkm_contamination <= 5)).values; gc = sp.gc_percentage.values; size = np.log2(sp.genome_size.values)
check("species representatives passing quality filters", ok.sum(), 174698)

# 1. abrupt shifts (see the note on tied branches in gcshift.detect_shifts)
found = set()
for name, t in zip(("ar53", "bac120"), trees):
    r = t["r"]; x = np.where((r >= 0) & ok[r], gc[r], np.nan); found |= {(name, int(i)) for i in np.where(g.detect_shifts(t, x)[0])[0]}
listed = pd.read_csv(DATA / "shifts.csv"); keys = list(zip(listed.tree, listed.node))
check("abrupt shifts listed in the paper", len(keys), 1587); check("abrupt shifts with ties resolved", len(found), 1626)
check("shared shifts", sum(k in found for k in keys), 1565); check("large shifts recovered", sum(k in found for k, b in zip(keys, listed.large_well_supported) if b), 684)

logit = np.log(gc / (100 - gc)); on_logit = set()
for name, t in zip(("ar53", "bac120"), trees):
    r = t["r"]; x = np.where((r >= 0) & ok[r], logit[r], np.nan); on_logit |= {(name, int(i)) for i in np.where(g.detect_shifts(t, x)[0])[0]}
check("shifts on logit-transformed GC, ties resolved (1,319 with the published rule)", len(on_logit), 1373); check("large shifts recovered on the logit scale, ties resolved (603 with the published rule)", sum(k in on_logit for k, b in zip(keys, listed.large_well_supported) if b), 607)

# 2. mutY in shifted lineages
q = pd.read_csv(DATA / "repair_gene_pairs.csv")
for kind, a, b in (("GC-losing", 61, 7), ("GC-gaining", 2, 40)):
    w = q[(q.group == kind)]; check(f"{kind}: lacks mutY", ((w.mutY_shifted == 0) & (w.mutY_relative == 1)).sum(), a); check(f"{kind}: uniquely has mutY", ((w.mutY_shifted == 1) & (w.mutY_relative == 0)).sum(), b)

# 3. scan of all COG families in species pairs
z = np.load(DATA / "cog_presence.npz"); M = np.unpackbits(z["packed"], axis=1)[:, : len(z["families"])].astype(bool); rows = z["species_row"]; fam = z["families"].astype(str); res = {}
for j in np.where((M.sum(0) >= 60) & ((~M).sum(0) >= 60))[0]:
    pr = g.species_pairs(trees, dict(zip(rows, M[:, j].astype(int))))
    if len(pr) >= 60:
        a, b = pr[:, 0].astype(int), pr[:, 1].astype(int); res[fam[j]] = (len(pr), *g.size_adjusted(gc[a] - gc[b], size[a] - size[b]))
S = pd.DataFrame(res, index=["pairs", "difference", "t"]).T
check("families tested", len(S), 3503); check("mutY rank", (S.t > S.t["COG1194"]).sum() + 1, 1); check("mutY size-adjusted GC difference", S.difference["COG1194"], 3.8, 0.06)

# 4. phylogenetic regression
keep = list(S.index); pos = {f: i for i, f in enumerate(fam)}
C = g.independent_contrasts(trees, np.column_stack([gc[rows], size[rows], M[:, [pos[f] for f in keep]]]).astype(float), {r: i for i, r in enumerate(rows)}, 0.99)
Y, Z = C[:, 0], C[:, 1]; Y = Y - Z * (Z @ Y) / (Z @ Z); X = C[:, 2:] - np.outer(Z, Z @ C[:, 2:]) / (Z @ Z); beta = (X * Y[:, None]).sum(0) / (X ** 2).sum(0)
se = np.sqrt(((Y[:, None] - X * beta) ** 2).sum(0) / (len(Y) - 2) / (X ** 2).sum(0)); tt = pd.Series(beta / se, index=keep)
check("regression: mutY effect (points)", beta[keep.index("COG1194")], 2.1, 0.06); check("regression: mutY rank", (tt > tt["COG1194"]).sum() + 1, 49)

# 5. eukaryotic comparison: GC at fourfold sites of Malassezia cuniculi, the only one of 20 species without mutY
m = pd.read_csv(HERE.parent / "source_data" / "suppfig2a_malassezia.csv"); k = m.mutY_present == 1; c = m[~k].iloc[0]
check("M. cuniculi fourfold GC (%)", c.fourfold_GC_pct, 69.6, 0.05); check("M. cuniculi fourfold GC expected (%)", np.polyval(np.polyfit(m.twofold_GC_pct[k], m.fourfold_GC_pct[k], 2), c.twofold_GC_pct), 79.2, 0.05)
# 6. outgroup comparison: GC after inferred loss and gain of mutY (KEGG species pairs)
o = pd.read_csv(HERE.parent / "source_data" / "fig4c_mutY_gain_loss.csv"); has, lacks = "GC_minus_outgroup_with_mutY", "GC_minus_outgroup_without_mutY"
for change, n, turned, a, other, b in (("loss", 255, lacks, -5.2, has, -1.6), ("gain", 50, has, 6.7, lacks, 1.4)):
    w = o[o.inferred_mutY_change == change]; check(f"inferred {change}: species pairs", len(w), n)
    check(f"inferred {change}: GC of the lineage that changed", w[turned].mean(), a, 0.05); check(f"inferred {change}: GC of its sister", w[other].mean(), b, 0.05)

# 7. distance from equilibrium in species with and without mutY
e = pd.read_csv(DATA / "equilibrium_gap_triplets.csv"); gap = "logit_gap_minus_similar_GC_median"; without, present = e[gap][e.mutY_present == 0], e[gap][e.mutY_present == 1]
check("triplets without mutY", len(without), 142); check("triplets with mutY", len(present), 820); check("equilibrium test, P", stats.mannwhitneyu(without, present).pvalue, 0.41, 0.005)

print(f"{sum(report)} of {len(report)} checks agree with the manuscript"); sys.exit(0 if all(report) else 1)
