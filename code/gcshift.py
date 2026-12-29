"""Core methods: tree parsing, detection of abrupt GC shifts, species pairs, gene-family scan, phylogenetic regression."""
import heapq
import re
import numpy as np

TOK = re.compile(r"\(|\)|,|;|:[0-9eE.+-]+|'[^']*'|[^(),:;']+")


def parse_newick(path):
    """Return parent, branch length and label arrays, ordered so that children precede parents and the root is last."""
    par, lab, ln, stack = [], [], [], []

    def new(p):
        par.append(p); lab.append(""); ln.append(0.0)
        return len(par) - 1

    cur = new(-1)
    for t in TOK.findall(open(path).read().strip()):
        if t == "(":
            stack.append(cur); cur = new(cur)
        elif t == ",":
            cur = new(stack[-1])
        elif t == ")":
            cur = stack.pop()
        elif t == ";":
            break
        elif t[0] == ":":
            ln[cur] = float(t[1:])
        else:
            lab[cur] = t.strip("'")
    n = len(par); order = np.arange(n)[::-1]; p = np.array(par)[order]
    return np.where(p >= 0, n - 1 - p, -1), np.array(ln)[order], np.array(lab, object)[order]


def load_tree(path, index):
    """index: dict mapping tip label to row number in the species table."""
    p, l, lab = parse_newick(path); n = len(p)
    tip = np.bincount(p[p >= 0], minlength=n) == 0
    r = np.full(n, -1); r[tip] = [index.get(x, -1) for x in lab[tip]]
    dep = np.zeros(n)
    for i in range(n - 2, -1, -1):
        dep[i] = dep[p[i]] + l[i]
    return dict(p=p, l=l, tip=tip, r=r, dep=dep)


def branch_contrasts(t, x, cut, nug=1e-3, eps=1e-4):
    """Brownian-motion estimate below and above every branch, treating cut branches as disconnected."""
    p, L, tip = t["p"].tolist(), (t["l"] + eps).tolist(), t["tip"].tolist(); n = len(p); INF = 1e300
    x, cut = x.tolist(), cut.tolist(); w1, w2 = [0.0] * n, [0.0] * n; mu, vd, mup, vup = [0.0] * n, [INF] * n, [0.0] * n, [INF] * n
    for i in range(n):
        if tip[i]:
            if x[i] == x[i]:
                mu[i], vd[i] = x[i], nug
        elif w1[i] > 0:
            mu[i], vd[i] = w2[i] / w1[i], 1 / w1[i]
        if p[i] >= 0 and not cut[i] and vd[i] < 1e299:
            pr = 1 / (vd[i] + L[i]); w1[p[i]] += pr; w2[p[i]] += pr * mu[i]
    for i in range(n - 1, -1, -1):
        q = p[i]
        if q < 0:
            continue
        a, b = w1[q], w2[q]
        if not cut[i] and vd[i] < 1e299:
            pr = 1 / (vd[i] + L[i]); a -= pr; b -= pr * mu[i]
        if p[q] >= 0 and not cut[q] and vup[q] < 1e299:
            pr = 1 / (vup[q] + L[q]); a += pr; b += pr * mup[q]
        if a > 1e-12:
            mup[i], vup[i] = b / a, 1 / a
    mu, vd, mup, vup = map(np.array, (mu, vd, mup, vup)); v = vd + vup + np.array(L); d = mu - mup; ok = v < 1e200
    return d, np.where(ok, d / np.sqrt(np.where(ok, v, 1)), 0)


def detect_shifts(t, x, threshold=5.0, max_rounds=60):
    """Iteratively cut branches whose contrast exceeds `threshold` robust standard deviations and is a local maximum.

    Two sister branches can explain a shift equally well. Contrasts are rounded so that such ties are recognised, and
    one branch of a tied pair is kept. The analysis in the paper compared unrounded values, so tied branches there were
    resolved by floating-point rounding: the paper lists 1,587 shifts and this version finds 1,626, of which 1,565 are shared.
    """
    p = t["p"]; n = len(p); cut = np.zeros(n, bool); par = np.where(p >= 0, p, n - 1)
    _, z = branch_contrasts(t, x, cut); sigma = np.median(np.abs(z[z != 0])) / 0.6745

    def childmax(v):
        m = np.zeros(n); np.maximum.at(m, p[:-1], v[:-1]); return m

    for _ in range(max_rounds):
        d, z = branch_contrasts(t, x, cut); a = np.round(np.abs(z) / sigma, 6); a[cut] = 0; a[-1] = 0
        mc = childmax(a); pick = (a > threshold) & (a >= np.maximum(np.maximum(mc, a[par]), mc[par]))
        a2 = np.where(pick, a, 0); pick &= (a >= childmax(childmax(a2))) & (a >= a2[par[par]])
        w = np.where(pick)[0]; keep = np.zeros(n, bool); haschild = np.zeros(n, bool)
        for i in w[np.argsort(-a[w], kind="stable")]:
            j = par[i]
            if not (keep[j] or keep[par[j]] or haschild[j] or haschild[i]):
                keep[i] = haschild[j] = True
        if not keep.any():
            break
        cut |= keep
    for _ in range(10):
        d, z = branch_contrasts(t, x, cut); bad = cut & (np.abs(z) / sigma < threshold)
        if not bad.any():
            break
        cut &= ~bad
    return cut, d, z / sigma


def species_pairs(trees, state, maxd=1.2):
    """Non-overlapping nearest pairs of species that differ in a binary state. Returns rows (has, lacks, distance)."""
    out = []
    for t in trees:
        p, dep = t["p"], t["dep"]; best = {}
        for i in t["tips"]:
            r = t["r"][i]
            if r in state:
                best[i] = [(dep[i], r) if state[r] == 1 else None, (dep[i], r) if state[r] == 0 else None]
        heap = sorted(best); seen = set(heap); heapq.heapify(heap)
        while heap:
            i = heapq.heappop(heap); b = best.pop(i, None)
            if b is None:
                continue
            if b[0] and b[1]:
                dist = b[0][0] + b[1][0] - 2 * dep[i]
                if dist <= maxd:
                    out.append((b[0][1], b[1][1], dist))
                continue
            j = p[i]
            if j < 0:
                continue
            if j in best:
                for k in (0, 1):
                    if b[k] and (best[j][k] is None or b[k][0] < best[j][k][0]):
                        best[j][k] = b[k]
            else:
                best[j] = b
            if j not in seen:
                seen.add(j); heapq.heappush(heap, j)
    return np.array(out)


def size_adjusted(dy, ds):
    """Intercept of dy on ds (difference at equal genome size) and its t statistic."""
    A = np.c_[np.ones(len(ds)), ds]; co = np.linalg.lstsq(A, dy, rcond=None)[0]; e = dy - A @ co
    return co[0], co[0] / np.sqrt((e @ e) / (len(e) - 2) * np.linalg.inv(A.T @ A)[0, 0])


def independent_contrasts(trees, M, rows, lam=1.0):
    """Standardised contrasts of the columns of M. rows: dict species -> row of M. Internal branches scaled by Pagel's lambda."""
    out = []
    for t in trees:
        p, l, dep = t["p"], t["l"], t["dep"]; val, var, kids = {}, {}, {}
        tips = {i: rows[t["r"][i]] for i in t["tips"] if t["r"][i] in rows}; mark = set()
        for i in tips:
            while i >= 0 and i not in mark:
                mark.add(i); i = p[i]
        for i in sorted(mark):
            if p[i] in mark:
                kids.setdefault(p[i], []).append(i)
        for i in sorted(mark):
            if i in tips:
                x, v, ln = M[tips[i]], 0.0, lam * l[i] + (1 - lam) * dep[i] + 1e-4
            else:
                k = kids[i]; x, v = val.pop(k[0]), var.pop(k[0])
                for c in k[1:]:
                    x2, v2 = val.pop(c), var.pop(c); s = v + v2; out.append((x - x2) / np.sqrt(s)); x = (x * v2 + x2 * v) / s; v = v * v2 / s
                ln = lam * l[i]
            val[i], var[i] = x, v + ln
    return np.array(out)
