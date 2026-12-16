from pathlib import Path
import csv, json, math, hashlib, collections, itertools, os
import numpy as np
from scipy.stats import combine_pvalues

def weighted_medians(y, weights):
    weights = np.atleast_2d(weights)
    order = np.argsort(y, kind='stable')
    ys = y[order]
    w = weights[:, order]
    cw = np.cumsum(w, axis=1)
    half = cw[:, -1] / 2
    lo = np.argmax(cw >= half[:, None] - 1e-10, axis=1)
    hi = np.argmax(cw > half[:, None] + 1e-10, axis=1)
    value = (ys[lo] + ys[hi]) / 2
    value[half <= 0] = np.nan
    return value

class Design:

    def __init__(self, rows, adjusted=False):
        self.rows = sorted(rows, key=lambda r: (r['patient'], r['sample_type'], r['sample15']))
        rows = self.rows
        self.y = np.array([r['expression'] for r in rows])
        self.z = np.array([r['carrier'] for r in rows], dtype=np.int8)
        self.types = np.array([r['sample_type'] for r in rows])
        pats = sorted({r['patient'] for r in rows})
        self.pats = pats
        self.pi = np.array([pats.index(r['patient']) for r in rows])
        self.indices = [np.flatnonzero(self.pi == i) for i in range(len(pats))]
        self.w = 1 / np.bincount(self.pi)[self.pi]
        assert np.allclose(np.bincount(self.pi, weights=self.w), 1)
        self.adjusted = adjusted
        groups = collections.defaultdict(list)
        for ix in self.indices:
            key = tuple(self.types[ix]) if adjusted else len(ix)
            groups[str(key)].append(ix)
        self.blocks = []
        for ix in groups.values():
            slots = np.array(ix)
            patterns = self.z[slots]
            uniq, counts = np.unique(patterns, axis=0, return_counts=True)
            ways = math.factorial(len(ix)) // math.prod((math.factorial(int(v)) for v in counts))
            self.blocks.append((slots, patterns, uniq, counts, ways))
        self.n_assignments = math.prod((b[-1] for b in self.blocks))

    def statistic(self, z, multipliers=None):
        z = np.atleast_2d(z)
        w = np.broadcast_to(self.w, z.shape).copy()
        if multipliers is not None:
            w *= multipliers[:, self.pi]
        if not self.adjusted:
            return weighted_medians(self.y, w * z) - weighted_medians(self.y, w * (1 - z))
        vals = []
        mass = []
        for t in sorted(set(self.types)):
            ix = self.types == t
            wg = w[:, ix]
            zg = z[:, ix]
            a = (wg * zg).sum(axis=1)
            b = (wg * (1 - zg)).sum(axis=1)
            d = weighted_medians(self.y[ix], wg * zg) - weighted_medians(self.y[ix], wg * (1 - zg))
            ok = (a > 0) & (b > 0)
            vals.append(np.where(ok, d, 0))
            mass.append(np.where(ok, a, 0))
        mass = np.array(mass)
        vals = np.array(vals)
        den = mass.sum(axis=0)
        return np.divide((mass * vals).sum(axis=0), den, out=np.full(z.shape[0], np.nan), where=den > 0)

    def draw_labels(self, rng, n):
        z = np.empty((n, len(self.y)), dtype=np.int8)
        for slots, patterns, uniq, counts, ways in self.blocks:
            if ways == 1:
                z[:, slots.ravel()] = patterns.ravel()
                continue
            order = np.argsort(rng.random((n, len(slots))), axis=1)
            z[:, slots.ravel()] = patterns[order].reshape(n, -1)
        return z

    def enumerate_labels(self):
        lists = []
        for slots, patterns, uniq, counts, ways in self.blocks:
            if ways == 1:
                lists.append([patterns])
                continue
            base = int(np.argmax(counts))
            other = [i for i in range(len(counts)) if i != base]
            out = []

            def rec(j, remaining, arr):
                if j == len(other):
                    out.append(arr.copy())
                    return
                k = other[j]
                for pos in itertools.combinations(remaining, int(counts[k])):
                    arr2 = arr.copy()
                    arr2[list(pos)] = uniq[k]
                    rec(j + 1, [x for x in remaining if x not in pos], arr2)
            rec(0, list(range(len(slots))), np.tile(uniq[base], (len(slots), 1)))
            assert len(out) == ways
            lists.append(out)
        for combo in itertools.product(*lists):
            z = self.z.copy()
            for block, pat in zip(self.blocks, combo):
                z[block[0].ravel()] = pat.ravel()
            yield z

def bh(rows):
    ix = sorted([i for i, r in enumerate(rows) if r['p'] != ''], key=lambda i: rows[i]['p'])
    last = 1
    for rank in range(len(ix), 0, -1):
        i = ix[rank - 1]
        last = min(last, rows[i]['p'] * len(ix) / rank)
        rows[i]['q'] = last
