from pathlib import Path
import csv, json, hashlib, collections, itertools, math
import numpy as np
from scipy.stats import combine_pvalues
from expression_statistics import Design, bh
N = 100000
PRIORITY = {**dict.fromkeys(['01', '03', '05', '09'], 0), **dict.fromkeys(['02', '04', '40'], 1), **dict.fromkeys(['06', '07'], 2)}

def selection(rows):
    groups = collections.defaultdict(list)
    for r in rows:
        assert r['inclusion'] == 'included' and (not r['exclusion_or_hold_reasons'])
        assert r['n_rna_aliquots'] == '1' and r['same_sample_vial_dna'] and (not r['rna_quality_categories'])
        assert r['sample_type'] == r['rna_aliquots'][13:15]
        groups[r['patient']].append(r)
    selected = []
    ledger = []
    for patient, rr in sorted(groups.items()):
        assert len({r['cohort'] for r in rr}) == 1
        ordered = sorted(rr, key=lambda r: (PRIORITY[r['sample_type']], r['rna_aliquots']))
        best = ordered[0]
        tied = sum((PRIORITY[r['sample_type']] == PRIORITY[best['sample_type']] for r in rr)) > 1
        selected.append(dict(best, sample15=best['source_sample15'], expression=float(best['expression']), carrier=int(best['recorded_focal_call_in_matched_dna'])))
        for r in ordered:
            ledger.append(dict(r, selected=int(r is best), priority=PRIORITY[r['sample_type']], n_eligible_specimens=len(rr), top_priority_tie=int(tied), selected_rna_aliquot=best['rna_aliquots'], selection_reason='selected' if r is best else 'lower_sample_type_priority' if PRIORITY[r['sample_type']] > PRIORITY[best['sample_type']] else 'full_RNA_barcode_tiebreak'))
    return (selected, ledger)

def analyze(rows, adjusted, cohort):
    d = Design(rows, adjusted=adjusted)
    assert len(d.pats) == len(rows) and np.all(d.w == 1)
    seed = int.from_bytes(hashlib.sha256(('one_sample_v1:' + cohort).encode()).digest()[:8], 'little')
    rng = np.random.default_rng(seed)
    z = d.z
    y = d.y
    obs = float(d.statistic(z)[0]) if 0 < z.sum() < len(z) else float('nan')
    rec = dict(scenario='sample_type_adjusted' if adjusted else 'main', cohort=cohort, n_patients=len(rows), n_carriers=int(z.sum()), n_comparators=int((1 - z).sum()), carrier_median=float(np.median(y[z == 1])) if z.any() else '', comparator_median=float(np.median(y[z == 0])) if (z == 0).any() else '', effect=obs if np.isfinite(obs) else '', p='', q='', method='not_evaluable', n_null=0, exceedances=0, seed=seed)
    if not np.isfinite(obs):
        return rec
    k = 0
    n = 0
    if d.n_assignments <= N:
        stream = iter(d.enumerate_labels())
        batches = iter(lambda: list(itertools.islice(stream, 128)), [])
        method = 'exact'
    else:
        batches = (d.draw_labels(rng, min(128, N - i)) for i in range(0, N, 128))
        method = 'monte_carlo'
    for batch in batches:
        stats = d.statistic(np.asarray(batch))
        assert np.all(np.isfinite(stats))
        k += int(np.count_nonzero(stats >= obs - 1e-12))
        n += len(stats)
    p = k / n if method == 'exact' else (k + 1) / (n + 1)
    rec.update(p=p, method=method, n_null=n, exceedances=k)
    return rec
