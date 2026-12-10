#!/usr/bin/env python3
"""Test family feature enrichment; clusters with 5–6 genomes have low power.

Two-sided Fisher p-values sum hypergeometric table probabilities no greater
than the observed probability, with a relative tolerance of 1e-7. BH is
applied per cluster and source; direction follows the observed effect.
Pooling families across species clusters violates independence because related
species share functions, so pooled q-values are exploratory.
"""
import argparse
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

CLASSES = ('core', 'soft_core', 'shell', 'cloud', 'unclassified')
COLUMNS = ['cluster', 'source', 'annotation_id', 'annotation', 'n_families'] + ['n_' + c for c in CLASSES] + ['frac_accessory', 'odds_ratio', 'p_value', 'p_accessory', 'p_core', 'q_value', 'direction']
_LOG_FACTORIAL = np.array([0.0])
_LOG_TOLERANCE = np.log1p(1e-7)


def _log_factorials(n):
    global _LOG_FACTORIAL
    current = len(_LOG_FACTORIAL) - 1
    if n > current:
        extension = _LOG_FACTORIAL[-1] + np.cumsum(np.log(np.arange(current + 1, n + 1)))
        _LOG_FACTORIAL = np.concatenate((_LOG_FACTORIAL, extension))
    return _LOG_FACTORIAL


@lru_cache(maxsize=65536)
def _fisher_probabilities(a, b, c, d):
    if min(a, b, c, d) < 0:
        raise ValueError('Counts must be nonnegative')
    total, successes, draws = a + b + c + d, a + c, a + b
    lo, hi = max(0, draws - (total - successes)), min(draws, successes)
    x = np.arange(lo, hi + 1)
    lf = _log_factorials(total)
    log_pmf = (lf[successes] - lf[x] - lf[successes - x]
               + lf[total - successes] - lf[draws - x]
               - lf[total - successes - draws + x]
               - lf[total] + lf[draws] + lf[total - draws])
    pmf = np.exp(log_pmf)
    observed = a - lo
    greater = min(1.0, float(pmf[observed:].sum()))
    less = min(1.0, float(pmf[:observed + 1].sum()))
    two_sided = min(1.0, float(pmf[log_pmf <= log_pmf[observed] + _LOG_TOLERANCE].sum()))
    return greater, less, two_sided


def fisher_tail(a, b, c, d, alternative='greater'):
    """Hypergeometric tail for [[a,b],[c,d]], conditional on margins."""
    probabilities = _fisher_probabilities(a, b, c, d)
    return probabilities[0] if alternative == 'greater' else probabilities[1]


def fisher_two_sided(a, b, c, d):
    """Sum probabilities at most the observed table probability."""
    return _fisher_probabilities(a, b, c, d)[2]


def benjamini_hochberg(values):
    n = len(values)
    order = sorted(range(n), key=lambda i: (values[i], i))
    adjusted = [1.0] * n
    minimum = 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        minimum = min(minimum, values[i] * n / rank)
        adjusted[i] = minimum
    return adjusted


def feature_by_class(annotations, index, min_families=3, accessory=('shell', 'cloud'), core=('core', 'soft_core'), pooled=True):
    accessory, core = set(accessory), set(core)
    if accessory & core or not accessory or not core or not (accessory | core) <= set(CLASSES) - {'unclassified'}:
        raise ValueError('Core and accessory must be disjoint nonempty classified classes')
    if index.duplicated(['cluster', 'family']).any():
        raise ValueError('Index must contain one row per family')
    features = annotations[(annotations['source'] != '') & (annotations['annotation_id'] != '')].copy()
    features = features.merge(index[['cluster', 'family', 'class']], on=['cluster', 'family'], suffixes=('', '_index'), validate='many_to_one')
    features['class'] = features['class_index']
    rows = []
    for cluster in sorted(index['cluster'].unique()) + (['__pooled__'] if pooled else []):
        families = index if cluster == '__pooled__' else index[index['cluster'] == cluster]
        subset = features if cluster == '__pooled__' else features[features['cluster'] == cluster]
        total_acc = families['class'].isin(accessory).sum()
        total_core = families['class'].isin(core).sum()
        for (source, ident), group in subset.groupby(['source', 'annotation_id'], sort=True):
            unique = group.drop_duplicates(['cluster', 'family'])
            if len(unique) < min_families:
                continue
            counts = {c: int((unique['class'] == c).sum()) for c in CLASSES}
            a = int(unique['class'].isin(accessory).sum())
            c = int(unique['class'].isin(core).sum())
            b, d = int(total_acc - a), int(total_core - c)
            pa, pc = fisher_tail(a, b, c, d), fisher_tail(a, b, c, d, 'less')
            names = sorted(set(group['annotation']) - {''})
            row = dict(cluster=cluster, source=source, annotation_id=ident, annotation=names[0] if names else '', n_families=len(unique), frac_accessory=a / (a + c) if a + c else float('nan'), odds_ratio=(a + .5) * (d + .5) / ((b + .5) * (c + .5)), p_value=fisher_two_sided(a, b, c, d), p_accessory=pa, p_core=pc, _direction='accessory' if a * (total_acc + total_core) > (a + c) * total_acc else 'core' if a * (total_acc + total_core) < (a + c) * total_acc else 'ns')
            row.update({'n_' + k: v for k, v in counts.items()})
            rows.append(row)
    result = pd.DataFrame(rows)
    if result.empty:
        return pd.DataFrame(columns=COLUMNS)
    result['q_value'] = 1.0
    for _, positions in result.groupby(['cluster', 'source']).groups.items():
        result.loc[positions, 'q_value'] = benjamini_hochberg(result.loc[positions, 'p_value'].tolist())
    result['direction'] = result['_direction'].where(result['q_value'] < .05, 'ns')
    return result[COLUMNS].sort_values(['cluster', 'source', 'annotation_id'], kind='stable').reset_index(drop=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--family-annotations', required=True)
    parser.add_argument('--index', required=True)
    parser.add_argument('--out', required=True)
    parser.add_argument('--min-families', type=int, default=3)
    parser.add_argument('--accessory', default='shell,cloud')
    parser.add_argument('--core', default='core,soft_core')
    parser.add_argument('--no-pooled', action='store_true')
    args = parser.parse_args()
    if args.min_families < 1:
        parser.error('--min-families must be positive')
    annotations = pd.read_csv(args.family_annotations, sep='\t', dtype=str, keep_default_na=False)
    index = pd.read_csv(args.index, sep='\t', dtype=str, keep_default_na=False)
    result = feature_by_class(annotations, index, args.min_families, args.accessory.split(','), args.core.split(','), not args.no_pooled)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(args.out, sep='\t', index=False, compression='infer', na_rep='')


if __name__ == '__main__':
    main()
