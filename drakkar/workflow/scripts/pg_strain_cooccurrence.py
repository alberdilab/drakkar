#!/usr/bin/env python3
"""Summarise strain dominance and presence associations within species clusters.

Proportions are compositional (they sum to 1), so negative correlations are
partly built in. The presence-based Fisher test is the primary statistic;
small numbers of samples have low power. BH correction is per cluster.
"""
import argparse
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pg_feature_by_class import benjamini_hochberg, fisher_two_sided


DOMINANCE_COLUMNS = ['cluster', 'group', 'n_samples_ok', 'n_present', 'prevalence',
                     'n_dominant', 'mean_proportion_when_present', 'max_proportion',
                     'identifiability']
COOCCURRENCE_COLUMNS = ['cluster', 'group_a', 'group_b', 'n_both', 'n_a_only',
                        'n_b_only', 'n_neither', 'expected_both', 'odds_ratio',
                        'p_value', 'q_value', 'relationship', 'spearman_proportion']
MIXING_COLUMNS = ['cluster', 'n_ok_samples', 'n_single_strain', 'n_mixed',
                  'fraction_mixed', 'median_effective_strains', 'median_residual']


def _ranks(values):
    """Average one-based ranks, including ties, using numpy only."""
    order = np.argsort(values, kind='stable')
    sorted_values = values[order]
    starts = np.r_[0, np.flatnonzero(sorted_values[1:] != sorted_values[:-1]) + 1]
    ends = np.r_[starts[1:], len(values)]
    ranks = np.empty(len(values), dtype=float)
    for start, end in zip(starts, ends):
        ranks[order[start:end]] = (start + end + 1) / 2
    return ranks


def spearman_proportion(a, b):
    """Spearman rho with average tied ranks; undefined below five observations."""
    if len(a) < 5:
        return float('nan')
    a, b = _ranks(np.asarray(a, dtype=float)), _ranks(np.asarray(b, dtype=float))
    a, b = a - a.mean(), b - b.mean()
    denominator = np.sqrt(np.dot(a, a) * np.dot(b, b))
    return float(np.dot(a, b) / denominator) if denominator else float('nan')


def summarize(proportions, samples, min_proportion=0.05, min_samples=3):
    """Return dominance, co-occurrence, mixing tables and skipped pair count."""
    if not 0 <= min_proportion <= 1 or not np.isfinite(min_proportion):
        raise ValueError('min-proportion must be between 0 and 1')
    if min_samples < 1:
        raise ValueError('min-samples must be positive')
    if samples.duplicated(['cluster', 'sample']).any():
        raise ValueError('Duplicate cluster/sample rows in samples')
    ok = samples.loc[samples['status'].eq('ok')].copy()
    dominance, cooccurrence, mixing = [], [], []
    skipped_pairs = 0
    if ok.empty:
        return (pd.DataFrame(columns=DOMINANCE_COLUMNS),
                pd.DataFrame(columns=COOCCURRENCE_COLUMNS),
                pd.DataFrame(columns=MIXING_COLUMNS), skipped_pairs)

    ok['effective_strains'] = pd.to_numeric(ok['effective_strains'], errors='raise')
    ok['residual'] = pd.to_numeric(ok['residual'], errors='raise')
    if not (np.isfinite(ok['effective_strains']).all() and np.isfinite(ok['residual']).all()):
        raise ValueError('Ok samples require finite effective_strains and residual')
    selected = proportions.merge(ok[['cluster', 'sample']], on=['cluster', 'sample'],
                                 how='inner', validate='many_to_one')
    if selected.duplicated(['cluster', 'sample', 'group']).any():
        raise ValueError('Duplicate cluster/sample/group rows in proportions')
    selected['proportion'] = pd.to_numeric(selected['proportion'], errors='raise')
    if not (np.isfinite(selected['proportion']).all()
            and selected['proportion'].between(0, 1).all()):
        raise ValueError('Proportions must be finite and between 0 and 1')

    for cluster, sample_rows in ok.groupby('cluster', sort=True):
        sample_rows = sample_rows.sort_values('sample', kind='stable')
        cluster_rows = selected.loc[selected['cluster'].eq(cluster)]
        matrix = cluster_rows.pivot(index='sample', columns='group', values='proportion')
        matrix = matrix.reindex(index=sample_rows['sample'])
        if matrix.empty or matrix.isna().any().any():
            raise ValueError(f'Missing proportion rows for ok samples in {cluster}')
        if not np.allclose(matrix.sum(axis=1).to_numpy(), 1, atol=1e-6, rtol=0):
            raise ValueError(f'Proportions must sum to 1 per ok sample in {cluster}')
        groups = sorted(matrix.columns)
        matrix = matrix[groups]
        n_ok = len(sample_rows)
        present = matrix.ge(min_proportion)
        n_present = present.sum(axis=0)
        if not set(sample_rows['dominant_group']).issubset(groups):
            raise ValueError(f'Dominant group absent from proportions in {cluster}')

        for group in groups:
            values = cluster_rows.loc[cluster_rows['group'].eq(group), 'identifiability']
            unique = values.dropna().astype(str)
            unique = sorted(set(unique[unique.ne('')]))
            if len(unique) > 1:
                raise ValueError(f'Inconsistent identifiability for {cluster}/{group}')
            observed = matrix.loc[present[group], group]
            dominance.append(dict(cluster=cluster, group=group, n_samples_ok=n_ok,
                                  n_present=int(n_present[group]),
                                  prevalence=float(n_present[group] / n_ok),
                                  n_dominant=int(sample_rows['dominant_group'].eq(group).sum()),
                                  mean_proportion_when_present=float(observed.mean()) if len(observed) else float('nan'),
                                  max_proportion=float(matrix[group].max()),
                                  identifiability=unique[0] if unique else ''))

        effective = sample_rows['effective_strains']
        n_single = int(effective.lt(1.5).sum())
        mixing.append(dict(cluster=cluster, n_ok_samples=n_ok, n_single_strain=n_single,
                           n_mixed=n_ok - n_single, fraction_mixed=(n_ok - n_single) / n_ok,
                           median_effective_strains=float(effective.median()),
                           median_residual=float(sample_rows['residual'].median())))

        eligible = [group for group in groups if n_present[group] >= min_samples]
        skipped_pairs += len(groups) * (len(groups) - 1) // 2 - len(eligible) * (len(eligible) - 1) // 2
        pair_rows = []
        for group_a, group_b in combinations(eligible, 2):
            a, b = present[group_a].to_numpy(), present[group_b].to_numpy()
            both = int(np.count_nonzero(a & b))
            a_only = int(np.count_nonzero(a & ~b))
            b_only = int(np.count_nonzero(~a & b))
            neither = int(np.count_nonzero(~a & ~b))
            expected = int(n_present[group_a]) * int(n_present[group_b]) / n_ok
            union = a | b
            pair_rows.append(dict(cluster=cluster, group_a=group_a, group_b=group_b,
                                  n_both=both, n_a_only=a_only, n_b_only=b_only,
                                  n_neither=neither, expected_both=expected,
                                  odds_ratio=(both + .5) * (neither + .5) / ((a_only + .5) * (b_only + .5)),
                                  p_value=fisher_two_sided(both, a_only, b_only, neither),
                                  spearman_proportion=spearman_proportion(matrix.loc[union, group_a],
                                                                         matrix.loc[union, group_b])))
        if pair_rows:
            q_values = benjamini_hochberg([row['p_value'] for row in pair_rows])
            for row, q in zip(pair_rows, q_values):
                row['q_value'] = q
                row['relationship'] = ('co-occur' if row['n_both'] > row['expected_both'] else 'exclude'
                                       if row['n_both'] < row['expected_both'] else 'ns') if q < .05 else 'ns'
            cooccurrence.extend(pair_rows)

    return (pd.DataFrame(dominance, columns=DOMINANCE_COLUMNS),
            pd.DataFrame(cooccurrence, columns=COOCCURRENCE_COLUMNS),
            pd.DataFrame(mixing, columns=MIXING_COLUMNS), skipped_pairs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--proportions', required=True)
    parser.add_argument('--samples', required=True)
    parser.add_argument('--out-dominance', required=True)
    parser.add_argument('--out-cooccurrence', required=True)
    parser.add_argument('--out-mixing')
    parser.add_argument('--min-proportion', type=float, default=0.05)
    parser.add_argument('--min-samples', type=int, default=3)
    args = parser.parse_args()
    if not 0 <= args.min_proportion <= 1 or not np.isfinite(args.min_proportion):
        parser.error('--min-proportion must be between 0 and 1')
    if args.min_samples < 1:
        parser.error('--min-samples must be positive')
    proportions = pd.read_csv(args.proportions, sep='\t', keep_default_na=False,
                              dtype={'sample': str, 'cluster': str, 'group': str})
    samples = pd.read_csv(args.samples, sep='\t', keep_default_na=False,
                          dtype={'sample': str, 'cluster': str, 'dominant_group': str})
    dominance, cooccurrence, mixing, skipped = summarize(proportions, samples,
                                                          args.min_proportion, args.min_samples)
    for path, frame in [(args.out_dominance, dominance), (args.out_cooccurrence, cooccurrence),
                        (args.out_mixing, mixing)]:
        if path:
            Path(path).parent.mkdir(parents=True, exist_ok=True)
            frame.to_csv(path, sep='\t', index=False, compression='infer', na_rep='')
    print(f'Skipped {skipped} group pairs below --min-samples', file=sys.stderr)


if __name__ == '__main__':
    main()
