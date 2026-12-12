#!/usr/bin/env python3
"""experimental strain deconvolution from sample family copy numbers.

Each group column is its mean family copy number (equal to its carrier fraction
for single-copy families). Fit nonnegative group weights by unweighted least
squares on variable, non-short families with finite sample copy numbers. The
residual measures unexplained variable gene content relative to sample content.
A sum_weights near 1 suggests reference strains cover the community; below 1
can indicate reference content missing in the sample, while above 1 can indicate
sample variable content no single reference carries (e.g. incomplete or
different references). Deviations in either direction indicate an imperfect fit;
poor_fit flags extreme values or low R-squared. With 5-6 reference genomes,
each genome is its own strain group and proportions answer which reference
genomes the sample is closest to.

Statuses in precedence order: not_detected, low_depth, too_few_informative,
single_group, poor_fit, ok. A single group has no variable families and is
reported as single_group. Only ok samples feed pg_strain_cooccurrence.py.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SAMPLE_COLUMNS = ['sample', 'cluster', 'status', 'core_depth', 'n_informative',
                  'sum_weights', 'residual', 'r_squared', 'n_groups_present',
                  'dominant_group', 'dominant_proportion', 'effective_strains']
PROPORTION_COLUMNS = ['sample', 'cluster', 'group', 'proportion', 'weight',
                      'identifiability']


def _nnls_gram(gram, rhs, max_iter=500):
    """Lawson-Hanson active-set NNLS using X.T @ X and X.T @ y.

    A tiny ridge is used only for rank-deficient Gram matrices to find the
    correct face, followed by an unregularized minimum-norm refit.
    """
    n = len(rhs)
    if not n:
        return np.zeros(0)
    gram = np.asarray(gram, dtype=float)
    rhs = np.asarray(rhs, dtype=float)
    eigenvalues = np.linalg.eigvalsh(gram)
    scale = max(float(eigenvalues[-1]), 0.0)
    rank_deficient = bool(scale and eigenvalues[0] <= scale * 1e-12)
    original = gram
    if rank_deficient:
        gram = gram + np.eye(n) * (scale * 1e-9)
    weights = np.zeros(n)
    passive = np.zeros(n, dtype=bool)
    tolerance = 1e-12 * max(1.0, float(np.max(np.abs(rhs))))
    steps = 0
    while True:
        dual = rhs - gram @ weights
        dual[passive] = -np.inf
        candidate = int(np.argmax(dual))
        if dual[candidate] <= tolerance:
            return _refine_collinear(original, rhs, weights) if rank_deficient else weights
        passive[candidate] = True
        while True:
            steps += 1
            if steps > max_iter:
                raise RuntimeError('NNLS did not converge within max_iter')
            selected = np.flatnonzero(passive)
            proposal = np.zeros(n)
            proposal[selected] = np.linalg.solve(gram[np.ix_(selected, selected)], rhs[selected])
            if np.all(proposal[selected] > 0):
                weights = proposal
                break
            nonpositive = selected[proposal[selected] <= 0]
            denominators = weights[nonpositive] - proposal[nonpositive]
            valid = denominators > 0
            if np.any(valid):
                alpha = float(np.min(weights[nonpositive[valid]] / denominators[valid]))
                weights += alpha * (proposal - weights)
            else:
                # The newly entered variable has a nonpositive unconstrained
                # coefficient. Return it to the active set at zero.
                weights[candidate] = 0
            passive[weights <= 1e-14] = False


def _refine_collinear(gram, rhs, weights):
    """Remove ridge bias and choose the minimum-norm optimum on its active face."""
    threshold = max(1e-12, 1e-8 * float(np.max(weights)))
    active = np.flatnonzero(weights > threshold)
    while True:
        candidate = np.zeros(len(weights))
        if len(active):
            candidate[active] = np.linalg.lstsq(gram[np.ix_(active, active)],
                                                rhs[active], rcond=1e-12)[0]
        if not len(active) or np.all(candidate[active] >= -threshold):
            candidate[candidate < 0] = 0
            gradient = gram @ candidate - rhs
            kkt_tolerance = 1e-8 * max(1.0, float(np.max(np.abs(rhs))))
            if np.all(gradient >= -kkt_tolerance) and np.max(np.abs(candidate * gradient)) <= kkt_tolerance:
                return candidate
            return weights
        active = active[active != active[int(np.argmin(candidate[active]))]]


def nnls(matrix, values, max_iter=500):
    """Solve min ||Xw-y||_2 with w >= 0; all family weights equal one."""
    matrix = np.asarray(matrix, dtype=float)
    values = np.asarray(values, dtype=float)
    if matrix.ndim != 2 or values.shape != (matrix.shape[0],):
        raise ValueError('X must be two-dimensional and y must match its rows')
    if not np.isfinite(matrix).all() or not np.isfinite(values).all():
        raise ValueError('NNLS inputs must be finite')
    return _nnls_gram(matrix.T @ matrix, matrix.T @ values, max_iter)


def _sparse_nnls_gram(gram, rhs, min_proportion, max_iter):
    n = len(rhs)
    retained = np.arange(n)
    weights = np.zeros(n)
    for _ in range(n + 1):
        fitted = _nnls_gram(gram[np.ix_(retained, retained)], rhs[retained], max_iter)
        weights[:] = 0
        weights[retained] = fitted
        total = float(fitted.sum())
        if total == 0:
            return weights.copy()
        keep = fitted / total >= min_proportion
        if not np.any(keep):
            keep[int(np.argmax(fitted))] = True
        if np.all(keep):
            return weights.copy()
        retained = retained[keep]
    raise RuntimeError('Sparsity refit did not stabilize')


def fit_mixtures(matrix, values, min_proportion=0.05, max_iter=500, valid=None):
    """Fit columns of y; batch the cross-products when all rows are usable."""
    matrix = np.asarray(matrix, dtype=float)
    values = np.asarray(values, dtype=float)
    if values.ndim == 1:
        values = values[:, None]
    if matrix.ndim != 2 or values.shape[0] != matrix.shape[0]:
        raise ValueError('X and y must have the same number of rows')
    if not np.isfinite(matrix).all():
        raise ValueError('X must be finite')
    if valid is None:
        valid = np.isfinite(values)
    else:
        valid = np.asarray(valid, dtype=bool) & np.isfinite(values)
        if valid.shape != values.shape:
            raise ValueError('valid must have the shape of y')
    output = np.zeros((matrix.shape[1], values.shape[1]))
    if valid.all():
        gram = matrix.T @ matrix
        rhs = matrix.T @ values
        for column in range(values.shape[1]):
            output[:, column] = _sparse_nnls_gram(gram, rhs[:, column], min_proportion, max_iter)
    else:
        for column in range(values.shape[1]):
            subset = matrix[valid[:, column]]
            response = values[valid[:, column], column]
            output[:, column] = _sparse_nnls_gram(subset.T @ subset, subset.T @ response,
                                                   min_proportion, max_iter)
    return output


def _load_reference(cluster, groups_file, profiles_file):
    groups = pd.read_csv(groups_file, sep='\t', dtype={'cluster': str, 'group': str})
    needed = {'cluster', 'group', 'min_between_distance'}
    if not needed <= set(groups):
        raise ValueError('groups file lacks required columns')
    groups = groups.loc[groups['cluster'].eq(cluster)]
    if groups.empty:
        raise ValueError(f'No reference groups for cluster {cluster}')
    identifiability = groups.groupby('group', sort=True)['min_between_distance'].first()
    if groups.groupby('group')['min_between_distance'].nunique(dropna=False).gt(1).any():
        raise ValueError('Conflicting identifiability within a group')
    names = list(identifiability.index)
    profiles = pd.read_csv(profiles_file, sep='\t', dtype={'family': str})
    if 'family' not in profiles or profiles['family'].duplicated().any():
        raise ValueError('Group profiles need unique family identifiers')
    columns = [name + '.copy_number' for name in names]
    if not set(columns) <= set(profiles):
        raise ValueError('Group profiles lack copy_number columns for the groups')
    matrix = profiles[columns].to_numpy(dtype=float)
    if not np.isfinite(matrix).all() or (matrix < 0).any():
        raise ValueError('Group copy numbers must be finite and nonnegative')
    small = identifiability.notna() & identifiability.lt(0.01)
    if small.any():
        print('Warning: groups with identifiability below 0.01 are not separable: '
              + ', '.join(identifiability.index[small]), file=sys.stderr)
    if len(names) > 1 and np.linalg.matrix_rank(matrix) < len(names):
        print('Warning: collinear reference group profiles; using a deterministic '
              'minimum-norm NNLS solution', file=sys.stderr)
    return names, identifiability, profiles['family'].tolist(), matrix


def _read_inputs(cluster, family_files, species_files):
    species_rows = []
    family_rows = []
    samples = set()
    for path in species_files:
        table = pd.read_csv(path, sep='\t', dtype={'sample': str, 'cluster': str})
        if not {'sample', 'cluster', 'core_depth', 'detected'} <= set(table):
            raise ValueError(f'Species file lacks required columns: {path}')
        samples.update(table['sample'].dropna())
        species_rows.append(table.loc[table['cluster'].eq(cluster), ['sample', 'cluster', 'core_depth', 'detected']])
    for path in family_files:
        table = pd.read_csv(path, sep='\t', dtype={'sample': str, 'cluster': str, 'family': str})
        if not {'sample', 'cluster', 'family', 'copy_number', 'short'} <= set(table):
            raise ValueError(f'Family file lacks required columns: {path}')
        samples.update(table['sample'].dropna())
        family_rows.append(table.loc[table['cluster'].eq(cluster), ['sample', 'family', 'copy_number', 'short']])
    species = pd.concat(species_rows, ignore_index=True)
    nonempty = [table for table in family_rows if not table.empty]
    families = (pd.concat(nonempty, ignore_index=True) if nonempty else
                pd.DataFrame(columns=['sample', 'family', 'copy_number', 'short']))
    if species.duplicated(['sample', 'cluster']).any() or families.duplicated(['sample', 'family']).any():
        raise ValueError('Duplicate sample/species or sample/family rows')
    return sorted(samples), species.set_index('sample'), families


def deconvolve(cluster, groups_file, profiles_file, family_files, species_files,
               min_core_depth=10, min_proportion=0.05, min_informative=50,
               max_iter=500, min_r_squared=0.25, min_sum_weights=0.5,
               max_sum_weights=2.0):
    """Return sample diagnostics and per-group proportions for one cluster."""
    if min_core_depth < 0 or not 0 <= min_proportion < 1 or min_informative < 0 or max_iter < 1:
        raise ValueError('Invalid depth, proportion, informative count, or iteration limit')
    if (not np.isfinite([min_r_squared, min_sum_weights, max_sum_weights]).all() or
            not -1 <= min_r_squared < 1 or not 0 < min_sum_weights < max_sum_weights):
        raise ValueError('Invalid fit-quality thresholds')
    names, identifiability, reference, matrix = _load_reference(cluster, groups_file, profiles_file)
    samples, species, families = _read_inputs(cluster, family_files, species_files)
    lookup = pd.Index(reference)
    variable = np.ptp(matrix, axis=1) > 1e-12 if len(names) > 1 else np.zeros(len(reference), dtype=bool)
    by_sample = {sample: part.set_index('family') for sample, part in families.groupby('sample', sort=False)}
    sample_rows, group_rows = [], []
    for sample in samples:
        meta = species.loc[sample] if sample in species.index else None
        core_depth = float(meta['core_depth']) if meta is not None else np.nan
        detected = str(meta['detected']).lower() in ('true', '1') if meta is not None else False
        observed = by_sample.get(sample)
        if observed is None:
            observed = pd.DataFrame(columns=['copy_number', 'short'])
        observed = observed.copy()
        observed['copy_number'] = pd.to_numeric(observed['copy_number'], errors='coerce')
        indexed = observed.reindex(lookup)
        y = pd.to_numeric(indexed['copy_number'], errors='coerce').to_numpy(dtype=float)
        short = indexed['short'].astype(str).str.lower().isin(('true', '1')).to_numpy()
        informative = variable & np.isfinite(y) & ~short
        count = int(informative.sum())
        status = ('not_detected' if not detected or not np.isfinite(core_depth) else
                  'low_depth' if core_depth < min_core_depth else
                  'too_few_informative' if len(names) > 1 and count < min_informative else
                  'single_group' if len(names) == 1 else 'ok')
        row = dict(sample=sample, cluster=cluster, status=status, core_depth=core_depth,
                   n_informative=count, sum_weights=np.nan, residual=np.nan,
                   r_squared=np.nan, n_groups_present=0, dominant_group='',
                   dominant_proportion=0.0, effective_strains=0.0)
        if status == 'ok':
            weights = fit_mixtures(matrix[informative], y[informative], min_proportion, max_iter)[:, 0]
            total = float(weights.sum())
            proportions = weights / total if total else np.zeros(len(names))
            actual = y[informative]
            prediction = matrix[informative] @ weights
            sse = float(np.sum((actual - prediction) ** 2))
            norm2 = float(actual @ actual)
            sst = float(np.sum((actual - actual.mean()) ** 2)) if len(actual) else 0.0
            r_squared = 1 - sse / sst if sst else np.nan
            row.update(sum_weights=total,
                       residual=np.sqrt(sse / norm2) if norm2 else 0.0,
                       r_squared=r_squared)
            if (not np.isfinite(r_squared) or r_squared < min_r_squared or
                    total < min_sum_weights or total > max_sum_weights):
                row.update(status='poor_fit', n_groups_present=np.nan, dominant_group='',
                           dominant_proportion=np.nan, effective_strains=np.nan)
            else:
                positive = proportions > 0
                dominant = int(np.argmax(proportions))
                row.update(n_groups_present=int(positive.sum()),
                           dominant_group=names[dominant],
                           dominant_proportion=float(proportions[dominant]),
                           effective_strains=float(np.exp(-np.sum(proportions[positive] * np.log(proportions[positive])))))
                group_rows.extend(dict(sample=sample, cluster=cluster, group=name,
                                       proportion=float(proportions[i]), weight=float(weights[i]),
                                       identifiability=float(identifiability[name]))
                                  for i, name in enumerate(names))
        sample_rows.append(row)
    return pd.DataFrame(sample_rows, columns=SAMPLE_COLUMNS), pd.DataFrame(group_rows, columns=PROPORTION_COLUMNS)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ('cluster', 'groups', 'profiles', 'out-samples', 'out-proportions'):
        parser.add_argument('--' + option, required=True)
    for name in ('families', 'species'):
        group = parser.add_mutually_exclusive_group(required=True)
        group.add_argument('--' + name, nargs='+')
        group.add_argument('--' + name + '-list')
    parser.add_argument('--min-core-depth', type=float, default=10)
    parser.add_argument('--min-proportion', type=float, default=0.05)
    parser.add_argument('--min-informative', type=int, default=50)
    parser.add_argument('--max-iter', type=int, default=500)
    parser.add_argument('--min-r-squared', type=float, default=0.25, help='Minimum R-squared for a trustworthy fit')
    parser.add_argument('--min-sum-weights', type=float, default=0.5, help='Minimum sum of reference weights')
    parser.add_argument('--max-sum-weights', type=float, default=2.0, help='Maximum sum of reference weights')
    args = parser.parse_args()
    for name in ('families', 'species'):
        list_file = getattr(args, name + '_list')
        if list_file is not None:
            paths = [line.strip() for line in Path(list_file).read_text().splitlines() if line.strip()]
            if not paths:
                parser.error('--' + name + '-list must contain at least one path')
            setattr(args, name, paths)
    sample_rows, group_rows = deconvolve(args.cluster, args.groups, args.profiles,
                                         args.families, args.species, args.min_core_depth,
                                         args.min_proportion, args.min_informative, args.max_iter,
                                         args.min_r_squared, args.min_sum_weights, args.max_sum_weights)
    for path, table in ((args.out_samples, sample_rows), (args.out_proportions, group_rows)):
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        table.to_csv(path, sep='\t', index=False, compression='infer', na_rep='')
    print(f'experimental deconvolution: {len(sample_rows)} samples, '
          f'{int(sample_rows.status.eq("ok").sum())} fitted', file=sys.stderr)


if __name__ == '__main__':
    main()
