#!/usr/bin/env python3
"""Summarise gene module presence and copy number across read-profile samples."""
import argparse
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd


PROFILE_COLUMNS = ['cluster', 'module', 'sample', 'n_families', 'n_assessable',
                   'n_present', 'fraction_present', 'median_copy_number', 'call']
PREVALENCE_COLUMNS = ['cluster', 'module', 'n_families', 'n_samples_assessable',
                      'n_present', 'n_partial', 'n_absent', 'prevalence',
                      'median_copy_number_when_present']
MODULE_COLUMNS = ('cluster', 'module', 'family', 'class', 'n_genomes', 'module_size')
KEY_COLUMNS = ('cluster', 'module', 'family')
ABSENT_FRACTION = 0.2


def _read_matrix(path):
    frame = pd.read_csv(path, sep='\t', keep_default_na=False, na_values=[''],
                        dtype={'family': str})
    if 'family' not in frame.columns:
        raise ValueError(f'Missing family column in {path}')
    if frame['family'].isna().any() or frame['family'].duplicated().any():
        raise ValueError(f'Missing or duplicate family identifiers in {path}')
    return frame.set_index('family').apply(pd.to_numeric, errors='raise')


def profile_modules(modules, clusters_dir, min_fraction=0.8):
    """Return per-sample module calls and prevalence for profiled clusters."""
    if not np.isfinite(min_fraction) or not ABSENT_FRACTION < min_fraction <= 1:
        raise ValueError(f'min-fraction must be above {ABSENT_FRACTION} and at most 1')
    missing = set(MODULE_COLUMNS) - set(modules.columns)
    if missing:
        raise ValueError(f'Missing module columns: {sorted(missing)}')
    if modules[list(KEY_COLUMNS)].isna().any().any() or (
            modules[list(KEY_COLUMNS)] == '').any().any():
        raise ValueError('Missing module identifiers')
    if modules.duplicated(list(KEY_COLUMNS)).any():
        raise ValueError('Duplicate module/family rows')
    for cluster in modules['cluster'].unique():
        if (not isinstance(cluster, str) or not re.fullmatch(r'[A-Za-z0-9._-]+', cluster)
                or cluster in ('.', '..')):
            raise ValueError(f'Unsafe cluster name: {cluster!r}')

    profile_rows, prevalence_rows, skipped = [], [], []
    for cluster, cluster_modules in modules.groupby('cluster', sort=True):
        directory = Path(clusters_dir) / cluster
        if not directory.is_dir():
            skipped.append(cluster)
            continue
        copy = _read_matrix(directory / 'profile_copy_number.tsv.xz')
        presence = _read_matrix(directory / 'profile_presence.tsv.xz')
        if set(copy.columns) != set(presence.columns):
            raise ValueError(f'Copy number and presence samples differ in {cluster}')
        samples = sorted(presence.columns)
        presence_values = presence.to_numpy(dtype=float)
        if not np.isin(presence_values[~np.isnan(presence_values)], (0, 1)).all():
            raise ValueError(f'Presence values must be 0, 1, or missing in {cluster}')
        copy_values = copy.to_numpy(dtype=float)
        if not np.isfinite(copy_values[~np.isnan(copy_values)]).all():
            raise ValueError(f'Copy numbers must be finite or missing in {cluster}')

        for module, group in cluster_modules.groupby('module', sort=True):
            families = sorted(group['family'])
            n_families = len(families)
            module_presence = presence.reindex(index=families, columns=samples).to_numpy(dtype=float)
            module_copy = copy.reindex(index=families, columns=samples).to_numpy(dtype=float)
            minimum = max(2, (n_families + 1) // 2)
            calls, present_medians = [], []
            for sample_i, sample in enumerate(samples):
                assessable = ~np.isnan(module_presence[:, sample_i])
                present = module_presence[:, sample_i] == 1
                n_assessable = int(assessable.sum())
                n_present = int(present.sum())
                fraction = n_present / n_assessable if n_assessable else float('nan')
                values = module_copy[present, sample_i]
                values = values[~np.isnan(values)]
                median = float(np.median(values)) if len(values) else float('nan')
                call = ('NA' if n_assessable < minimum else
                        'present' if fraction >= min_fraction else
                        'absent' if fraction <= ABSENT_FRACTION else 'partial')
                calls.append(call)
                if call == 'present' and not np.isnan(median):
                    present_medians.append(median)
                profile_rows.append((cluster, module, sample, n_families, n_assessable,
                                     n_present, fraction, median, call))
            n_assessable_samples = sum(call != 'NA' for call in calls)
            n_present_samples = calls.count('present')
            prevalence_rows.append((
                cluster, module, n_families, n_assessable_samples, n_present_samples,
                calls.count('partial'), calls.count('absent'),
                n_present_samples / n_assessable_samples if n_assessable_samples else float('nan'),
                float(np.median(present_medians)) if present_medians else float('nan')))
    if skipped:
        print(f'Skipped {len(skipped)} clusters without read profiles: {", ".join(skipped[:10])}', file=sys.stderr)
    if skipped and not profile_rows and modules['cluster'].nunique() == len(skipped):
        raise ValueError('No cluster has read profiles; check --clusters-dir')
    return (pd.DataFrame(profile_rows, columns=PROFILE_COLUMNS),
            pd.DataFrame(prevalence_rows, columns=PREVALENCE_COLUMNS))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--modules', required=True)
    parser.add_argument('--clusters-dir', required=True)
    parser.add_argument('--min-fraction', type=float, default=0.8)
    parser.add_argument('--out-profiles', required=True)
    parser.add_argument('--out-prevalence', required=True)
    args = parser.parse_args()
    if not np.isfinite(args.min_fraction) or not ABSENT_FRACTION < args.min_fraction <= 1:
        parser.error(f'--min-fraction must be above {ABSENT_FRACTION} and at most 1')
    modules = pd.read_csv(args.modules, sep='\t', dtype=str, keep_default_na=False)
    profiles, prevalence = profile_modules(modules, args.clusters_dir, args.min_fraction)
    for path, frame in ((args.out_profiles, profiles), (args.out_prevalence, prevalence)):
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        frame.to_csv(path, sep='\t', index=False, na_rep='')


if __name__ == '__main__':
    main()
