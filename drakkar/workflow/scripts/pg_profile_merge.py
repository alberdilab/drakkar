#!/usr/bin/env python3
"""Merge profiles into matrices; empty copy number and presence mean species not detected / not assessable.

Breadth remains measured for all samples.
"""
import argparse
from pathlib import Path
import re
import sys
import pandas as pd
import numpy as np


def merge_profiles(family_files, species_files, out_species, out_clusters_dir, min_detected_samples=1):
    if min_detected_samples < 1:
        raise ValueError('min-detected-samples must be at least 1')
    species = pd.concat((pd.read_csv(f, sep='\t', keep_default_na=False, dtype={'sample': str, 'cluster': str}) for f in species_files), ignore_index=True)
    if species.duplicated(['cluster', 'sample']).any():
        raise ValueError('Duplicate species/sample rows')
    species['detected'] = parse_bool(species['detected'])
    species.sort_values(['cluster', 'sample']).to_csv(out_species, sep='\t', index=False)
    clusters = set(species['cluster'])
    for cluster in clusters:
        if not re.fullmatch(r'[A-Za-z0-9._-]+', cluster) or cluster in ('.', '..'):
            raise ValueError(f'Unsafe cluster name: {cluster!r}')
    counts = species.groupby('cluster')['detected'].sum()
    eligible = {c for c in clusters if counts[c] >= min_detected_samples}
    sample_info = {c: group.set_index('sample')['detected'] for c, group in species.groupby('cluster')}
    parts = {c: [] for c in eligible}
    for file in family_files:
        frame = pd.read_csv(file, sep='\t', keep_default_na=False,
                            dtype={'sample': str, 'cluster': str, 'family': str},
                            usecols=['sample', 'cluster', 'family', 'copy_number', 'present', 'breadth'])
        unknown = set(frame['cluster']) - clusters
        if unknown:
            raise ValueError(f'Family clusters absent from species tables: {sorted(unknown)}')
        for cluster, group in frame.groupby('cluster', sort=False):
            if cluster not in eligible:
                continue
            if not set(group['sample']).issubset(sample_info[cluster].index):
                raise ValueError(f'Family samples absent from species table for {cluster}')
            group = group.copy()
            group['family'] = group['family'].map(sys.intern)
            group['sample'] = group['sample'].map(sys.intern)
            group['copy_number'] = pd.to_numeric(group['copy_number'], errors='raise').astype(np.float32)
            group['breadth'] = pd.to_numeric(group['breadth'], errors='raise').astype(np.float32)
            group['present'] = parse_bool(group['present']).astype(np.int8)
            parts[cluster].append(group.drop(columns='cluster'))
    for cluster in sorted(eligible):
        if not parts[cluster]:
            continue
        frame = pd.concat(parts.pop(cluster), ignore_index=True)
        if frame.duplicated(['family', 'sample']).any():
            raise ValueError(f'Duplicate family/sample rows in {cluster}')
        samples = sorted(sample_info[cluster].index)
        families = sorted(frame['family'].unique())
        row = pd.Index(families).get_indexer(frame['family'])
        col = pd.Index(samples).get_indexer(frame['sample'])
        detected = sample_info[cluster].reindex(samples).to_numpy()
        directory = Path(out_clusters_dir) / cluster
        directory.mkdir(parents=True, exist_ok=True)
        for column, filename in [('copy_number', 'profile_copy_number.tsv.xz'), ('present', 'profile_presence.tsv.xz'), ('breadth', 'profile_breadth.tsv.xz')]:
            if column == 'present':
                matrix = np.zeros((len(families), len(samples)), dtype=np.int8)
                matrix[row, col] = frame[column].to_numpy()
                result = pd.DataFrame(matrix, index=families, columns=samples).astype('Int8')
                result.loc[:, ~detected] = pd.NA
            else:
                matrix = np.full((len(families), len(samples)), np.nan, dtype=np.float32)
                matrix[row, col] = frame[column].to_numpy()
                if column == 'copy_number':
                    matrix[:, ~detected] = np.nan
                result = pd.DataFrame(matrix, index=families, columns=samples)
            result.to_csv(directory / filename, sep='\t', index_label='family')
    print(f'Skipped {len(clusters - eligible)} clusters below detection threshold', file=sys.stderr)


def parse_bool(values):
    parsed = values.astype(str).str.lower().map({'true': True, 'false': False, '1': True, '0': False})
    if parsed.isna().any():
        raise ValueError('Invalid boolean value')
    return parsed.astype(bool)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--families', nargs='+', required=True)
    p.add_argument('--species', nargs='+', required=True)
    p.add_argument('--out-species', required=True)
    p.add_argument('--out-clusters-dir', required=True)
    p.add_argument('--min-detected-samples', type=int, default=1)
    a = p.parse_args()
    merge_profiles(a.families, a.species, a.out_species, a.out_clusters_dir, a.min_detected_samples)


if __name__ == '__main__':
    main()
