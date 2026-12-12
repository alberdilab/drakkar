#!/usr/bin/env python3
"""Group reference genomes by Jaccard distance over gene families.

Presence means a positive copy number. Average-linkage (UPGMA) merges stop when
the nearest group distance exceeds the requested maximum. Ties use genome name
order. A group is identifiable by its nearest other group's mean pairwise
distance; small values indicate poor separation in a mixture.

By default, distance is the fraction of all families carried by either genome
that they do not share. A maximum of 0.10 groups genomes sharing at least about
90% of these families; MAG incompleteness can add about 0.05 even within a
strain. The optional variable-family scale excludes families shared by every
genome. It is dominated by rare and private families and depends strongly on
the number of genomes. Variable families are still used for the minimum-content
guard and the deconvolution profiles on either distance scale.
"""
import argparse
import sys

import numpy as np
import pandas as pd


GROUP_COLUMNS = ['genome', 'cluster', 'group', 'group_size',
                 'max_within_distance', 'min_between_distance', 'status']


def jaccard_distances(presence):
    """Return genome-by-genome Jaccard distances from a genome-by-family array."""
    binary = np.asarray(presence, dtype=np.float32)
    intersections = binary @ binary.T
    counts = binary.sum(axis=1, dtype=np.float64)
    unions = counts[:, None] + counts[None, :] - intersections
    similarities = np.divide(intersections, unions, out=np.ones_like(unions), where=unions != 0)
    distances = 1.0 - similarities
    np.fill_diagonal(distances, 0.0)
    return distances


def upgma(distances, genome_names, max_distance):
    """Return groups and (left members, right members, height) merges.

    Genome names are sorted internally. At each step the nearest pair is found
    in a square matrix whose inactive and lower-triangle entries are infinite.
    Keeping the smaller-name cluster at each merge makes equal-distance ties
    deterministic.
    """
    names = list(genome_names)
    order = np.argsort(names)
    names = [names[i] for i in order]
    work = np.asarray(distances, dtype=np.float64)[np.ix_(order, order)].copy()
    n = len(names)
    if work.shape != (n, n):
        raise ValueError('distance matrix shape does not match genome names')
    work[np.tril_indices(n)] = np.inf
    members = {i: (names[i],) for i in range(n)}
    sizes = np.ones(n, dtype=np.int64)
    history = []
    while len(members) > 1:
        flat = int(np.argmin(work))
        left, right = divmod(flat, n)
        height = float(work[left, right])
        if height > max_distance:
            break
        history.append((members[left], members[right], height))
        active = np.array(sorted(members), dtype=int)
        other = active[(active != left) & (active != right)]
        updated = (sizes[left] * work[np.minimum(left, other), np.maximum(left, other)] +
                   sizes[right] * work[np.minimum(right, other), np.maximum(right, other)]) / (sizes[left] + sizes[right])
        work[np.minimum(left, other), np.maximum(left, other)] = updated
        work[right, :] = np.inf
        work[:, right] = np.inf
        members[left] = tuple(sorted(members[left] + members.pop(right)))
        sizes[left] += sizes[right]
    return [members[i] for i in sorted(members)], history


def strain_groups(matrix_file, cluster, out_groups, out_profiles, out_distances,
                  families_file=None, max_distance=0.10, min_variable_families=20,
                  distance_over='all'):
    if not 0 <= max_distance <= 1:
        raise ValueError('max_distance must be between 0 and 1')
    if min_variable_families < 0:
        raise ValueError('min_variable_families must be non-negative')
    if distance_over not in ('all', 'variable'):
        raise ValueError('distance_over must be all or variable')

    matrix = pd.read_csv(matrix_file, sep='\t', keep_default_na=False)
    if matrix.columns.empty or matrix.columns[0] != 'family':
        raise ValueError('matrix must start with a family column')
    genome_names = sorted(matrix.columns[1:])
    if not genome_names:
        raise ValueError('matrix must have at least one genome column')
    if len(set(genome_names)) != len(genome_names):
        raise ValueError('genome names must be unique')
    if matrix['family'].duplicated().any():
        raise ValueError('family names must be unique')
    matrix = matrix.sort_values('family', kind='stable')
    try:
        counts = matrix[genome_names].to_numpy(dtype=np.float64)
    except ValueError as error:
        raise ValueError('copy numbers must be non-negative integers without missing values') from error
    if not np.isfinite(counts).all() or (counts < 0).any() or (counts != np.floor(counts)).any():
        raise ValueError('copy numbers must be non-negative integers without missing values')

    present = counts > 0
    prevalence = present.sum(axis=1)
    variable = (prevalence > 0) & (prevalence < len(genome_names))
    if families_file is not None:
        families = pd.read_csv(families_file, sep='\t', usecols=['family', 'class'], keep_default_na=False)
        if families['family'].duplicated().any():
            raise ValueError('family names in families file must be unique')
        excluded = set(families.loc[families['class'] == 'unclassified', 'family'])
        variable &= ~matrix['family'].isin(excluded).to_numpy()
    variable_counts = counts[variable]
    variable_present = present[variable]
    family_names = matrix.loc[variable, 'family'].to_numpy()
    n_genomes = len(genome_names)
    n_variable = len(family_names)
    distance_present = present[prevalence > 0] if distance_over == 'all' else variable_present
    distances = jaccard_distances(distance_present.T)
    if n_genomes < 2:
        groups, status = [tuple(genome_names)], 'single_group'
        print('Warning: fewer than two genomes; writing one strain group', file=sys.stderr)
    elif n_variable < min_variable_families:
        groups, status = [tuple(genome_names)], 'few_variable_families'
        print(f'Warning: {n_variable} variable families below minimum {min_variable_families}; writing one strain group', file=sys.stderr)
    else:
        groups, _ = upgma(distances, genome_names, max_distance)
        status = 'single_group' if len(groups) == 1 else 'ok'
    groups.sort(key=lambda group: (-len(group), group[0]))
    positions = {name: i for i, name in enumerate(genome_names)}
    indices = [np.array([positions[name] for name in group], dtype=int) for group in groups]

    rows = []
    profile_columns = {}
    between = []
    for k, (group, index) in enumerate(zip(groups, indices)):
        label = f'{cluster}_S{k + 1}'
        within = float(distances[np.ix_(index, index)].max())
        nearest = min((float(distances[np.ix_(index, other)].mean())
                       for j, other in enumerate(indices) if j != k), default=float('nan'))
        if np.isfinite(nearest):
            between.append(nearest)
        for genome in group:
            rows.append((genome, cluster, label, len(group), within, nearest, status))
        profile_columns[label + '.fraction'] = variable_present[:, index].mean(axis=1)
        profile_columns[label + '.copy_number'] = variable_counts[:, index].mean(axis=1)

    pd.DataFrame(rows, columns=GROUP_COLUMNS).to_csv(out_groups, sep='\t', index=False)
    profile = pd.DataFrame(profile_columns, index=pd.Index(family_names, name='family'))
    profile.to_csv(out_profiles, sep='\t')
    pd.DataFrame(distances, index=pd.Index(genome_names, name='genome'),
                 columns=genome_names).to_csv(out_distances, sep='\t')
    identifiability = (f'{min(between):.6g}-{max(between):.6g}' if between else 'NA')
    print(f'{n_genomes} genomes, {n_variable} variable families, {len(groups)} groups; '
          f'group sizes: {",".join(str(len(group)) for group in groups)}; '
          f'identifiability range: {identifiability}', file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ('matrix', 'cluster', 'out-groups', 'out-profiles', 'out-distances'):
        parser.add_argument('--' + option, required=True)
    parser.add_argument('--families')
    parser.add_argument('--max-distance', type=float, default=0.10,
                        help='maximum mean Jaccard distance for merging groups (default: 0.10)')
    parser.add_argument('--distance-over', choices=('all', 'variable'), default='all',
                        help='families used for Jaccard distance (default: all)')
    parser.add_argument('--min-variable-families', type=int, default=20,
                        help='minimum variable families needed to split genomes (default: 20)')
    args = parser.parse_args()
    strain_groups(args.matrix, args.cluster, args.out_groups, args.out_profiles,
                  args.out_distances, args.families, args.max_distance,
                  args.min_variable_families, args.distance_over)


if __name__ == '__main__':
    main()
