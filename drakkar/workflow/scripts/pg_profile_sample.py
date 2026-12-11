#!/usr/bin/env python3
"""Summarize coverage using one mean gene length per family, avoiding allele dilution.

Divergent alleles below the read identity threshold can cause false absences. Reads
shared by near-identical genes in different families are assigned randomly and
split depth, underestimating copy number; fraction_multimapped indicates its extent.
The mismatch filter counts mismatches per aligned read; bowtie2 end-to-end does
not soft clip.
"""
import argparse
import numpy as np
import pandas as pd

FAMILY_COLUMNS = ['sample', 'cluster', 'family', 'class', 'n_genes', 'mean_gene_length', 'reads', 'covered_bases', 'breadth', 'depth', 'copy_number', 'present']
SPECIES_COLUMNS = ['sample', 'cluster', 'n_families', 'n_core_families', 'core_depth', 'core_breadth', 'core_reads', 'family_reads', 'detected', 'status']


def profile(coverage, gene_map, sample, min_copy_number=0.35, min_core_depth=3.0, min_core_breadth=0.5, min_breadth=0.25):
    genes = pd.read_csv(gene_map, sep='\t', keep_default_na=False, dtype={'gene': str, 'cluster': str, 'family': str, 'class': str})
    if genes['gene'].duplicated().any() or (genes['length'] <= 0).any():
        raise ValueError('Gene map must have unique genes with positive lengths')
    if genes.groupby(['cluster', 'family'])['class'].nunique().gt(1).any():
        raise ValueError('A family cannot have multiple classes')
    try:
        cov = pd.read_csv(coverage, sep='\t', keep_default_na=False, dtype={'#rname': str}).rename(columns={'#rname': 'gene'})
    except pd.errors.EmptyDataError:
        cov = pd.DataFrame(columns=['gene', 'numreads', 'covbases', 'meandepth'])
    if cov['gene'].duplicated().any():
        raise ValueError('Coverage references must be unique')
    data = genes.merge(cov[['gene', 'numreads', 'covbases', 'meandepth']], on='gene', how='left', validate='one_to_one')
    data[['numreads', 'covbases', 'meandepth']] = data[['numreads', 'covbases', 'meandepth']].fillna(0)
    if (data[['numreads', 'covbases', 'meandepth']] < 0).any().any():
        raise ValueError('Coverage values cannot be negative')
    data['covbases'] = np.minimum(data['covbases'], data['length'])
    data['weighted_depth'] = data['meandepth'] * data['length']
    fam = data.groupby(['cluster', 'family', 'class'], sort=True, as_index=False).agg(n_genes=('gene', 'size'), mean_gene_length=('length', 'mean'), reads=('numreads', 'sum'), covered_bases=('covbases', 'sum'), weighted_depth=('weighted_depth', 'sum'))
    fam['breadth'] = (fam['covered_bases'] / fam['mean_gene_length']).clip(upper=1.0)
    fam['depth'] = fam['weighted_depth'] / fam['mean_gene_length']
    clusters = fam.groupby('cluster', sort=True).agg(n_families=('family', 'size'), family_reads=('reads', 'sum'))
    has_core = fam['cluster'].isin(fam.loc[fam['class'].eq('core'), 'cluster'])
    selected = fam[fam['class'].eq('core') | (~has_core & fam['class'].eq('soft_core'))]
    cores = selected.groupby('cluster').agg(n_core_families=('family', 'size'), core_depth=('depth', 'median'), core_breadth=('breadth', 'mean'), core_reads=('reads', 'sum'))
    species = clusters.join(cores)
    species[['n_core_families', 'core_reads']] = species[['n_core_families', 'core_reads']].fillna(0).astype(int)
    species['detected'] = (species['core_depth'] >= min_core_depth) & (species['core_breadth'] >= min_core_breadth)
    species['status'] = np.where(species['n_core_families'].eq(0), 'unassessable', np.where(species.index.isin(fam.loc[fam['class'].eq('core'), 'cluster']), 'core', 'soft_core_fallback'))
    fam = fam.merge(species[['core_depth', 'detected']], left_on='cluster', right_index=True, validate='many_to_one')
    fam['copy_number'] = fam['depth'].div(fam['core_depth'].where(fam['core_depth'] > 0))
    fam['present'] = fam['detected'] & (fam['copy_number'] >= min_copy_number) & (fam['breadth'] >= min_breadth)
    fam['sample'] = sample
    species = species.reset_index()
    species['sample'] = sample
    return fam[FAMILY_COLUMNS].sort_values(['cluster', 'family']), species[SPECIES_COLUMNS].sort_values('cluster')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ('coverage', 'gene-map', 'sample', 'out-families', 'out-species'):
        p.add_argument('--' + arg, required=True)
    for arg, default in [('min-copy-number', .35), ('min-core-depth', 3.), ('min-core-breadth', .5), ('min-breadth', .25)]:
        p.add_argument('--' + arg, type=float, default=default)
    a = p.parse_args()
    families, species = profile(a.coverage, a.gene_map, a.sample, a.min_copy_number, a.min_core_depth, a.min_core_breadth, a.min_breadth)
    families.to_csv(a.out_families, sep='\t', index=False)
    species.to_csv(a.out_species, sep='\t', index=False)


if __name__ == '__main__':
    main()
