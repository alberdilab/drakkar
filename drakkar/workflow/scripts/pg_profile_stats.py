#!/usr/bin/env python3
"""Summarize idxstats counts; counts are reads, including each mate separately."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

COLUMNS = ['sample', 'total_reads', 'mapped_reads_catalogue', 'mapped_reads_pangenome_genes', 'mapped_reads_decoys', 'fraction_pangenome_of_mapped', 'mapped_reads_mapq2plus', 'fraction_multimapped']


def summarize(idxstats, gene_map, sample, total_reads=None, mapq_counts=None):
    genes = set(pd.read_csv(gene_map, sep='\t', keep_default_na=False, usecols=['gene'], dtype={'gene': str})['gene'])
    idx = pd.read_csv(idxstats, sep='\t', header=None, names=['ref', 'length', 'mapped', 'unmapped'], keep_default_na=False, dtype={'ref': str})
    mapped = idx.loc[idx['ref'].ne('*'), 'mapped'].sum()
    pg = idx.loc[idx['ref'].isin(genes), 'mapped'].sum()
    decoy = idx.loc[idx['ref'].str.startswith('decoy^'), 'mapped'].sum()
    if any(gene.split('^', 1)[0] == 'decoy' for gene in genes):
        raise ValueError('Invalid genome name: decoy (reserved decoy prefix)')
    counts = [int(x) for x in Path(mapq_counts).read_text().split()] if mapq_counts else None
    if counts and (len(counts) != 2 or counts[0] < counts[1] or counts[1] < 0):
        raise ValueError('MAPQ counts must contain total mapped and MAPQ >= 2 counts')
    total = int(Path(total_reads).read_text().strip()) if total_reads else np.nan
    return pd.DataFrame([[sample, total, mapped, pg, decoy, pg / mapped if mapped else np.nan, counts[1] if counts else np.nan, 1 - counts[1] / counts[0] if counts and counts[0] else np.nan]], columns=COLUMNS)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--idxstats')
    p.add_argument('--gene-map')
    p.add_argument('--sample')
    p.add_argument('--total-reads')
    p.add_argument('--mapq-counts')
    p.add_argument('--merge', nargs='+')
    p.add_argument('--out', required=True)
    a = p.parse_args()
    if a.merge:
        if any((a.idxstats, a.gene_map, a.sample, a.total_reads, a.mapq_counts)):
            p.error('--merge cannot be combined with sample inputs')
        result = pd.concat([pd.read_csv(f, sep='\t', keep_default_na=False, dtype={'sample': str}) for f in a.merge], ignore_index=True).sort_values('sample', kind='stable')
    else:
        if not all((a.idxstats, a.gene_map, a.sample)):
            p.error('--idxstats, --gene-map and --sample are required without --merge')
        result = summarize(a.idxstats, a.gene_map, a.sample, a.total_reads, a.mapq_counts)
    result.to_csv(a.out, sep='\t', index=False)


if __name__ == '__main__':
    main()
