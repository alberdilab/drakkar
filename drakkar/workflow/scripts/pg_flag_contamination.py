"""Flag families on genome-private contigs; retain all genes."""
import argparse
import re

import pandas as pd
from pg_graph import build_adjacency, load_coords, load_genes


def flag_contamination(genes, coords, genome_contamination=None, alien_threshold=0.2, min_contig_genes=5, genome_contamination_threshold=5.0):
    graph = build_adjacency(genes, coords)
    data = graph.data.copy()
    shared = genes.groupby('family').genome.nunique().gt(1)
    data['shared'] = data.family.map(shared)
    contamination = {}
    if genome_contamination:
        table = pd.read_csv(genome_contamination, sep=None, engine='python')
        contamination = {re.sub(r"\.(fa|fna|fasta)$", "", str(g), flags=re.I): c for g, c in zip(table.genome, table.contamination)}
    contigs = []
    alien_keys = set()
    for (genome, contig), group in data.groupby(['genome', 'contig'], sort=True):
        fraction = float(group.shared.mean())
        alien = len(group) >= min_contig_genes and fraction < alien_threshold
        contigs.append(dict(genome=genome, contig=contig, n_genes=len(group), shared_fraction=fraction, alien=alien))
        if alien:
            alien_keys.add((genome, contig))
    data['alien'] = [(g, c) in alien_keys for g, c in zip(data.genome, data.contig)]
    flagged = set(data.loc[data.alien, 'gene'])
    rows = []
    for family, group in genes.groupby('family', sort=True):
        n = int(group.gene.isin(flagged).sum())
        high = any(float(contamination.get(g, 0)) >= genome_contamination_threshold for g in group.loc[group.gene.isin(flagged), 'genome'])
        reason = (f'alien contig; genome contamination >= {genome_contamination_threshold:g}%' if high else 'alien contig') if n else 'no alien contig'
        rows.append(dict(family=family, flag=n * 2 >= len(group), n_genes=len(group), n_flagged_genes=n, reason=reason))
    return (pd.DataFrame(rows, columns=['family', 'flag', 'n_genes', 'n_flagged_genes', 'reason']),
            pd.DataFrame(contigs, columns=['genome', 'contig', 'n_genes', 'shared_fraction', 'alien']))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ('genes', 'coords', 'out-flags', 'out-contigs'):
        parser.add_argument('--' + option, required=True)
    parser.add_argument('--genome-contamination')
    parser.add_argument('--alien-threshold', type=float, default=0.2)
    parser.add_argument('--min-contig-genes', type=int, default=5)
    parser.add_argument('--genome-contamination-threshold', type=float, default=5.0)
    args = parser.parse_args()
    flags, contigs = flag_contamination(load_genes(args.genes), load_coords(args.coords), args.genome_contamination, args.alien_threshold, args.min_contig_genes, args.genome_contamination_threshold)
    flags.to_csv(args.out_flags, sep='\t', index=False)
    contigs.to_csv(args.out_contigs, sep='\t', index=False)


if __name__ == '__main__':
    main()
