"""Split multicopy families into conserved neighbourhood components."""
import argparse
import sys
from collections import Counter

import pandas as pd
from pg_graph import build_adjacency, load_coords, load_genes


def split_paralogs(genes, coords, min_paralog_fraction=0.1, neighbour_k=2, min_group_genes=3, min_jaccard=0.3, max_family_genes=5000):
    genes = genes.copy()
    graph = build_adjacency(genes, coords)
    logs = []
    for family, group in genes.groupby('family', sort=True):
        if len(group) > max_family_genes:
            print(f"Skipping {family}: {len(group)} genes exceeds {max_family_genes}", file=sys.stderr)
            continue
        counts = Counter(group.genome)
        if sum(n > 1 for n in counts.values()) / len(counts) < min_paralog_fraction:
            continue
        ids = sorted(group.gene)
        if any(gene not in graph.positions for gene in ids):
            continue
        neighbours = [graph.neighbour_families(gene, neighbour_k) for gene in ids]
        parent = list(range(len(ids)))
        def root(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i
        for i in range(len(ids)):
            for j in range(i):
                union = neighbours[i] | neighbours[j]
                if union and len(neighbours[i] & neighbours[j]) / len(union) >= min_jaccard:
                    parent[root(i)] = root(j)
        components = {}
        for i, gene in enumerate(ids):
            if neighbours[i]:
                components.setdefault(root(i), []).append(gene)
        for i, gene in enumerate(ids):
            if neighbours[i] or not components:
                continue
            position = graph.data.set_index("gene")
            row = position.loc[gene]
            candidates = [(abs(row.start - position.loc[other].start), key) for key, part in components.items() for other in part if position.loc[other].genome == row.genome]
            key = min(candidates)[1] if candidates else min(components, key=lambda k: (-len(components[k]), k))
            components[key].append(gene)
        groups = sorted(components.values(), key=lambda x: x[0])
        genome_by_gene = group.set_index('gene').genome.to_dict()
        if len(groups) < 2 or any(len(part) < min_group_genes or
                                  sum(n == 1 for n in Counter(genome_by_gene[g] for g in part).values()) / len(set(genome_by_gene[g] for g in part)) < 0.8
                                  for part in groups):
            continue
        for number, part in enumerate(groups, 1):
            new = f'{family}_p{number}'
            genes.loc[genes.gene.isin(part), 'family'] = new
            logs.append(dict(family=family, new_family=new, n_genes=len(part)))
    return genes, pd.DataFrame(logs, columns=['family', 'new_family', 'n_genes'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ('genes', 'coords', 'out-genes', 'out-log'):
        parser.add_argument('--' + option, required=True)
    parser.add_argument('--min-paralog-fraction', type=float, default=0.1)
    parser.add_argument('--neighbour-k', type=int, default=2)
    parser.add_argument('--min-group-genes', type=int, default=3)
    parser.add_argument('--min-jaccard', type=float, default=0.3)
    parser.add_argument('--max-family-genes', type=int, default=5000)
    args = parser.parse_args()
    genes, log = split_paralogs(load_genes(args.genes), load_coords(args.coords), args.min_paralog_fraction, args.neighbour_k, args.min_group_genes, args.min_jaccard, args.max_family_genes)
    genes.to_csv(args.out_genes, sep='\t', index=False)
    log.to_csv(args.out_log, sep='\t', index=False)


if __name__ == '__main__':
    main()
