"""Merge conservative fragment candidates using shared gene adjacency.

Each supported genome has adjacent same-strand genes separated by at most
max_gap. Neither family may have multiple copies in a supporting genome.
Every supporting pair must either include a contig-edge gene or have combined
length at most 1.5 times the longest gene observed in the two families.
Support is measured against genomes containing the rarer family. Candidates
are re-evaluated each pass. Fragments below the mmseqs coverage cutoff form
their own families, so the 1.5x length rule mostly fires at contig edges.
"""
import argparse
from collections import Counter, defaultdict

import pandas as pd
from pg_graph import build_adjacency, load_coords, load_genes


def merge_fragments(genes, coords, min_support=3, min_fraction=0.5, max_gap=300, max_passes=5):
    genes = genes.copy()
    logs = []
    for _ in range(max_passes):
        graph = build_adjacency(genes, coords)
        counts = {f: Counter(g.genome) for f, g in genes.groupby('family')}
        lengths = graph.data.groupby('family').length_nt.max().to_dict()
        pairs = defaultdict(list)
        for contigs in graph.orders.values():
            for ordered in contigs.values():
                for a, b in zip(ordered, ordered[1:]):
                    if a.family == b.family or a.strand != b.strand or max(a.start, b.start) - min(a.end, b.end) - 1 > max_gap:
                        continue
                    pairs[tuple(sorted((a.family, b.family)))].append((a, b))
        chosen = []
        for (a, b), rows in sorted(pairs.items()):
            if any(counts[a][x.genome] > 1 or counts[b][x.genome] > 1 for x, _ in rows):
                continue
            if any(not (x.contig_edge or y.contig_edge or x.length_nt + y.length_nt <= 1.5 * max(lengths[a], lengths[b])) for x, y in rows):
                continue
            support = len({x.genome for x, _ in rows})
            rare = min(len(counts[a]), len(counts[b]))
            if support >= min_support and support / rare >= min_fraction:
                chosen.append((a, b, support, rare))
        if not chosen:
            break
        parent = {family: family for pair in chosen for family in pair[:2]}
        def root(family):
            while parent[family] != family:
                family = parent[family]
            return family
        for a, b, support, rare in chosen:
            x, y = sorted((root(a), root(b)))
            if x != y:
                parent[y] = x
                logs.append(dict(family_kept=x, family_merged=y, n_genomes_adjacent=support, n_genomes_rarer=rare,
                                 reason='same-strand adjacency and fragment length or contig edge'))
        genes['family'] = genes.family.map(lambda family: root(family) if family in parent else family)
    return genes, pd.DataFrame(logs, columns=['family_kept', 'family_merged', 'n_genomes_adjacent', 'n_genomes_rarer', 'reason'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ('genes', 'coords', 'out-genes', 'out-log'):
        parser.add_argument('--' + option, required=True)
    parser.add_argument('--min-support', type=int, default=3)
    parser.add_argument('--min-fraction', type=float, default=0.5)
    parser.add_argument('--max-gap', type=int, default=300)
    parser.add_argument('--max-passes', type=int, default=5)
    args = parser.parse_args()
    genes, log = merge_fragments(load_genes(args.genes), load_coords(args.coords), args.min_support, args.min_fraction, args.max_gap, args.max_passes)
    genes.to_csv(args.out_genes, sep='\t', index=False)
    log.to_csv(args.out_log, sep='\t', index=False)


if __name__ == '__main__':
    main()
