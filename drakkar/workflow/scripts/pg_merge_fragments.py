"""Merge alternative gene forms and strict split genes using genomic context.

Conserved complete same-strand neighbours and frequent non-adjacent
co-occurrence veto a merge. Exclusive forms must share pooled neighbouring
families; split genes must be short, adjacent and partial or at an edge.
Split support fractions use the rarer family; exclusive support must cover
min_fraction of genomes containing any flanking context family. Hub neighbours
with more than max_hub_degree distinct neighbours are omitted from the candidate
index. Candidate enumeration costs O(context edges * max_hub_degree); the
partner cap bounds retained candidates per family. For split
genes, each half is compared to full-length copies when available; otherwise
homology is skipped.
Candidates are recomputed each pass and ties resolve to the lowest family id.
Without proteins, the exclusive rule uses context alone and is weaker.
"""
import argparse
from collections import defaultdict
from itertools import combinations
import sys

import pandas as pd
from pg_graph import build_adjacency, load_coords, load_genes


def load_proteins(paths):
    sequences = {}
    for path in paths:
        gene = None
        with open(path, encoding='utf-8') as handle:
            for line in handle:
                if line.startswith('>'):
                    fields = line[1:].split()
                    gene = fields[0] if fields else None
                    if gene is not None:
                        if gene in sequences:
                            print(f'Warning: duplicate protein gene id: {gene}', file=sys.stderr)
                        sequences[gene] = ''
                elif gene is not None:
                    sequences[gene] += line.strip().upper()
    return sequences


def merge_fragments(genes, coords, min_support=3, min_fraction=0.5, max_gap=300, max_passes=5,
                    max_cooccur=0.1, min_context=0.5, neighbour_k=2, operon_fraction=0.5,
                    fragment_fraction=0.8, proteins=None, min_homology=0.3, homology_k=5, rejected=None, max_candidates=200, max_hub_degree=60):
    genes = genes.copy()
    logs = []
    rejected_pairs = set()
    for _ in range(max_passes):
        samples = {}
        kmers = {}
        if proteins is not None:
            for family, group in genes.groupby('family', sort=False):
                available = [gene for gene in group.gene if gene in proteins and len(proteins[gene]) >= homology_k]
                samples[family] = sorted(available, key=lambda gene: (-len(proteins[gene]), gene))[:3]
            def gene_kmers(gene):
                if gene not in kmers:
                    seq = proteins[gene]
                    kmers[gene] = {seq[i:i+homology_k] for i in range(len(seq)-homology_k+1)}
                return kmers[gene]
            def containment(a, b):
                scores = [len(x & y) / min(len(x), len(y))
                          for left in samples.get(a, []) for right in samples.get(b, [])
                          for x, y in [(gene_kmers(left), gene_kmers(right))]]
                return max(scores) if scores else None
        graph = build_adjacency(genes, coords)
        genomes = {f: set(g.genome) for f, g in genes.groupby('family')}
        lengths = graph.data.groupby('family').length_nt.max().to_dict()
        contexts = defaultdict(set)
        inverted = defaultdict(set)
        pairs = defaultdict(list)
        for genome, contigs in graph.orders.items():
            for ordered in contigs.values():
                for i, row in enumerate(ordered):
                    for neighbour in ordered[max(0, i-neighbour_k):i] + ordered[i+1:i+neighbour_k+1]:
                        if neighbour.family != row.family:
                            contexts[row.family].add(neighbour.family)
                    if i + 1 == len(ordered):
                        continue
                    other = ordered[i+1]
                    if row.family == other.family or row.strand != other.strand or max(row.start, other.start) - min(row.end, other.end) - 1 > max_gap:
                        continue
                    edge1 = bool(row.contig_edge) or str(row.partial).zfill(2) != '00' or i == 0
                    edge2 = bool(other.contig_edge) or str(other.partial).zfill(2) != '00' or i + 1 == len(ordered)-1
                    pairs[tuple(sorted((row.family, other.family)))].append((genome, row, other, edge1, edge2))
        for family, neighbours in contexts.items():
            for neighbour in neighbours:
                if len(contexts[neighbour]) <= max_hub_degree:
                    inverted[neighbour].add(family)
        candidates = set(pairs)
        partner_counts = defaultdict(int)
        capped = set()
        for families in inverted.values():
            for a, b in combinations(sorted(families), 2):
                if (a, b) in candidates:
                    continue
                if partner_counts[a] >= max_candidates or partner_counts[b] >= max_candidates:
                    capped.update(f for f in (a, b) if partner_counts[f] >= max_candidates)
                    continue
                rare = min(len(genomes[a]), len(genomes[b]))
                if len(genomes[a] & genomes[b]) <= max_cooccur * rare:
                    candidates.add((a, b))
                    partner_counts[a] += 1
                    partner_counts[b] += 1
        if capped:
            print(f'Candidate cap reached for {len(capped)} families (max {max_candidates})', file=sys.stderr)
        def veto(a, b):
            rare = min(len(genomes[a]), len(genomes[b]))
            rows = pairs.get(tuple(sorted((a, b))), [])
            adjacent = {g for g, _, _, _, _ in rows}
            complete = {g for g, _, _, e1, e2 in rows if not e1 and not e2}
            return (len(complete) / rare >= operon_fraction or
                    len((genomes[a] & genomes[b]) - adjacent) / rare > max_cooccur)

        chosen = []
        for a, b in sorted(candidates):
            rare = min(len(genomes[a]), len(genomes[b]))
            both = genomes[a] & genomes[b]
            rows = pairs.get((a, b), [])
            adjacent = {g for g, _, _, _, _ in rows}
            cooccurrence = len(both) / rare
            if veto(a, b):
                continue
            context_a = contexts[a] - {a, b}
            context_b = contexts[b] - {a, b}
            union = context_a | context_b
            context = len(context_a & context_b) / len(union) if union else 0
            support = len(genomes[a] | genomes[b])
            rule = None
            context_genomes = set().union(*(genomes[f] for f in union)) if union else set()
            if cooccurrence <= max_cooccur and support >= min_support and context_genomes and support / len(context_genomes) >= min_fraction and context >= min_context:
                rule = 'exclusive'
            else:
                if len({g for g, _, _, e1, e2 in rows if e1 or e2}) < min_support:
                    continue
                longest = max(lengths.get(a, 0), lengths.get(b, 0))
                split_support = {g for g, x, y, e1, e2 in rows
                                 if (e1 or e2) and x.length_nt + y.length_nt <= 1.5 * longest
                                 and x.length_nt < fragment_fraction * longest and y.length_nt < fragment_fraction * longest}
                if len(split_support) >= min_support and len(split_support) / rare >= min_fraction:
                    rule = 'split_gene'
            if rule:
                homology = None
                check_homology = proteins is not None
                log_reason = None
                if check_homology and rule == 'split_gene':
                    longest = max(lengths.get(a, 0), lengths.get(b, 0))
                    members_data = graph.data[graph.data.family.isin((a, b))]
                    full = [row.gene for row in members_data.itertuples(index=False)
                            if row.length_nt >= fragment_fraction * longest and row.gene in proteins
                            and len(proteins[row.gene]) >= homology_k]
                    halves = {family: [row.gene for row in members_data.itertuples(index=False)
                                       if row.family == family and row.length_nt < fragment_fraction * longest
                                       and row.gene in proteins and len(proteins[row.gene]) >= homology_k]
                              for family in (a, b)}
                    # No full-length copy in the data: the two halves need not share k-mers.
                    if not any(members_data.length_nt >= fragment_fraction * longest):
                        check_homology = False
                        log_reason = 'split_gene_no_full_length'
                    elif full and all(halves.values()):
                        full = sorted(full, key=lambda gene: (-len(proteins[gene]), gene))[:3]
                        scores = []
                        for family in (a, b):
                            half = sorted(halves[family], key=lambda gene: (-len(proteins[gene]), gene))[:3]
                            scores.append(max(len(gene_kmers(x) & gene_kmers(y)) /
                                              min(len(gene_kmers(x)), len(gene_kmers(y)))
                                              for x in half for y in full))
                        homology = min(scores)
                elif check_homology:
                    homology = containment(a, b)
                if check_homology and (homology is None or homology < min_homology):
                    if rejected is not None and (a, b, rule) not in rejected_pairs:
                        rejected.append(dict(family_a=a, family_b=b, rule=rule, homology=homology, reason='no_protein' if homology is None else 'low_homology'))
                        rejected_pairs.add((a, b, rule))
                    continue
                chosen.append((a, b, len(adjacent), rare, rule, cooccurrence, homology, log_reason))
        before = len(logs)
        parent = {family: family for pair in chosen for family in pair[:2]}
        def root(family):
            while parent[family] != family:
                family = parent[family]
            return family
        members = {family: {family} for family in parent}
        for a, b, support, rare, rule, cooccurrence, homology, log_reason in chosen:
            x, y = sorted((root(a), root(b)))
            if x != y and not any(veto(left, right) for left in members[x] for right in members[y]):
                parent[y] = x
                members[x].update(members.pop(y))
                logs.append(dict(family_kept=x, family_merged=y, n_genomes_adjacent=support, n_genomes_rarer=rare,
                                 reason=log_reason or ('shared context for exclusive forms' if rule == 'exclusive' else 'partial or edge split gene'),
                                 rule=rule, cooccurrence=cooccurrence, homology=homology))
        if len(logs) == before:
            break
        genes['family'] = genes.family.map(lambda family: root(family) if family in parent else family)
    return genes, pd.DataFrame(logs, columns=['family_kept', 'family_merged', 'n_genomes_adjacent', 'n_genomes_rarer', 'reason', 'rule', 'cooccurrence', 'homology'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ('genes', 'coords', 'out-genes', 'out-log'):
        parser.add_argument('--' + option, required=True)
    parser.add_argument('--min-support', type=int, default=3)
    parser.add_argument('--min-fraction', type=float, default=0.5)
    parser.add_argument('--max-gap', type=int, default=300)
    parser.add_argument('--max-passes', type=int, default=5)
    parser.add_argument('--max-cooccur', type=float, default=0.1)
    parser.add_argument('--min-context', type=float, default=0.5)
    parser.add_argument('--neighbour-k', type=int, default=2)
    parser.add_argument('--operon-fraction', type=float, default=0.5)
    parser.add_argument('--fragment-fraction', type=float, default=0.8)
    parser.add_argument('--proteins', nargs='+')
    parser.add_argument('--min-homology', type=float, default=0.3)
    parser.add_argument('--homology-k', type=int, default=5)
    parser.add_argument('--out-rejected')
    parser.add_argument('--max-candidates', type=int, default=200)
    parser.add_argument('--max-hub-degree', type=int, default=60)
    args = parser.parse_args()
    if args.homology_k < 1:
        parser.error('--homology-k must be positive')
    rejected = []
    genes, log = merge_fragments(load_genes(args.genes), load_coords(args.coords), args.min_support, args.min_fraction, args.max_gap, args.max_passes,
                                 args.max_cooccur, args.min_context, args.neighbour_k, args.operon_fraction, args.fragment_fraction,
                                 load_proteins(args.proteins) if args.proteins else None, args.min_homology, args.homology_k, rejected, args.max_candidates, args.max_hub_degree)
    genes.to_csv(args.out_genes, sep='\t', index=False)
    log.to_csv(args.out_log, sep='\t', index=False)
    if args.out_rejected:
        pd.DataFrame(rejected, columns=['family_a', 'family_b', 'rule', 'homology', 'reason']).to_csv(args.out_rejected, sep='\t', index=False)


if __name__ == '__main__':
    main()
