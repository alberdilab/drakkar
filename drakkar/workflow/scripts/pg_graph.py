"""Parse gene coordinates and construct a shared contig adjacency graph."""
import argparse
from collections import defaultdict
import re

import pandas as pd

COORD_COLUMNS = ['gene', 'genome', 'contig', 'index', 'start', 'end', 'strand', 'length_nt', 'partial', 'contig_edge']
GENE_COLUMNS = ['gene', 'genome', 'family']
EDGE_COLUMNS = ['family_a', 'family_b', 'n_genomes_adjacent', 'n_same_strand']


def parse_coords(faa):
    rows = []
    for path in faa:
        with open(path, encoding='utf-8') as handle:
            for line in handle:
                if not line.startswith('>'):
                    continue
                fields = line[1:].strip().split(' # ')
                gene = fields[0].split()[0]
                genome, gene_id = gene.split('^', 1)
                contig, index = gene_id.rsplit('_', 1)
                start, end, strand = map(int, fields[1:4])
                match = re.search(r'(?:^|;)partial=([^;\s]+)', fields[4])
                partial = match.group(1) if match else '00'
                rows.append(dict(gene=gene, genome=genome, contig=contig, index=int(index), start=start, end=end,
                                 strand=strand, length_nt=abs(end-start)+1, partial=partial, contig_edge=partial != '00'))
    frame = pd.DataFrame(rows, columns=COORD_COLUMNS)
    for _, group in frame.groupby(['genome', 'contig'], sort=False):
        ordered = group.sort_values('index')
        frame.loc[[ordered.index[0], ordered.index[-1]], 'contig_edge'] = True
    return frame


def load_coords(path):
    frame = pd.read_csv(path, sep='\t', dtype={'partial': str})
    frame['contig_edge'] = frame['contig_edge'].astype(str).str.lower().isin(['true', '1'])
    return frame


def load_genes(path):
    return pd.read_csv(path, sep='\t', dtype=str)


class Adjacency:
    def __init__(self, genes, coords):
        self.data = coords.merge(genes[['gene', 'family']], on='gene', how='inner', validate='one_to_one')
        self.orders = {}
        self.positions = {}
        edges = defaultdict(lambda: [set(), set()])
        for (genome, contig), group in self.data.groupby(['genome', 'contig'], sort=True):
            ordered = list(group.sort_values(['index', 'gene']).itertuples(index=False))
            self.orders.setdefault(genome, {})[contig] = ordered
            for i, row in enumerate(ordered):
                self.positions[row.gene] = (ordered, i)
            for a, b in zip(ordered, ordered[1:]):
                key = tuple(sorted((a.family, b.family)))
                edges[key][0].add(genome)
                if a.strand == b.strand:
                    edges[key][1].add(genome)
        self.edges = pd.DataFrame([(*key, len(v[0]), len(v[1])) for key, v in sorted(edges.items())], columns=EDGE_COLUMNS)

    def neighbour_families(self, gene, k):
        ordered, i = self.positions[gene]
        return {row.family for row in ordered[max(0, i-k):i] + ordered[i+1:i+k+1] if row.family != ordered[i].family}


def build_adjacency(genes, coords):
    return Adjacency(genes, coords)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    coords = sub.add_parser('coords')
    coords.add_argument('--faa', nargs='+', required=True)
    coords.add_argument('--out', required=True)
    args = parser.parse_args()
    parse_coords(args.faa).to_csv(args.out, sep='\t', index=False)


if __name__ == '__main__':
    main()
