"""Find co-carried, locally adjacent variable gene-family modules."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pg_graph import build_adjacency, load_coords, load_genes


MODULE_COLUMNS = ['cluster', 'module', 'family', 'class', 'n_genomes', 'module_size']
ISLAND_COLUMNS = ['cluster', 'module', 'n_families', 'n_genomes_carrying',
                  'mean_span_genes', 'mean_length_nt', 'n_contigs_split',
                  'prevalence', 'class_mix']
CLASS_ORDER = ('core', 'soft_core', 'shell', 'cloud', 'unclassified')


def find_modules(genes, matrix, families, coords, cluster, min_cosence=0.9,
                 min_adjacent_fraction=0.7, min_module_size=3, max_gap_genes=2):
    """Return family and island tables; adjacency counts each genome once per pair."""
    if not 0 <= min_cosence <= 1 or not 0 <= min_adjacent_fraction <= 1:
        raise ValueError('fractions must be between 0 and 1')
    if min_module_size < 1 or max_gap_genes < 0:
        raise ValueError('module size must be positive and max gap nonnegative')
    for frame, columns in ((genes, ('gene', 'genome', 'family')),
                           (matrix, ('family',)), (families, ('family', 'class')),
                           (coords, ('gene', 'genome', 'contig', 'index', 'start', 'end'))):
        missing = set(columns) - set(frame.columns)
        if missing:
            raise ValueError(f'missing columns: {sorted(missing)}')
        if frame[list(columns)].isna().any().any():
            raise ValueError(f'missing values in {columns}')
    genomes = list(matrix.columns[1:])
    if matrix.columns[0] != 'family' or len(genomes) != len(set(genomes)):
        raise ValueError('matrix must start with family and have unique genome columns')
    if matrix.family.duplicated().any() or families.family.duplicated().any():
        raise ValueError('duplicate family identifiers')
    if genes.gene.duplicated().any() or coords.gene.duplicated().any():
        raise ValueError('duplicate gene identifiers')
    if not set(genes.genome).issubset(genomes):
        raise ValueError('genes contain a genome absent from the matrix')
    if not set(genes.gene).issubset(coords.gene):
        raise ValueError('genes are missing coordinates')
    values = matrix[genomes].to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any() or (values != np.floor(values)).any():
        raise ValueError('matrix copy numbers must be finite nonnegative integers')
    present = values > 0
    counts = present.sum(axis=1)
    classes = families.set_index('family')['class']
    if not set(matrix.family).issubset(classes.index):
        raise ValueError('matrix families are missing classifications')
    class_values = matrix.family.map(classes)
    if class_values.isna().any():
        raise ValueError('missing family classification')
    selected = (counts > 0) & (counts < len(genomes)) & (class_values.to_numpy() != 'unclassified')
    family_ids = matrix.family.to_numpy(dtype=str)[selected]
    family_classes = class_values.to_numpy(dtype=str)[selected]
    family_counts = counts[selected]
    binary = present[selected]
    size = len(family_ids)
    empty_modules = pd.DataFrame(columns=MODULE_COLUMNS)
    empty_islands = pd.DataFrame(columns=ISLAND_COLUMNS)
    if not size:
        return empty_modules, empty_islands, 0

    # Python integer bitsets keep Jaccard checks cheap even for 206 genomes.
    masks = [sum(1 << int(i) for i in np.flatnonzero(row)) for row in binary]
    code = {family: i for i, family in enumerate(family_ids)}
    genome_code = {genome: i for i, genome in enumerate(genomes)}
    graph = build_adjacency(genes, coords)
    adjacent = {}
    width = max_gap_genes + 2  # one neighbour plus intervening genes
    for genome, contigs in graph.orders.items():
        bit = 1 << genome_code[genome]
        for ordered in contigs.values():
            codes = [code.get(row.family, -1) for row in ordered]
            for i, a in enumerate(codes):
                if a < 0:
                    continue
                for b in codes[i + 1:i + width]:
                    if b < 0 or a == b:
                        continue
                    left, right = (a, b) if a < b else (b, a)
                    key = left * size + right
                    seen = adjacent.get(key)
                    if seen is None:
                        both = (masks[left] & masks[right]).bit_count()
                        union = (masks[left] | masks[right]).bit_count()
                        if both / union < min_cosence:
                            continue
                        seen = 0
                    adjacent[key] = seen | bit

    parent = list(range(size))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for key, adjacent_mask in adjacent.items():
        a, b = divmod(key, size)
        both = (masks[a] & masks[b]).bit_count()
        if adjacent_mask.bit_count() / both >= min_adjacent_fraction:
            parent[root(a)] = root(b)
    components = defaultdict(list)
    for i in range(size):
        components[root(i)].append(i)
    components = [members for members in components.values() if len(members) >= min_module_size]
    components.sort(key=lambda members: (-len(members), min(family_ids[i] for i in members)))
    if not components:
        return empty_modules, empty_islands, size

    carrying = [binary[members].sum(axis=0) >= int(np.ceil(0.8 * len(members)))
                for members in components]
    member_module = {family_ids[i]: module_i for module_i, members in enumerate(components)
                     for i in members}
    # Collect spans in one pass. A split genome uses the contig containing the
    # most distinct module families; ties use the contig name.
    spans = defaultdict(lambda: [set(), None, None, None, None])
    for genome, contigs in graph.orders.items():
        g = genome_code[genome]
        for contig, ordered in contigs.items():
            for position, row in enumerate(ordered):
                module_i = member_module.get(row.family)
                if module_i is None or not carrying[module_i][g]:
                    continue
                record = spans[module_i, g, contig]
                record[0].add(row.family)
                record[1] = position if record[1] is None else min(record[1], position)
                record[2] = position if record[2] is None else max(record[2], position)
                record[3] = row.start if record[3] is None else min(record[3], row.start)
                record[4] = row.end if record[4] is None else max(record[4], row.end)
    by_module_genome = defaultdict(list)
    for (module_i, g, contig), record in spans.items():
        by_module_genome[module_i, g].append((contig, record))

    module_rows, island_rows = [], []
    for module_i, members in enumerate(components):
        name = f'{cluster}_M{module_i + 1}'
        for i in sorted(members, key=lambda i: family_ids[i]):
            module_rows.append((cluster, name, family_ids[i], family_classes[i],
                                int(family_counts[i]), len(members)))
        gene_spans, nt_spans = [], []
        split = 0
        for g in np.flatnonzero(carrying[module_i]):
            contig_records = by_module_genome.get((module_i, g), [])
            if not contig_records:
                raise ValueError('carrying genome has no module coordinates')
            split += len(contig_records) > 1
            _, record = min(contig_records, key=lambda item: (-len(item[1][0]), item[0]))
            gene_spans.append(record[2] - record[1] + 1)
            nt_spans.append(record[4] - record[3] + 1)
        class_counts = Counter(family_classes[i] for i in members)
        mix_names = list(CLASS_ORDER) + sorted(set(class_counts) - set(CLASS_ORDER))
        mix = ';'.join(f'{name}:{class_counts[name]}' for name in mix_names)
        n_carrying = int(carrying[module_i].sum())
        island_rows.append((cluster, name, len(members), n_carrying,
                            float(np.median(gene_spans)) if gene_spans else np.nan,
                            float(np.mean(nt_spans)) if nt_spans else np.nan,
                            int(split), n_carrying / len(genomes) if genomes else 0.0, mix))
    return (pd.DataFrame(module_rows, columns=MODULE_COLUMNS),
            pd.DataFrame(island_rows, columns=ISLAND_COLUMNS), size)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('genes', 'matrix', 'families', 'coords', 'cluster', 'out-modules', 'out-islands'):
        parser.add_argument('--' + name, required=True)
    parser.add_argument('--min-cosence', type=float, default=0.9)
    parser.add_argument('--min-adjacent-fraction', type=float, default=0.7)
    parser.add_argument('--min-module-size', type=int, default=3)
    parser.add_argument('--max-gap-genes', type=int, default=2)
    args = parser.parse_args()
    modules, islands, candidates = find_modules(
        load_genes(args.genes), pd.read_csv(args.matrix, sep='\t', dtype={'family': str}),
        pd.read_csv(args.families, sep='\t', dtype={'family': str}), load_coords(args.coords),
        args.cluster, args.min_cosence, args.min_adjacent_fraction,
        args.min_module_size, args.max_gap_genes)
    modules.to_csv(args.out_modules, sep='\t', index=False)
    islands.to_csv(args.out_islands, sep='\t', index=False)
    largest = int(islands.n_families.max()) if not islands.empty else 0
    print(f'Candidate families: {candidates}; modules: {len(islands)}; largest module size: {largest}',
          file=sys.stderr)


if __name__ == '__main__':
    main()
