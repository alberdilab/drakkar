"""Collect representative proteins from pangenome gene families."""
import argparse
import csv
import re
from pathlib import Path


def valid_name(name):
    return bool(re.fullmatch(r'[A-Za-z0-9._-]+', name)) and not name.startswith('.')


def read_fasta(path, needed):
    sequences = {}
    gene = None
    with open(path) as stream:
        for line in stream:
            if line.startswith('>'):
                name = line[1:].split()[0]
                gene = name if name in needed else None
                if gene is not None:
                    sequences[gene] = []
            elif gene is not None:
                sequences[gene].append(line.strip())
    return {gene: ''.join(parts).replace('*', '') for gene, parts in sequences.items()}


def collect_representatives(clusters_dir, prodigal, out_faa, out_index, clusters_table=None, batches_table=None):
    if batches_table:
        with open(batches_table, newline='') as stream:
            clusters = sorted({cluster for row in csv.DictReader(stream, delimiter='\t')
                               for cluster in row['clusters'].split(',') if cluster})
        paths = []
        for cluster in clusters:
            if not valid_name(cluster):
                raise ValueError(f'Invalid cluster name: {cluster}')
            path = Path(clusters_dir) / cluster / 'families.tsv'
            if not path.is_file():
                raise ValueError(f'Missing families.tsv for cluster {cluster}')
            paths.append(path)
    else:
        paths = sorted(Path(clusters_dir).glob('*/families.tsv'))
    rows, needed, seen = [], {}, set()
    for path in paths:
        cluster = path.parent.name
        if not valid_name(cluster):
            raise ValueError(f'Invalid cluster name: {cluster}')
        with path.open(newline='') as stream:
            for row in csv.DictReader(stream, delimiter='\t'):
                gene, family = row['representative'], row['family']
                label = f'cluster {cluster}, family {family}, gene {gene}'
                if gene in seen:
                    raise ValueError(f'Duplicate representative: {label}')
                seen.add(gene)
                genome = gene.split('^', 1)[0]
                if not valid_name(genome):
                    raise ValueError(f'Invalid genome name: {genome}')
                needed.setdefault(genome, set()).add(gene)
                rows.append((gene, cluster, family, row.get('class', ''), row.get('n_genomes', ''), label))
    sequences = {}
    for genome, genes in needed.items():
        try:
            sequences.update(read_fasta(Path(prodigal) / f'{genome}.faa', genes))
        except FileNotFoundError as error:
            label = next(row[-1] for row in rows if row[0] in genes)
            raise ValueError(f'Missing representative FASTA for {label}') from error
    with open(out_faa, 'w') as fasta, open(out_index, 'w', newline='') as index:
        writer = csv.writer(index, delimiter='\t', lineterminator='\n')
        writer.writerow(['gene', 'cluster', 'family', 'class', 'n_genomes'])
        for gene, cluster, family, category, n_genomes, label in rows:
            if gene not in sequences:
                raise ValueError(f'Missing representative: {label}')
            sequence = sequences[gene]
            fasta.write(f'>{gene}\n')
            for i in range(0, len(sequence), 80):
                fasta.write(sequence[i:i + 80] + '\n')
            writer.writerow([gene, cluster, family, category, n_genomes])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--clusters-dir', required=True)
    parser.add_argument('--prodigal', required=True)
    parser.add_argument('--out-faa', required=True)
    parser.add_argument('--out-index', required=True)
    parser.add_argument('--clusters-table')
    parser.add_argument('--batches-table')
    args = parser.parse_args()
    collect_representatives(args.clusters_dir, args.prodigal, args.out_faa, args.out_index, args.clusters_table, args.batches_table)


if __name__ == '__main__':
    main()
