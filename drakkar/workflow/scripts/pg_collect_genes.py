"""Collect nucleotide genes from pangenome clusters."""
import argparse
import csv
import re
from pathlib import Path


def valid_name(name):
    return bool(re.fullmatch(r'[A-Za-z0-9._-]+', name)) and not name.startswith('.')


def batch_clusters(path):
    with open(path, newline='') as stream:
        clusters = sorted({c for row in csv.DictReader(stream, delimiter='\t')
                           for c in row['clusters'].split(',') if c})
    for cluster in clusters:
        if not valid_name(cluster):
            raise ValueError(f'Invalid cluster name: {cluster}')
    return clusters


def gene_rows(clusters_dir, batches_table):
    seen = set()
    for cluster in batch_clusters(batches_table):
        path = Path(clusters_dir) / cluster / 'genes.tsv'
        if not path.is_file():
            raise ValueError(f'Missing genes.tsv for cluster {cluster}')
        with path.open(newline='') as stream:
            for row in csv.DictReader(stream, delimiter='\t'):
                gene, genome = row['gene'], row['genome']
                if not valid_name(genome) or genome == 'decoy':
                    raise ValueError(f'Invalid genome name: {genome}')
                if gene in seen:
                    raise ValueError(f'Duplicate gene id {gene} in cluster {cluster}')
                seen.add(gene)
                yield cluster, row


def fasta_records(path):
    name, parts = None, []
    with open(path) as stream:
        for line in stream:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(parts)
                name, parts = line[1:].split()[0], []
            elif name is not None:
                parts.append(''.join(line.split()))
        if name is not None:
            yield name, ''.join(parts)


def write_record(stream, name, sequence):
    stream.write(f'>{name}\n')
    for i in range(0, len(sequence), 80):
        stream.write(sequence[i:i + 80] + '\n')


def collect_genes(clusters_dir, batches_table, prodigal, out_fna):
    needed = {}
    for cluster, row in gene_rows(clusters_dir, batches_table):
        needed.setdefault(row['genome'], {})[row['gene']] = cluster
    with open(out_fna, 'w') as output:
        for genome in sorted(needed):
            genes = needed[genome]
            sequences = {name: seq for name, seq in fasta_records(Path(prodigal) / f'{genome}.fna') if name in genes}
            for gene in sorted(genes):
                if gene not in sequences:
                    raise ValueError(f'Missing gene {gene} in FASTA for cluster {genes[gene]}')
                write_record(output, gene, sequences[gene])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('clusters-dir', 'batches-table', 'prodigal', 'out-fna'):
        parser.add_argument('--' + name, required=True)
    args = parser.parse_args()
    collect_genes(args.clusters_dir, args.batches_table, args.prodigal, args.out_fna)


if __name__ == '__main__':
    main()
