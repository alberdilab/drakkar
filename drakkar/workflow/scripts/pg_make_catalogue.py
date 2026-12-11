"""Build a gene and decoy mapping catalogue.

Split mmseqs groups by pangenome family before choosing catalogue genes.
"""
import argparse
import csv
import lzma
import re
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

from pg_collect_genes import batch_clusters, fasta_records, gene_rows, valid_name, write_record


def cluster_name(secondary_cluster):
    return 'C' + re.sub(r'[^A-Za-z0-9]', '_', secondary_cluster)


def rows(path, delimiter):
    with open(path, newline='') as stream:
        yield from csv.DictReader(stream, delimiter=delimiter)


def genome_stem(filename):
    for suffix in ('.fa', '.fna', '.fasta'):
        if filename.endswith(suffix):
            filename = filename[:-len(suffix)]
    return filename


def make_catalogue(genes_fna, mmseqs_cluster, clusters_dir, batches_table, genome_catalogue,
                   wdb, clusters_table, cdb, out_fna, out_map, out_members, out_decoys, decoys='all'):
    if decoys not in ('all', 'related', 'none'):
        raise ValueError(f'Invalid decoy mode: {decoys}')
    genes = {row['gene']: (cluster, row['family'])
             for cluster, row in gene_rows(clusters_dir, batches_table)}
    families = {}
    for cluster in batch_clusters(batches_table):
        for row in rows(Path(clusters_dir) / cluster / 'families.tsv', '\t'):
            families[cluster, row['family']] = (row['class'], row['corrected_frequency'], row['n_genomes'])
    members = {}
    with open(mmseqs_cluster, newline='') as stream:
        for rep, member in csv.reader(stream, delimiter='\t'):
            if member in members:
                raise ValueError(f'Duplicate mmseqs member: {member}')
            members[member] = rep
    if set(members) != set(genes):
        raise ValueError('mmseqs members do not match pangenome genes')
    mmseqs_reps = set(members.values())
    if any(members.get(rep) != rep for rep in mmseqs_reps):
        raise ValueError('Each mmseqs representative must be its own member')
    gene_lengths = {}
    for gene, sequence in fasta_records(genes_fna):
        if gene in members:
            if gene in gene_lengths:
                raise ValueError(f'Duplicate gene FASTA record: {gene}')
            gene_lengths[gene] = len(sequence)
    if set(gene_lengths) != set(members):
        raise ValueError('Missing member in genes FASTA')
    groups = defaultdict(list)
    for member, rep in members.items():
        groups[rep, genes[member]].append(member)
    within_family = {}
    for (rep, family), group in groups.items():
        chosen = rep if rep in group else min(group, key=lambda gene: (-gene_lengths[gene], gene))
        for member in group:
            within_family[member] = chosen
    members = within_family
    counts = Counter(members.values())
    if {genes[rep] for rep in counts} != set(genes.values()):
        raise ValueError('Not every pangenome family has a catalogue gene')
    decoy_genomes = {}
    related_genomes = set()
    pangenome_primary = set()
    if decoys != 'none':
        pangenome_clusters = set(batch_clusters(batches_table))
        decoy_clusters = {row['cluster'] for row in rows(clusters_table, '\t')} - pangenome_clusters
        for cluster in decoy_clusters:
            if not valid_name(cluster):
                raise ValueError(f'Invalid cluster name: {cluster}')
        secondary = {}
        primary = defaultdict(set)
        for row in rows(cdb, ','):
            name = cluster_name(row['secondary_cluster'])
            if name in secondary and secondary[name] != row['secondary_cluster']:
                raise ValueError(f'Cluster name collision: {name}')
            secondary[name] = row['secondary_cluster']
            primary[name].add(row['primary_cluster'])
        for cluster in pangenome_clusters:
            pangenome_primary.update(primary[cluster])
        winners = {}
        for row in rows(wdb, ','):
            name = cluster_name(row['cluster'])
            if name in decoy_clusters and secondary.get(name) == row['cluster']:
                genome = genome_stem(row['genome'])
                if not valid_name(genome) or genome == 'decoy':
                    raise ValueError(f'Invalid genome name: {genome}')
                if name in winners:
                    raise ValueError(f'Multiple winners for cluster {name}')
                winners[name] = genome
        for cluster in sorted(decoy_clusters):
            if cluster not in winners:
                raise ValueError(f'No winner for cluster {cluster}')
        for cluster, genome in winners.items():
            if len(primary[cluster]) != 1:
                raise ValueError(f'Expected one primary cluster for {cluster}')
            primary_cluster = next(iter(primary[cluster]))
            decoy_genomes[genome] = (cluster, primary_cluster)
            if primary_cluster in pangenome_primary:
                related_genomes.add(genome)
        if decoys == 'related' and any(not primary[cluster] for cluster in pangenome_clusters):
            raise ValueError('Missing primary cluster for pangenome cluster')
    lengths = {}
    with open(out_fna, 'w') as fasta:
        for gene, sequence in fasta_records(genes_fna):
            if gene in counts:
                if gene in lengths:
                    raise ValueError(f'Duplicate representative FASTA record: {gene}')
                lengths[gene] = len(sequence)
                write_record(fasta, gene, sequence)
        if set(lengths) != set(counts):
            raise ValueError('Missing representative in genes FASTA')
        with open(out_decoys, 'w', newline='') as output:
            writer = csv.writer(output, delimiter='\t', lineterminator='\n')
            writer.writerow(['decoy_contig', 'genome', 'cluster', 'length', 'primary_cluster'])
            found = set()
            all_found = set()
            all_bp = related_bp = 0
            for contig, sequence in fasta_records(genome_catalogue) if decoys != 'none' else ():
                genome = contig.split('^', 1)[0]
                if genome in decoy_genomes:
                    all_found.add(genome)
                    all_bp += len(sequence)
                    if genome in related_genomes:
                        related_bp += len(sequence)
                    if decoys == 'all' or genome in related_genomes:
                        found.add(genome)
                        name = 'decoy^' + contig
                        write_record(fasta, name, sequence)
                        cluster, primary_cluster = decoy_genomes[genome]
                        writer.writerow([name, genome, cluster, len(sequence), primary_cluster])
            expected = set(decoy_genomes) if decoys == 'all' else related_genomes
            if found != expected:
                raise ValueError(f'Missing decoy genomes in catalogue: {sorted(expected - found)}')
            if decoys != 'none':
                print(f'Pangenome primary clusters: {len(pangenome_primary)}; related decoys: '
                      f'{len(related_genomes)} genomes, {related_bp} bp; all decoys: '
                      f'{len(all_found)} genomes, {all_bp} bp', file=sys.stderr)
    with open(out_map, 'w', newline='') as output:
        writer = csv.writer(output, delimiter='\t', lineterminator='\n')
        writer.writerow(['gene', 'cluster', 'family', 'class', 'length', 'n_members', 'corrected_frequency', 'n_genomes'])
        for rep in sorted(counts):
            cluster, family = genes[rep]
            writer.writerow([rep, cluster, family, families[cluster, family][0], lengths[rep], counts[rep], *families[cluster, family][1:]])
    opener = lzma.open if str(out_members).endswith('.xz') else open
    with opener(out_members, 'wt', newline='') as output:
        writer = csv.writer(output, delimiter='\t', lineterminator='\n')
        writer.writerow(['member', 'representative'])
        writer.writerows((member, members[member]) for member in sorted(members))
    distribution = Counter(genes[rep] for rep in counts)
    values = list(distribution.values())
    if values:
        print(f'Groups per family (min/median/max): {min(values)}/{statistics.median(values)}/{max(values)}', file=sys.stderr)
    else:
        print('Groups per family (min/median/max): none', file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    names = ('genes-fna', 'mmseqs-cluster', 'clusters-dir', 'batches-table', 'genome-catalogue',
             'wdb', 'clusters-table', 'cdb', 'out-fna', 'out-map', 'out-members', 'out-decoys')
    for name in names:
        parser.add_argument('--' + name, required=True)
    parser.add_argument('--decoys', choices=('all', 'related', 'none'), default='all')
    args = parser.parse_args()
    make_catalogue(*(getattr(args, name.replace('-', '_')) for name in names), decoys=args.decoys)


if __name__ == '__main__':
    main()
