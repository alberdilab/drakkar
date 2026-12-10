"""Combine per-cluster pangenome tables, streaming one cluster at a time."""
import argparse
import lzma
import os
from pathlib import Path
import re
import pandas as pd


def validate_bin_names(names):
    invalid = sorted(name for name in names if not re.fullmatch(r"[A-Za-z0-9._-]+", name))
    if invalid:
        raise ValueError(f"Invalid bin names: {invalid!r}; allowed pattern: [A-Za-z0-9._-]+; rename the input files")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--clusters', required=True)
    p.add_argument('--input', required=True)
    p.add_argument('--output', required=True)
    p.add_argument('--metadata')
    p.add_argument('--min-genomes', type=int, default=5)
    a = p.parse_args()
    clusters = pd.read_csv(a.clusters, sep='\t', dtype={'cluster': str})
    metadata = {}
    if a.metadata:
        table = pd.read_csv(a.metadata, sep=None, engine='python')
        metadata = {re.sub(r'\.(fa|fna|fasta)$', '', str(g), flags=re.I): c for g, c in zip(table.genome, table.completeness)}
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=True)
    defaults = {
        'families': ['cluster', 'family', 'n_genomes', 'observed_frequency', 'expected_frequency_if_universal', 'corrected_frequency', 'core_pvalue', 'softcore_pvalue', 'class', 'low_confidence', 'representative', 'n_genes', 'mean_copy_number', 'max_copy_number', 'n_paralog_genomes'],
        'genes': ['cluster', 'gene', 'genome', 'family'],
        'summary': ['cluster', 'n_genomes', 'n_families', 'n_core', 'n_soft_core', 'n_shell', 'n_cloud', 'n_unclassified', 'mean_completeness', 'status']}
    for name in ('families', 'summary', 'genes'):
        target = out / (name + ('.tsv' if name == 'summary' else '.tsv.xz'))
        temp = out / (target.name + '.tmp')
        opener = open if name == 'summary' else lambda path, mode: lzma.open(path, mode, preset=3)
        with opener(temp, 'wt') as stream:
            header = True
            for row in clusters.itertuples(index=False):
                if int(row.n_genomes) < a.min_genomes:
                    if name != 'summary': continue
                    values = [metadata[g] for g in row.genomes.split(',') if g in metadata]
                    frame = pd.DataFrame([dict(cluster=row.cluster, n_genomes=row.n_genomes, n_families=0, n_core=0, n_soft_core=0, n_shell=0, n_cloud=0, n_unclassified=0, mean_completeness=sum(values)/len(values) if values else None, status='below_min_genomes')])
                else:
                    frame = pd.read_csv(Path(a.input) / row.cluster / (name + '.tsv'), sep='\t')
                    if 'cluster' not in frame: frame.insert(0, 'cluster', row.cluster)
                frame.to_csv(stream, sep='\t', index=False, header=header)
                header = False
            if header: pd.DataFrame(columns=defaults[name]).to_csv(stream, sep='\t', index=False)
        os.replace(temp, target)


if __name__ == '__main__':
    main()
