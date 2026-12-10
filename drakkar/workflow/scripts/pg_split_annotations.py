#!/usr/bin/env python3
"""Split representative-gene hits and summarize functions by family."""
import argparse
import re
import sys
from pathlib import Path

import pandas as pd

FAMILY_COLUMNS = ['cluster', 'family', 'class', 'n_genomes', 'gene', 'annotated', 'n_hits', 'ko', 'ko_name', 'pfam', 'pfam_names', 'cazy', 'best_source']


def read_table(path):
    return pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False)


def write_table(frame, path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep='\t', index=False, compression='infer')


def ranked(frame):
    frame = frame.copy()
    frame['_primary'] = frame.get('is_primary', pd.Series('', index=frame.index)).astype(str).str.lower().isin(('true', '1'))
    frame['_rank'] = pd.to_numeric(frame.get('hit_rank', pd.Series('', index=frame.index)), errors='coerce')
    frame['_score'] = pd.to_numeric(frame.get('rank_score', pd.Series('', index=frame.index)), errors='coerce')
    frame['_bitscore'] = pd.to_numeric(frame['bitscore'], errors='coerce')
    return frame.sort_values(['_primary', '_rank', '_score', '_bitscore', 'annotation_id', 'source', 'annotation'], ascending=[False, True, False, False, True, True, True], na_position='last', kind='stable')


def summarize_families(hits, index, sources):
    summaries = {}
    allowed_sources = set(sources) & {'kegg', 'pfam', 'cazy'}
    columns = ['cluster', 'family', 'source', 'annotation_id', 'annotation']
    for cluster, family, source, ident, annotation in ranked(hits)[columns].itertuples(index=False, name=None):
        key = (cluster, family)
        summary = summaries.get(key)
        if summary is None:
            summary = dict(n_hits=0, sources=set(), ko='', ko_name='', pfam=[], pfam_names=[], cazy=[], pfam_seen=set(), cazy_seen=set())
            summaries[key] = summary
        summary['n_hits'] += 1
        if source not in allowed_sources:
            continue
        summary['sources'].add(source)
        if ident == '':
            continue
        if source == 'kegg':
            if not summary['ko']:
                summary['ko'], summary['ko_name'] = ident, annotation
        elif source == 'pfam':
            if ident not in summary['pfam_seen']:
                summary['pfam_seen'].add(ident)
                summary['pfam'].append(ident)
                summary['pfam_names'].append(annotation)
        elif ident not in summary['cazy_seen']:
            summary['cazy_seen'].add(ident)
            summary['cazy'].append(ident)
    rows = []
    for row in index.sort_values(['cluster', 'family'], kind='stable').to_dict('records'):
        summary = summaries.get((row['cluster'], row['family']))
        result = {key: row[key] for key in ['cluster', 'family', 'class', 'n_genomes', 'gene']}
        result.update(annotated=summary is not None, n_hits=summary['n_hits'] if summary else 0,
                      ko=summary['ko'] if summary else '', ko_name=summary['ko_name'] if summary else '',
                      pfam=';'.join(summary['pfam']) if summary else '',
                      pfam_names=';'.join(summary['pfam_names']) if summary else '',
                      cazy=';'.join(summary['cazy']) if summary else '',
                      best_source=next((source for source in ('kegg', 'pfam', 'cazy') if source in summary['sources']), '') if summary else '')
        rows.append(result)
    return pd.DataFrame(rows, columns=FAMILY_COLUMNS)


def split_annotations(annotations, index, clusters_dir, out_annotations, out_functions, sources=('kegg', 'pfam', 'cazy')):
    if index['gene'].duplicated().any() or index.duplicated(['cluster', 'family']).any():
        raise ValueError('Index must contain one unique gene and family per row')
    clusters = set(index['cluster'])
    for cluster in clusters:
        if not re.fullmatch(r'[A-Za-z0-9._-]+', cluster) or cluster.startswith('.'):
            raise ValueError(f'Invalid cluster name: {cluster}')
    unknown = annotations.loc[~annotations['gene'].isin(index['gene']), 'gene'].unique()
    if len(unknown):
        print(f'Warning: dropping hits for {len(unknown)} genes absent from index: {", ".join(sorted(unknown)[:10])}', file=sys.stderr)
    # Empty-source rows represent genes without functional hits.
    gene_calls = (annotations['source'].eq('prodigal') & annotations['annotation_type'].eq('gene_call')) if 'annotation_type' in annotations else pd.Series(False, index=annotations.index)
    hits = annotations[annotations['gene'].isin(index['gene']) & annotations['source'].ne('') & ~gene_calls].copy()
    hits = hits.merge(index[['gene', 'cluster', 'family', 'class']], on='gene', how='inner', validate='many_to_one')
    columns = ['cluster', 'family', 'class'] + list(annotations.columns)
    hits = hits[columns].sort_values(['cluster', 'family', 'gene', 'source', 'annotation_id', 'annotation'], kind='stable').reset_index(drop=True)
    for path in Path(clusters_dir).glob('*/annotations.tsv'):
        name = path.parent.name
        if name not in clusters and re.fullmatch(r'[A-Za-z0-9._-]+', name) and not name.startswith('.') and not path.parent.is_symlink():
            path.unlink()
    for cluster in sorted(clusters):
        write_table(hits[hits['cluster'] == cluster], Path(clusters_dir) / cluster / 'annotations.tsv')
    write_table(hits, out_annotations)
    write_table(summarize_families(hits, index, sources), out_functions)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('annotations', 'index', 'clusters-dir', 'out-family-annotations', 'out-family-functions'):
        parser.add_argument('--' + name, required=True)
    parser.add_argument('--sources', default='kegg,pfam,cazy')
    args = parser.parse_args()
    split_annotations(read_table(args.annotations), read_table(args.index), args.clusters_dir, args.out_family_annotations, args.out_family_functions, set(args.sources.split(',')))


if __name__ == '__main__':
    main()
