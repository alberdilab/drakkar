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
    groups = {key: group for key, group in hits.groupby(['cluster', 'family'], sort=False)}
    rows = []
    for row in index.sort_values(['cluster', 'family'], kind='stable').to_dict('records'):
        group = groups.get((row['cluster'], row['family']), hits.iloc[0:0])
        ordered = ranked(group)
        result = {key: row[key] for key in ['cluster', 'family', 'class', 'n_genomes', 'gene']}
        result.update(annotated=not group.empty, n_hits=len(group), ko='', ko_name='', pfam='', pfam_names='', cazy='', best_source='')
        result['best_source'] = next((source for source in ('kegg', 'pfam', 'cazy') if source in sources and (group['source'] == source).any()), '')
        for source in ('kegg', 'pfam', 'cazy'):
            selected = ordered[(ordered['source'] == source) & ordered['annotation_id'].ne('')].drop_duplicates('annotation_id') if source in sources else ordered.iloc[0:0]
            if selected.empty:
                continue
            if source == 'kegg':
                result['ko'], result['ko_name'] = selected.iloc[0][['annotation_id', 'annotation']]
            elif source == 'pfam':
                result['pfam'] = ';'.join(selected['annotation_id'])
                result['pfam_names'] = ';'.join(selected['annotation'])
            else:
                result['cazy'] = ';'.join(selected['annotation_id'])
        rows.append(result)
    write_table(pd.DataFrame(rows, columns=FAMILY_COLUMNS), out_functions)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('annotations', 'index', 'clusters-dir', 'out-family-annotations', 'out-family-functions'):
        parser.add_argument('--' + name, required=True)
    parser.add_argument('--sources', default='kegg,pfam,cazy')
    args = parser.parse_args()
    split_annotations(read_table(args.annotations), read_table(args.index), args.clusters_dir, args.out_family_annotations, args.out_family_functions, set(args.sources.split(',')))


if __name__ == '__main__':
    main()
