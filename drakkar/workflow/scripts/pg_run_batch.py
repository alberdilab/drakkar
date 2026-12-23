"""Build and classify pangenomes for one batch of dRep clusters."""
import argparse
from datetime import datetime
import time
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import pandas as pd


def progress(message):
    print(f"[{datetime.now():%Y-%m-%d %H:%M:%S}] {message}", flush=True)


def scratch_root():
    """Node-local scratch (same order as local_scratch.sh); never $TMPDIR, which may be NFS."""
    for d in (os.environ.get('DRAKKAR_SCRATCH'), os.environ.get('SLURM_TMPDIR'), '/tmp', '/dev/shm'):
        if d and os.path.isdir(d) and os.access(d, os.W_OK):
            return d
    raise RuntimeError('no writable local scratch directory')


def main():
    batch_start = time.monotonic()
    p = argparse.ArgumentParser(description=__doc__)
    for key in ('clusters', 'batches', 'batch', 'prodigal', 'output', 'done'):
        p.add_argument('--' + key, required=True)
    p.add_argument('--metadata')
    p.add_argument('--memory-mb', type=int, default=4096)
    p.add_argument('--genome-contamination-threshold', type=float, default=5.0)
    p.add_argument('--mmseqs', default='mmseqs')
    p.add_argument('--min-homology', type=float, default=0.3)
    for key, default, kind in [('threads', 8, int), ('identity', .8, float), ('coverage', .8, float), ('cov-mode', 0, int), ('sensitivity', 7.5, float), ('core', .95, float), ('softcore', .9, float), ('shell', .15, float), ('core-alpha', .05, float), ('min-genomes', 5, int)]:
        p.add_argument('--' + key, default=default, type=kind)
    for key in ('merge-fragments', 'split-paralogs', 'flag-contamination'):
        p.add_argument('--' + key, action='store_true')
    a = p.parse_args()
    scripts = Path(__file__).resolve().parent
    clusters = pd.read_csv(a.clusters, sep='\t', dtype=str).set_index('cluster')
    batches = pd.read_csv(a.batches, sep='\t', dtype=str).set_index('batch')
    names = batches.loc[a.batch, 'clusters'].split(',')
    done = Path(a.done)
    done.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='pg_', dir=scratch_root()) as tmp:
        tmp = Path(tmp)
        for cluster in names:
            dest = Path(a.output) / cluster
            dest.mkdir(parents=True, exist_ok=True)
            log = dest / 'refinement.log'
            log.write_text('cluster ' + cluster + '\n')
            work = tmp / cluster
            try:
                def start(stage):
                    progress(f'{cluster} {stage} start')
                    return time.monotonic()
                def finish(stage, started):
                    progress(f'{cluster} {stage} done in {time.monotonic() - started:.2f}s')
                started = start('protein concatenation')
                genomes = clusters.loc[cluster, 'genomes'].split(',')
                work = tmp / cluster
                work.mkdir()
                faa = [Path(a.prodigal) / (g + '.faa') for g in genomes]
                combined = work / 'proteins.faa'
                with combined.open('wb') as out:
                    for path in faa:
                        with path.open('rb') as src:
                            shutil.copyfileobj(src, out)
                finish('protein concatenation', started)
                (work / 'genomes.txt').write_text('\n'.join(genomes) + '\n')
                metadata = a.metadata
                if not metadata:
                    warning = 'Warning: metadata unavailable; assuming completeness 100 and contamination 0 for all genomes'
                    print(warning, file=sys.stderr)
                    metadata = work / 'metadata.tsv'
                    pd.DataFrame({'genome': genomes, 'completeness': 100, 'contamination': 0}).to_csv(metadata, sep='\t', index=False)
                with log.open('w') as stream:
                    stream.write('cluster ' + cluster + '\n')
                    if not a.metadata: stream.write(warning + '\n')
                    def run(cmd):
                        stream.flush()
                        result = subprocess.run([str(x) for x in cmd], stdout=stream, stderr=subprocess.PIPE, text=True)
                        stream.write(result.stderr)
                        stream.flush()
                        if result.returncode:
                            raise subprocess.CalledProcessError(result.returncode, cmd, stderr=result.stderr)
                    def script(name, *args):
                        run([sys.executable, scripts / ('pg_' + name + '.py'), *args])
                    started = start('mmseqs')
                    run([a.mmseqs, 'easy-cluster', combined, work / 'mmseqs', work / 'mmseqs_tmp', '--remove-tmp-files', 1, '--min-seq-id', a.identity, '-c', a.coverage, '--cov-mode', a.cov_mode, '-s', a.sensitivity, '--threads', a.threads, '--split-memory-limit', str(int(a.memory_mb * 0.7)) + 'M'])
                    finish('mmseqs', started)
                    common = ['--cluster', cluster, '--genomes', work / 'genomes.txt', '--out-families', work / 'raw.tsv', '--out-matrix', work / 'matrix.tsv', '--out-genes', work / 'genes.tsv']
                    started = start('build families')
                    script('build_families', '--mmseqs-tsv', work / 'mmseqs_cluster.tsv', *common)
                    finish('build families', started)
                    if a.merge_fragments or a.split_paralogs or a.flag_contamination:
                        started = start('graph coords')
                        script('graph', 'coords', '--faa', *faa, '--out', work / 'coords.tsv')
                        finish('graph coords', started)
                    for enabled, step in [(a.merge_fragments, 'merge_fragments'), (a.split_paralogs, 'split_paralogs')]:
                        if enabled:
                            stage_name = step.replace('_', ' ')
                            started = start(stage_name)
                            extra = ['--proteins', *faa, '--min-homology', a.min_homology, '--out-rejected', work / 'merge_rejected.tsv'] if step == 'merge_fragments' else []
                            script(step, '--genes', work / 'genes.tsv', '--coords', work / 'coords.tsv', '--out-genes', work / 'next.tsv', '--out-log', work / (step + '.tsv'), *extra)
                            with (work / (step + '.tsv')).open() as details:
                                stream.write('\n' + step + '\n' + details.read())
                            os.replace(work / 'next.tsv', work / 'genes.tsv')
                            finish(stage_name, started)
                    if a.merge_fragments or a.split_paralogs:
                        started = start('rebuild')
                        shutil.copyfile(work / 'raw.tsv', work / 'previous.tsv')
                        script('build_families', '--from-genes', work / 'genes.tsv', '--prev-families', work / 'previous.tsv', '--coords', work / 'coords.tsv', *common[:-1], work / 'rebuilt_genes.tsv')
                        os.replace(work / 'rebuilt_genes.tsv', work / 'genes.tsv')
                        finish('rebuild', started)
                    flags = []
                    if a.flag_contamination:
                        started = start('flag contamination')
                        script('flag_contamination', '--genes', work / 'genes.tsv', '--coords', work / 'coords.tsv', '--genome-contamination', metadata, '--genome-contamination-threshold', a.genome_contamination_threshold, '--out-flags', work / 'flags.tsv', '--out-contigs', work / 'contigs.tsv')
                        flags = ['--contamination', work / 'flags.tsv']
                        finish('flag contamination', started)
                    started = start('classify')
                    script('classify', '--matrix', work / 'matrix.tsv', '--completeness', metadata, '--cluster', cluster, '--out-families', work / 'families.tsv', '--out-summary', work / 'summary.tsv', '--core', a.core, '--softcore', a.softcore, '--shell', a.shell, '--core-alpha', a.core_alpha, '--min-genomes', a.min_genomes, *flags)
                    classified = pd.read_csv(work / 'families.tsv', sep='\t')
                    raw = pd.read_csv(work / 'raw.tsv', sep='\t').drop(columns=['n_genomes'], errors='ignore')
                    classified.merge(raw, on='family', validate='one_to_one').to_csv(work / 'families.tsv', sep='\t', index=False)
                    finish('classify', started)
                started = start('copy outputs')
                for name in ('families.tsv', 'matrix.tsv', 'genes.tsv', 'summary.tsv'):
                    if not (work / name).is_file() or (work / name).stat().st_size == 0:
                        raise ValueError(f'Missing or empty output: {work / name}')
                    stage = dest / (name + '.tmp')
                    shutil.copyfile(work / name, stage)
                    os.replace(stage, dest / name)
                for name in ('merge_fragments.tsv', 'merge_rejected.tsv', 'split_paralogs.tsv', 'contigs.tsv', 'flags.tsv'):
                    if (work / name).exists(): shutil.copyfile(work / name, dest / name)
                finish('copy outputs', started)
                def rows(name):
                    path = work / name
                    return len(pd.read_csv(path, sep='\t')) if path.exists() else 0
                flagged = int(pd.read_csv(work / 'flags.tsv', sep='\t')['flag'].sum()) if (work / 'flags.tsv').exists() else 0
                classes = classified['class'].value_counts()
                counts = ' '.join(f'{name}={classes.get(name, 0)}' for name in ('core', 'soft_core', 'shell', 'cloud', 'unclassified'))
                progress(f'{cluster} summary genomes={len(genomes)} genes={rows("genes.tsv")} families={len(classified)} merges={rows("merge_fragments.tsv")} rejected_merges={rows("merge_rejected.tsv")} splits={rows("split_paralogs.tsv")} flagged_families={flagged} {counts}')
                shutil.rmtree(work)
            except Exception as exc:
                if isinstance(exc, subprocess.CalledProcessError) and exc.stderr:
                    print(exc.stderr, file=sys.stderr)
                for name in ('merge_fragments.tsv', 'merge_rejected.tsv', 'split_paralogs.tsv', 'contigs.tsv', 'flags.tsv'):
                    if (work / name).exists(): shutil.copyfile(work / name, dest / name)
                print(''.join(log.read_text().splitlines(keepends=True)[-100:]), file=sys.stderr)
                raise RuntimeError(f'Cluster {cluster} failed: {exc}') from exc
    marker = done.with_suffix('.tmp')
    marker.write_text('done\n')
    os.replace(marker, done)
    progress(f"batch done in {time.monotonic() - batch_start:.2f}s")


if __name__ == '__main__':
    main()
