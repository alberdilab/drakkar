import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPTS = Path(__file__).resolve().parents[1] / 'drakkar/workflow/scripts'


class BatchTest(unittest.TestCase):
    def test_batch_and_aggregate(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            (root / 'clusters.tsv').write_text('cluster\tn_genomes\tgenomes\nC1\t1\tg1\n')
            (root / 'batches.tsv').write_text('batch\tclusters\nB000001\tC1\n')
            (root / 'metadata.csv').write_text('genome,completeness,contamination\ng1.fa,95,1\n')
            (root / 'g1.faa').write_text('>g1^contig_1 # 1 # 90 # 1 # ID=1_1;partial=00\nMKK\n')
            stub = root / 'mmseqs'
            stub.write_text('#!/bin/sh\nprintf "g1^contig_1\\tg1^contig_1\\n" > "${3}_cluster.tsv"\n')
            stub.chmod(0o755)
            result = subprocess.run([sys.executable, str(SCRIPTS / 'pg_run_batch.py'), '--clusters', str(root/'clusters.tsv'), '--batches', str(root/'batches.tsv'), '--batch', 'B000001', '--prodigal', d, '--metadata', str(root/'metadata.csv'), '--output', str(root/'out'), '--done', str(root/'batch.done'), '--mmseqs', str(stub), '--merge-fragments', '--split-paralogs', '--flag-contamination'], check=True, text=True, capture_output=True)
            stages = ('protein concatenation', 'mmseqs', 'build families', 'graph coords',
                      'merge fragments', 'split paralogs', 'rebuild', 'flag contamination',
                      'classify', 'copy outputs')
            lines = result.stdout.splitlines()
            self.assertEqual(len(lines), 2 * len(stages) + 2)
            for i, stage in enumerate(stages):
                self.assertRegex(lines[2*i], rf'^\[\d{{4}}-\d\d-\d\d \d\d:\d\d:\d\d\] C1 {stage} start$')
                self.assertRegex(lines[2*i+1], rf'C1 {stage} done in [0-9.]+s$')
            self.assertIn('C1 summary genomes=1 genes=1 families=1 merges=0 rejected_merges=0 splits=0 flagged_families=0', lines[-2])
            self.assertIn('unclassified=1', lines[-2])
            self.assertRegex(lines[-1], r'batch done in [0-9.]+s$')
            self.assertTrue((root/'out/C1/merge_rejected.tsv').is_file())
            for name in ('families.tsv', 'matrix.tsv', 'genes.tsv', 'summary.tsv', 'refinement.log'):
                self.assertTrue((root/'out/C1'/name).is_file())
            with (root/'out/C1/families.tsv').open() as f:
                self.assertEqual(next(csv.DictReader(f, delimiter='\t'))['class'], 'unclassified')
            subprocess.run([sys.executable, str(SCRIPTS/'pg_aggregate.py'), '--clusters', str(root/'clusters.tsv'), '--input', str(root/'out'), '--output', str(root/'final')], check=True)
            for name in ('families.tsv.xz', 'summary.tsv', 'genes.tsv.xz'):
                path = root/'final'/name
                self.assertTrue(path.is_file())
                import lzma
                data = lzma.open(path, 'rb').read() if name.endswith('.xz') else path.read_bytes()
                self.assertNotIn(b'\r', data)

    def test_batch_passes_proteins_to_merge(self):
        import pandas as pd
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            (root/'clusters.tsv').write_text('cluster\tn_genomes\tgenomes\nC1\t3\tg1,g2,g3\n')
            (root/'batches.tsv').write_text('batch\tclusters\nB1\tC1\n')
            for i in range(1, 4):
                sequence = 'AAAAAA' if i < 3 else 'CCCCCC'
                (root/f'g{i}.faa').write_text(''.join(
                    f'>g{i}^c_{j} # {j*100} # {j*100+80} # 1 # ID={j};partial=00\n{seq}\n'
                    for j, seq in enumerate(['MMMMMM', sequence, 'NNNNNN'], 1)))
            stub = root/'mmseqs'
            rows = ''.join(f'g1^c_{j}\tg{i}^c_{j}\n' for i in range(1, 4) for j in (1, 3))
            rows += 'g1^c_2\tg1^c_2\ng1^c_2\tg2^c_2\ng3^c_2\tg3^c_2\n'
            stub.write_text('#!/bin/sh\ncat > "${3}_cluster.tsv" <<\'EOF\'\n' + rows + 'EOF\n')
            stub.chmod(0o755)
            subprocess.run([sys.executable, str(SCRIPTS/'pg_run_batch.py'), '--clusters', str(root/'clusters.tsv'),
                            '--batches', str(root/'batches.tsv'), '--batch', 'B1', '--prodigal', d,
                            '--output', str(root/'out'), '--done', str(root/'done'), '--mmseqs', str(stub),
                            '--merge-fragments'], check=True, capture_output=True)
            rejected = pd.read_csv(root/'out/C1/merge_rejected.tsv', sep='\t')
            self.assertEqual(rejected.rule.tolist(), ['exclusive'])
            self.assertEqual(rejected.homology.tolist(), [0.0])


if __name__ == '__main__':
    unittest.main()


class BatchGapTest(unittest.TestCase):
    def run_batch(self, root, stub_text, extra=(), faa=None):
        (root / 'clusters.tsv').write_text('cluster\tn_genomes\tgenomes\nC1\t1\tg1\n')
        (root / 'batches.tsv').write_text('batch\tclusters\nB000001\tC1\n')
        (root / 'g1.faa').write_text(faa or '>g1^contig_1 # 1 # 90 # 1 # ID=1_1;partial=00\nMKK\n')
        stub = root / 'mmseqs'
        stub.write_text('#!/bin/sh\n' + stub_text)
        stub.chmod(0o755)
        return subprocess.run([sys.executable, str(SCRIPTS/'pg_run_batch.py'), '--clusters', str(root/'clusters.tsv'), '--batches', str(root/'batches.tsv'), '--batch', 'B000001', '--prodigal', str(root), '--output', str(root/'out'), '--done', str(root/'done'), '--mmseqs', str(stub), *extra], text=True, capture_output=True)

    def test_no_metadata(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            result = self.run_batch(root, 'printf "g1^contig_1\\tg1^contig_1\\n" > "${3}_cluster.tsv"\n')
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn('assuming completeness 100', result.stderr)
            self.assertIn('assuming completeness 100', (root/'out/C1/refinement.log').read_text())
            self.assertTrue((root/'out/C1/families.tsv').exists())

    def test_refinement_failure(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            result = self.run_batch(root, 'printf "g1^contig_1\\tg1^contig_1\\n" > "${3}_cluster.tsv"\n',
                                    extra=('--merge-fragments',), faa='>g1^contig_1\nMKK\n')
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('Cluster C1 failed', result.stderr)
            self.assertIn((root/'out/C1/refinement.log').read_text().strip(), result.stderr)

    def test_failures_include_cluster_and_log(self):
        for stub in ('echo mmseqs_failure >&2\nexit 1\n', 'echo malformed > "${3}_cluster.tsv"\n'):
            with self.subTest(stub=stub), tempfile.TemporaryDirectory() as d:
                root = Path(d)
                result = self.run_batch(root, stub)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn('Cluster C1 failed', result.stderr)
                log = (root/'out/C1/refinement.log').read_text()
                self.assertIn(log.strip(), result.stderr)
                if 'mmseqs_failure' in stub:
                    self.assertIn('mmseqs_failure', result.stderr)


class AggregateGapTest(unittest.TestCase):
    def test_empty_and_mixed_clusters(self):
        import pandas as pd
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            clusters = root/'clusters.tsv'
            (root/'batches.tsv').write_text('batch\tclusters\n')
            clusters.write_text('cluster\tn_genomes\tgenomes\nC1\t1\tg1\nC2\t2\tg2,g3\n')
            def aggregate():
                subprocess.run([sys.executable, str(SCRIPTS/'pg_aggregate.py'), '--clusters', str(clusters), '--input', str(root/'input'), '--output', str(root/'final'), '--min-genomes', '2'], check=True)
            clusters.write_text('cluster\tn_genomes\tgenomes\nC1\t1\tg1\nC2\t1\tg2\n')
            aggregate()
            for name in ('families', 'genes'):
                self.assertTrue(pd.read_csv(root/f'final/{name}.tsv.xz', sep='\t').empty)
            summary = pd.read_csv(root/'final/summary.tsv', sep='\t')
            self.assertEqual(summary.status.tolist(), ['below_min_genomes', 'below_min_genomes'])
            clusters.write_text('cluster\tn_genomes\tgenomes\nC1\t1\tg1\nC2\t2\tg2,g3\n')
            classified = root/'input/C2'
            classified.mkdir(parents=True)
            (classified/'families.tsv').write_text('family\tclass\nf1\tcore\n')
            (classified/'genes.tsv').write_text('gene\tgenome\tfamily\ng2^1\tg2\tf1\n')
            (classified/'summary.tsv').write_text('cluster\tn_genomes\tn_families\tn_core\tn_soft_core\tn_shell\tn_cloud\tn_unclassified\tmean_completeness\tstatus\nC2\t2\t1\t1\t0\t0\t0\t0\t100\tok\n')
            aggregate()
            summary = pd.read_csv(root/'final/summary.tsv', sep='\t')
            self.assertEqual(summary.status.tolist(), ['below_min_genomes', 'ok'])
            self.assertEqual(pd.read_csv(root/'final/families.tsv.xz', sep='\t').family.tolist(), ['f1'])
