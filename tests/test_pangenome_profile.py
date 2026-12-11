import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path

import pandas as pd

SCRIPTS = Path(__file__).resolve().parents[1] / 'drakkar/workflow/scripts'


class ProfileTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.d = Path(self.tmp.name)
        rows = [('g1','A','a','core'), ('g2','A','b','core'), ('g3','A','c','core'), ('g4','A','double','shell'), ('g5','A','low','shell'), ('g6','A','missing','shell'), ('g7','B','b1','core'), ('g8','C','c1','soft_core'), ('g9','D','d1','cloud')]
        pd.DataFrame([(*r, 100, 1) for r in rows], columns=['gene','cluster','family','class','length','n_members']).to_csv(self.d/'map', sep='\t', index=False)
        cov = [('g1',4,100,4), ('g2',4,100,4), ('g3',4,100,4), ('g4',8,100,8), ('g5',1,100,.8), ('g7',1,100,1), ('g8',4,100,4), ('decoy^x',100,100,100)]
        pd.DataFrame(cov, columns=['#rname','numreads','covbases','meandepth']).to_csv(self.d/'cov', sep='\t', index=False)

    def run_script(self, script, *args):
        return subprocess.run([sys.executable, str(SCRIPTS/script), *map(str,args)], check=True, capture_output=True, text=True)

    def profile(self, sample, *extra):
        f, s = self.d/(sample+'f.tsv.xz'), self.d/(sample+'s.tsv.xz')
        self.run_script('pg_profile_sample.py', '--coverage', self.d/'cov', '--gene-map', self.d/'map', '--sample', sample, '--out-families', f, '--out-species', s, *extra)
        return f, s

    def test_alleles_and_na_sample(self):
        rows = [('x1', 'A', 'alleles', 'core', 100, 1), ('x2', 'A', 'alleles', 'core', 100, 1), ('x3', 'A', 'alleles', 'core', 100, 1)]
        pd.DataFrame(rows, columns=['gene', 'cluster', 'family', 'class', 'length', 'n_members']).to_csv(self.d/'map', sep='\t', index=False)
        for depths in ((10, 0, 0), (5, 5, 0)):
            pd.DataFrame([(f'x{i+1}', d, 100 if d else 0, d) for i, d in enumerate(depths)], columns=['#rname', 'numreads', 'covbases', 'meandepth']).to_csv(self.d/'cov', sep='\t', index=False)
            f, species = self.profile('NA')
            row = pd.read_csv(f, sep='\t').iloc[0]
            self.assertEqual((row.depth, row.breadth, row.mean_gene_length, row.n_genes), (10, 1, 100, 3))
        self.run_script('pg_profile_merge.py', '--families', f, '--species', species, '--out-species', self.d/'all', '--out-clusters-dir', self.d/'out')
        self.assertIn('NA', pd.read_csv(self.d/'out/A/profile_presence.tsv.xz', sep='\t').columns)
        self.assertEqual(pd.read_csv(self.d/'all', sep='\t', keep_default_na=False)['sample'].iloc[0], 'NA')

    def test_not_detected_matrix(self):
        detected = self.profile('yes')
        absent = self.profile('no', '--min-core-depth', '100')
        self.run_script('pg_profile_merge.py', '--families', detected[0], absent[0], '--species', detected[1], absent[1], '--out-species', self.d/'all', '--out-clusters-dir', self.d/'out')
        for name in ('copy_number', 'presence'):
            matrix = pd.read_csv(self.d/f'out/A/profile_{name}.tsv.xz', sep='\t', index_col=0)
            self.assertTrue(pd.isna(matrix.loc['missing', 'no']))
            self.assertEqual(matrix.loc['missing', 'yes'], 0)
        self.assertEqual(pd.read_csv(self.d/'out/A/profile_breadth.tsv.xz', sep='\t', index_col=0).loc['a', 'no'], 1)

    def test_merge_speed(self):
        families, species = [], []
        for i in range(60):
            f, sp = self.d/f'f{i}.tsv.xz', self.d/f's{i}.tsv'
            pd.DataFrame([(str(i), f'C{j//100}', f'F{j}', 1, True, 1) for j in range(2000)], columns=['sample', 'cluster', 'family', 'copy_number', 'present', 'breadth']).to_csv(f, sep='\t', index=False)
            pd.DataFrame([(str(i), f'C{j}', True) for j in range(20)], columns=['sample', 'cluster', 'detected']).to_csv(sp, sep='\t', index=False)
            families.append(f); species.append(sp)
        start = time.monotonic()
        self.run_script('pg_profile_merge.py', '--families', *families, '--species', *species, '--out-species', self.d/'all', '--out-clusters-dir', self.d/'out')
        print(f'Merge speed: {time.monotonic() - start:.2f} seconds', file=sys.stderr)

    def test_profile_merge_stats(self):
        paths = [self.profile(s) for s in ['z', 'a', 'm']]
        f = pd.read_csv(paths[0][0], sep='\t').set_index('family')
        s = pd.read_csv(paths[0][1], sep='\t').set_index('cluster')
        self.assertEqual(f.loc['double','copy_number'], 2)
        self.assertFalse(f.loc['low','present'])
        self.assertEqual(f.loc['missing','depth'], 0)
        self.assertTrue(s.loc['A','detected'])
        self.assertFalse(s.loc['B','detected'])
        self.assertEqual(s.loc['C','status'], 'soft_core_fallback')
        self.assertEqual(s.loc['D','status'], 'unassessable')
        self.assertTrue(pd.isna(f.loc['d1','copy_number']))
        self.assertEqual(s.loc['A','core_depth'], 4)
        altered = self.profile('override', '--min-core-depth', '1', '--min-copy-number', '.1')
        self.assertTrue(pd.read_csv(altered[1], sep='\t').set_index('cluster').loc['B','detected'])
        self.run_script('pg_profile_merge.py', '--families', *(p[0] for p in paths), '--species', *(p[1] for p in paths), '--out-species', self.d/'all.tsv.xz', '--out-clusters-dir', self.d/'clusters')
        mat = pd.read_csv(self.d/'clusters/A/profile_copy_number.tsv.xz', sep='\t', index_col=0)
        self.assertEqual(mat.shape, (6,3))
        self.assertEqual(list(mat.columns), ['a','m','z'])
        self.assertEqual(mat.loc['double','z'], 2)
        self.assertFalse((self.d/'clusters/B').exists())
        # Remove a family in one sample: copy and breadth stay missing, presence is zero.
        partial = pd.read_csv(paths[0][0], sep='\t')
        partial = partial[partial['family'].ne('double')]
        partial.to_csv(paths[0][0], sep='\t', index=False)
        self.run_script('pg_profile_merge.py', '--families', *(p[0] for p in paths), '--species', *(p[1] for p in paths), '--out-species', self.d/'partial.tsv', '--out-clusters-dir', self.d/'partial')
        base = self.d/'partial/A'
        self.assertTrue(pd.isna(pd.read_csv(base/'profile_copy_number.tsv.xz', sep='\t', index_col=0).loc['double','z']))
        self.assertTrue(pd.isna(pd.read_csv(base/'profile_breadth.tsv.xz', sep='\t', index_col=0).loc['double','z']))
        self.assertEqual(pd.read_csv(base/'profile_presence.tsv.xz', sep='\t', index_col=0).loc['double','z'], 0)
        paths[0] = self.profile('z')
        self.run_script('pg_profile_merge.py', '--families', *(p[0] for p in paths), '--species', *(p[1] for p in paths), '--out-species', self.d/'all2.tsv.xz', '--out-clusters-dir', self.d/'clusters2')
        pd.testing.assert_frame_equal(pd.read_csv(self.d/'all.tsv.xz', sep='\t'), pd.read_csv(self.d/'all2.tsv.xz', sep='\t'))
        (self.d/'idx').write_text('g1\t100\t5\t0\ndecoy^x\t100\t3\t0\nother\t100\t2\t0\n*\t0\t0\t9\n')
        (self.d/'total').write_text('20\n')
        (self.d/'mapq').write_text('10\n7\n')
        self.run_script('pg_profile_stats.py', '--idxstats', self.d/'idx', '--gene-map', self.d/'map', '--sample', 'z', '--total-reads', self.d/'total', '--mapq-counts', self.d/'mapq', '--out', self.d/'stats')
        stats = pd.read_csv(self.d/'stats', sep='\t').iloc[0]
        self.assertEqual((stats.total_reads, stats.mapped_reads_catalogue, stats.mapped_reads_pangenome_genes, stats.mapped_reads_decoys, stats.fraction_pangenome_of_mapped), (20, 10, 5, 3, .5))
        self.assertEqual(stats.mapped_reads_mapq2plus, 7)
        self.assertAlmostEqual(stats.fraction_multimapped, .3)
        self.run_script('pg_profile_stats.py', '--merge', self.d/'stats', '--out', self.d/'mergedstats.xz')
        self.assertEqual(pd.read_csv(self.d/'mergedstats.xz', sep='\t').iloc[0]['sample'], 'z')


if __name__ == '__main__':
    unittest.main()
