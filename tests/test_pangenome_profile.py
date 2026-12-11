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
        pd.DataFrame([(*r, 600, 1, 1.0, 5) for r in rows], columns=['gene','cluster','family','class','length','n_members','corrected_frequency','n_genomes']).to_csv(self.d/'map', sep='\t', index=False)
        cov = [('g1',16,600,4), ('g2',16,600,4), ('g3',16,600,4), ('g4',32,600,8), ('g5',3.2,600,.8), ('g7',4,600,1), ('g8',16,600,4), ('decoy^x',100,100,100)]
        pd.DataFrame(cov, columns=['#rname','numreads','covbases','meandepth']).to_csv(self.d/'cov', sep='\t', index=False)

    def run_script(self, script, *args):
        return subprocess.run([sys.executable, str(SCRIPTS/script), *map(str,args)], check=True, capture_output=True, text=True)

    def profile(self, sample, *extra):
        f, s = self.d/(sample+'f.tsv.xz'), self.d/(sample+'s.tsv.xz')
        self.run_script('pg_profile_sample.py', '--coverage', self.d/'cov', '--gene-map', self.d/'map', '--sample', sample, '--out-families', f, '--out-species', s, *extra)
        return f, s

    def test_alleles_and_na_sample(self):
        rows = [('x1', 'A', 'alleles', 'core', 600, 1, 1., 5), ('x2', 'A', 'alleles', 'core', 600, 1, 1., 5), ('x3', 'A', 'alleles', 'core', 600, 1, 1., 5)]
        pd.DataFrame(rows, columns=['gene', 'cluster', 'family', 'class', 'length', 'n_members', 'corrected_frequency', 'n_genomes']).to_csv(self.d/'map', sep='\t', index=False)
        for depths in ((10, 0, 0), (5, 5, 0)):
            pd.DataFrame([(f'x{i+1}', d * 4, 600 if d else 0, d) for i, d in enumerate(depths)], columns=['#rname', 'numreads', 'covbases', 'meandepth']).to_csv(self.d/'cov', sep='\t', index=False)
            f, species = self.profile('NA')
            row = pd.read_csv(f, sep='\t').iloc[0]
            self.assertAlmostEqual(row.depth, 10 * 600 / 451)
            self.assertEqual((row.breadth, row.mean_gene_length, row.n_genes), (1, 600, 3))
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
        self.assertAlmostEqual(s.loc['A','core_depth'], 4 * 600 / 451)
        self.assertEqual(s.loc['A','read_length'], 150)
        self.assertEqual(s.loc['A','n_core_families_used'], 3)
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
        (self.d/'idx').write_text('g1\t600\t5\t0\n*\t0\t0\t9\n')
        self.run_script('pg_profile_stats.py', '--idxstats', self.d/'idx', '--gene-map', self.d/'map', '--sample', 'z', '--out', self.d/'nodecoystats')
        self.assertEqual(pd.read_csv(self.d/'nodecoystats', sep='\t').iloc[0]['mapped_reads_decoys'], 0)

    def test_length_correction_and_short_presence(self):
        lengths = (250, 400, 800, 1500, 3000)
        rows = [(f'g{length}', 'A', f'f{length}', 'core', length, 1, 1., 5) for length in lengths]
        rows.append(('lowshort', 'A', 'lowshort', 'shell', 250, 1, .2, 1))
        pd.DataFrame(rows, columns=['gene', 'cluster', 'family', 'class', 'length', 'n_members', 'corrected_frequency', 'n_genomes']).to_csv(self.d/'map', sep='\t', index=False)
        depth, read_length = 30, 150
        coverage = [(f'g{length}', depth * (length - read_length + 1) / read_length,
                     length, depth * (length - read_length + 1) / length) for length in lengths]
        coverage.append(('lowshort', 3 * 101 / 150, 250, 3 * 101 / 250))
        pd.DataFrame(coverage,
                     columns=['#rname', 'numreads', 'covbases', 'meandepth']).to_csv(self.d/'cov', sep='\t', index=False)
        f, s = self.profile('simulated')
        families = pd.read_csv(f, sep='\t').set_index('family')
        species = pd.read_csv(s, sep='\t').iloc[0]
        self.assertEqual(species.read_length, read_length)
        self.assertEqual(species.n_core_families_used, 4)
        self.assertTrue(families.loc['f250', 'short'])
        self.assertFalse(families.loc['f400', 'short'])
        for length in lengths:
            with self.subTest(length=length):
                self.assertAlmostEqual(families.loc[f'f{length}', 'copy_number'], 1, delta=.01)
        lowshort = families.loc['lowshort']
        self.assertLess(lowshort.copy_number, .35)
        self.assertTrue(lowshort.present)
        self.assertTrue(families['present'].all())
        print('Corrected copy numbers: ' + ', '.join(f'{length}: {families.loc[f"f{length}", "copy_number"]:.3f}' for length in lengths), file=sys.stderr)

    def test_strict_core_and_fallbacks(self):
        rows = [('a', 'A', 'a', 'core', .99), ('b', 'A', 'b', 'core', .8),
                ('c', 'B', 'c', 'core', .8), ('d', 'C', 'd', 'soft_core', .8)]
        pd.DataFrame([(*row[:4], 600, 1, row[4], 5) for row in rows],
                     columns=['gene', 'cluster', 'family', 'class', 'length', 'n_members', 'corrected_frequency', 'n_genomes']).to_csv(self.d/'map', sep='\t', index=False)
        pd.DataFrame([(gene, 40 if gene == 'b' else 20, 600, 10 if gene == 'b' else 5) for gene, *_ in rows],
                     columns=['#rname', 'numreads', 'covbases', 'meandepth']).to_csv(self.d/'cov', sep='\t', index=False)
        f, s = self.profile('strict')
        species = pd.read_csv(s, sep='\t').set_index('cluster')
        self.assertEqual(list(species['status']), ['core', 'core_fallback', 'soft_core_fallback'])
        self.assertEqual(list(species['n_core_families_used']), [1, 1, 1])
        self.assertEqual(species.loc['A', 'n_core_families'], 2)
        self.assertGreater(pd.read_csv(f, sep='\t').set_index('family').loc['b', 'copy_number'], 1.9)
        self.assertEqual(self.profile('relaxed', '--core-min-frequency', '.75')[1].exists(), True)
        relaxed = pd.read_csv(self.d/'relaxeds.tsv.xz', sep='\t').set_index('cluster')
        self.assertGreater(relaxed.loc['A', 'core_depth'], species.loc['A', 'core_depth'])

    def test_no_reads(self):
        pd.DataFrame(columns=['#rname', 'numreads', 'covbases', 'meandepth']).to_csv(self.d/'cov', sep='\t', index=False)
        f, s = self.profile('empty')
        species = pd.read_csv(s, sep='\t')
        self.assertTrue(species['read_length'].isna().all())
        self.assertFalse(species['detected'].any())
        self.assertFalse(pd.read_csv(f, sep='\t')['present'].any())


if __name__ == '__main__':
    unittest.main()
