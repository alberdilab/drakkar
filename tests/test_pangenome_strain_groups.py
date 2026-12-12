import importlib.util
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path

import numpy as np
import pandas as pd


SCRIPT = Path(__file__).resolve().parents[1] / 'drakkar/workflow/scripts/pg_strain_groups.py'
spec = importlib.util.spec_from_file_location('pg_strain_groups', SCRIPT)
strain = importlib.util.module_from_spec(spec)
spec.loader.exec_module(strain)


class StrainGroupTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def write_matrix(self, names, values, family_names=None):
        matrix = pd.DataFrame(values, columns=names)
        matrix.insert(0, 'family', family_names or [f'f{i:05d}' for i in range(len(values))])
        path = self.root / 'matrix.tsv'
        matrix.to_csv(path, sep='\t', index=False)
        return path

    def run_groups(self, *extra):
        outputs = [self.root / name for name in ('groups.tsv', 'profiles.tsv.xz', 'distances.tsv.xz')]
        result = subprocess.run([sys.executable, str(SCRIPT), '--matrix', str(self.root / 'matrix.tsv'),
                                 '--cluster', 'sp', '--out-groups', str(outputs[0]),
                                 '--out-profiles', str(outputs[1]), '--out-distances', str(outputs[2]),
                                 *map(str, extra)], capture_output=True, text=True, check=True)
        return result, outputs

    def test_planted_strains_and_zero_cut(self):
        rng = np.random.default_rng(42)
        names = [f'g{i:02d}' for i in range(12)]
        labels = [0] * 4 + [1] * 5 + [2] * 3
        # Each strain has 150 private families among about 1,000 carried genes.
        variable = np.zeros((450, 12), dtype=int)
        for i, label in enumerate(labels):
            variable[label * 150:(label + 1) * 150, i] = 1
            variable[label * 150 + i, i] = 0  # one unique dropout per genome
        variable *= rng.random(variable.shape) >= .005
        core = np.ones((850, 12), dtype=int)
        self.write_matrix(names[::-1], np.vstack([variable, core])[:, ::-1])
        result, outputs = self.run_groups()
        groups = pd.read_csv(outputs[0], sep='\t')
        self.assertEqual(groups.groupby('group').genome.apply(set).tolist(),
                         [set(names[4:9]), set(names[:4]), set(names[9:])])
        self.assertEqual(groups.group.unique().tolist(), ['sp_S1', 'sp_S2', 'sp_S3'])
        self.assertEqual(groups.group_size.unique().tolist(), [5, 4, 3])
        self.assertTrue((groups.status == 'ok').all())
        self.assertIn('12 genomes, 450 variable families, 3 groups', result.stderr)
        profiles = pd.read_csv(outputs[1], sep='\t', index_col='family')
        distances = pd.read_csv(outputs[2], sep='\t', index_col='genome')
        self.assertEqual(profiles.shape, (450, 6))
        self.assertEqual(distances.shape, (12, 12))
        self.assertEqual(list(distances.columns), names)
        np.testing.assert_allclose(distances.to_numpy(), distances.to_numpy().T)
        self.assertLess(distances.loc['g00', 'g01'], .03)
        self.assertGreater(distances.loc['g00', 'g04'], .25)
        self.assertLess(distances.loc['g00', 'g04'], .28)
        self.assertEqual(profiles.loc['f00000', 'sp_S3.fraction'], 0)
        self.assertEqual(profiles.loc['f00000', 'sp_S3.copy_number'], 0)
        self.run_groups('--distance-over', 'variable', '--max-distance', .1)
        variable_groups = pd.read_csv(outputs[0], sep='\t')
        self.assertEqual(variable_groups.groupby('group').genome.apply(set).tolist(),
                         [set(names[4:9]), set(names[:4]), set(names[9:])])
        variable_distances = pd.read_csv(outputs[2], sep='\t', index_col='genome')
        self.assertEqual(variable_distances.loc['g00', 'g04'], 1)
        self.run_groups('--max-distance', 0)
        singletons = pd.read_csv(outputs[0], sep='\t')
        self.assertEqual(len(singletons.group.unique()), 12)
        self.assertTrue((singletons.group_size == 1).all())

    def test_near_clonal_thresholds(self):
        # 950 shared and 50 private families give Jaccard distance exactly 0.05.
        self.write_matrix(['a', 'b'], np.vstack([np.ones((950, 2), dtype=int),
                                                 np.tile([1, 0], (50, 1))]))
        _, outputs = self.run_groups()
        groups = pd.read_csv(outputs[0], sep='\t')
        self.assertEqual(groups.group.unique().tolist(), ['sp_S1'])
        self.assertEqual(groups.group_size.tolist(), [2, 2])
        distances = pd.read_csv(outputs[2], sep='\t', index_col='genome')
        self.assertAlmostEqual(distances.loc['a', 'b'], .05)
        self.run_groups('--max-distance', .03)
        groups = pd.read_csv(outputs[0], sep='\t')
        self.assertEqual(groups.group.unique().tolist(), ['sp_S1', 'sp_S2'])

    def test_variable_distance_reproduces_old_planted_case(self):
        rng = np.random.default_rng(42)
        names = [f'g{i:02d}' for i in range(12)]
        labels = [0] * 4 + [1] * 5 + [2] * 3
        variable = np.zeros((300, 12), dtype=int)
        for i, label in enumerate(labels):
            variable[label * 100:(label + 1) * 100, i] = 1
            variable[label * 100 + i, i] = 0
        variable *= rng.random(variable.shape) >= .005
        self.write_matrix(names[::-1], np.vstack([variable, np.ones((200, 12), dtype=int)])[:, ::-1])
        result, outputs = self.run_groups('--distance-over', 'variable', '--max-distance', .1)
        groups = pd.read_csv(outputs[0], sep='\t')
        self.assertEqual(groups.groupby('group').genome.apply(set).tolist(),
                         [set(names[4:9]), set(names[:4]), set(names[9:])])
        self.assertIn('12 genomes, 300 variable families, 3 groups', result.stderr)
        distances = pd.read_csv(outputs[2], sep='\t', index_col='genome')
        self.assertEqual(distances.loc['g00', 'g04'], 1)
        self.assertAlmostEqual(distances.loc['g00', 'g01'], .03)

    def test_upgma_merge_order_heights_and_ties(self):
        distances = np.array([[0, .1, .8, .9],
                              [.1, 0, .7, .6],
                              [.8, .7, 0, .2],
                              [.9, .6, .2, 0]])
        groups, history = strain.upgma(distances, ['a', 'b', 'c', 'd'], 1)
        self.assertEqual(groups, [('a', 'b', 'c', 'd')])
        self.assertEqual([(left, right) for left, right, _ in history],
                         [(('a',), ('b',)), (('c',), ('d',)), (('a', 'b'), ('c', 'd'))])
        np.testing.assert_allclose([height for _, _, height in history], [.1, .2, .75])
        tied = np.ones((4, 4)) - np.eye(4)
        _, history = strain.upgma(tied, ['d', 'c', 'b', 'a'], 1)
        self.assertEqual(history[0][:2], (('a',), ('b',)))
        self.assertEqual(history[1][:2], (('a', 'b'), ('c',)))

    def test_identifiability_profiles_and_exclusion(self):
        # a and b share two families; c overlaps one and d is disjoint.
        self.write_matrix(['d', 'b', 'c', 'a'], [[0, 1, 1, 1], [0, 2, 0, 1],
                                               [0, 0, 1, 0], [1, 0, 0, 0],
                                               [0, 2, 0, 1]],
                          ['shared1', 'shared2', 'private_c', 'private_d', 'exclude'])
        families = self.root / 'families.tsv'
        pd.DataFrame({'family': ['shared1', 'shared2', 'private_c', 'private_d', 'exclude'],
                      'class': ['shell', 'shell', 'cloud', 'cloud', 'unclassified']}).to_csv(families, sep='\t', index=False)
        _, outputs = self.run_groups('--families', families, '--min-variable-families', 1,
                                     '--max-distance', 0)
        groups = pd.read_csv(outputs[0], sep='\t').set_index('genome')
        self.assertEqual(groups.loc['a', 'group'], 'sp_S1')
        self.assertEqual(groups.loc['b', 'group'], 'sp_S1')
        self.assertEqual(groups.loc['c', 'group'], 'sp_S2')
        self.assertEqual(groups.loc['d', 'group'], 'sp_S3')
        self.assertEqual(groups.loc['a', 'group_size'], 2)
        self.assertEqual(groups.loc['a', 'max_within_distance'], 0)
        self.assertAlmostEqual(groups.loc['a', 'min_between_distance'], 3 / 4)
        self.assertAlmostEqual(groups.loc['c', 'min_between_distance'], 3 / 4)
        self.assertEqual(groups.loc['d', 'min_between_distance'], 1)
        profiles = pd.read_csv(outputs[1], sep='\t', index_col='family')
        self.assertEqual(set(profiles.index), {'shared1', 'shared2', 'private_c', 'private_d'})
        self.assertEqual(profiles.loc['shared1', 'sp_S1.fraction'], 1)
        self.assertEqual(profiles.loc['shared1', 'sp_S1.copy_number'], 1)
        self.assertEqual(profiles.loc['shared2', 'sp_S1.copy_number'], 1.5)
        distances = pd.read_csv(outputs[2], sep='\t', index_col='genome')
        self.assertAlmostEqual(distances.loc['a', 'c'], 3 / 4)
        self.assertEqual(distances.loc['a', 'b'], 0)

    def test_degenerate_cases_and_validation(self):
        self.write_matrix(['a'], [[1], [0]])
        result, outputs = self.run_groups()
        self.assertIn('Warning:', result.stderr)
        one = pd.read_csv(outputs[0], sep='\t')
        self.assertEqual(one.status.tolist(), ['single_group'])
        self.assertTrue(one.min_between_distance.isna().all())
        self.assertEqual(pd.read_csv(outputs[1], sep='\t').columns.tolist(),
                         ['family', 'sp_S1.fraction', 'sp_S1.copy_number'])

        self.write_matrix(['a', 'b'], [[1, 0], [1, 1]])
        result, outputs = self.run_groups()
        self.assertIn('Warning:', result.stderr)
        self.assertEqual(pd.read_csv(outputs[0], sep='\t').status.unique().tolist(),
                         ['few_variable_families'])
        self.assertEqual(pd.read_csv(outputs[2], sep='\t', index_col='genome').loc['a', 'b'], .5)
        self.run_groups('--min-variable-families', 1, '--max-distance', 1)
        self.assertEqual(pd.read_csv(outputs[0], sep='\t').status.unique().tolist(), ['single_group'])

        self.write_matrix(['a', 'b'], [[1, 1], [0, 0]])
        self.run_groups('--min-variable-families', 0)
        self.assertEqual(pd.read_csv(outputs[0], sep='\t').status.unique().tolist(), ['single_group'])
        self.assertEqual(pd.read_csv(outputs[2], sep='\t', index_col='genome').loc['a', 'b'], 0)
        self.write_matrix(['a', 'b'], [[1, np.nan]])
        with self.assertRaisesRegex(ValueError, 'copy numbers'):
            strain.strain_groups(self.root / 'matrix.tsv', 'sp', *outputs)

    def test_deterministic_outputs(self):
        self.write_matrix(['z', 'a', 'm'], [[1, 1, 0], [0, 1, 1], [1, 0, 0]])
        _, outputs = self.run_groups('--min-variable-families', 1, '--max-distance', .5)
        before = [path.read_bytes() for path in outputs]
        data = pd.read_csv(self.root / 'matrix.tsv', sep='\t')
        data[['family', 'a', 'm', 'z']].iloc[::-1].to_csv(self.root / 'matrix.tsv', sep='\t', index=False)
        self.run_groups('--min-variable-families', 1, '--max-distance', .5)
        self.assertEqual(before, [path.read_bytes() for path in outputs])

    def test_large_matrix_speed(self):
        rng = np.random.default_rng(81)
        n_genomes, n_families = 206, 35000
        names = [f'g{i:03d}' for i in range(n_genomes)]
        # Most groups share a strain template; each genome has a little dropout.
        templates = rng.random((n_families, 4)) < .3
        values = templates[:, np.arange(n_genomes) % 4].astype(np.uint8)
        values *= (rng.random((n_families, n_genomes)) >= .001)
        self.write_matrix(names, values)
        start = time.monotonic()
        _, outputs = self.run_groups()
        elapsed = time.monotonic() - start
        print(f'Strain group speed: {elapsed:.2f} seconds ({n_genomes} genomes x {n_families} families)', file=sys.stderr)
        self.assertLess(elapsed, 20)
        groups = pd.read_csv(outputs[0], sep='\t')
        self.assertEqual(len(groups), n_genomes)
        self.assertEqual(len(groups.group.unique()), 4)


if __name__ == '__main__':
    unittest.main()
