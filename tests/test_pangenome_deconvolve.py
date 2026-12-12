import importlib.util
import itertools
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPT = Path(__file__).resolve().parents[1] / 'drakkar/workflow/scripts/pg_deconvolve.py'
SPEC = importlib.util.spec_from_file_location('pg_deconvolve', SCRIPT)
deconvolve = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(deconvolve)


class DeconvolveTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.path = Path(self.tmp.name)
        self.rng = np.random.default_rng(20261212)
        base = self.rng.binomial(1, 0.45, size=(1000, 1))
        flips = self.rng.binomial(1, 0.30, size=(1000, 4))
        planted = np.logical_xor(base, flips).astype(float)
        variable = np.ptp(planted, axis=1) > 0
        self.matrix = planted[variable][:400]
        self.assertEqual(self.matrix.shape, (400, 4))
        self.names = [f'g{i}' for i in range(4)]
        self.reference = [f'f{i:03}' for i in range(400)] + [f'novel{i:03}' for i in range(80)]
        profiles = pd.DataFrame({'family': self.reference})
        for i, name in enumerate(self.names):
            profiles[name + '.fraction'] = np.r_[self.matrix[:, i], np.zeros(80)]
            profiles[name + '.copy_number'] = profiles[name + '.fraction']
        self.profiles = self.path / 'group_profiles.tsv.xz'
        profiles.to_csv(self.profiles, sep='\t', index=False)
        self.groups = self.path / 'groups.tsv'
        self._write_groups(self.names)

    def _write_groups(self, names, distance=0.2):
        pd.DataFrame([(f'genome_{name}', 'A', name, 1, 0, distance, 'ok')
                      for name in names],
                     columns=['genome', 'cluster', 'group', 'group_size',
                              'max_within_distance', 'min_between_distance', 'status']).to_csv(
                                  self.groups, sep='\t', index=False)

    def _sample(self, name, values, depth=30, detected=True, short=None):
        family_path = self.path / f'{name}.families.tsv.xz'
        species_path = self.path / f'{name}.species.tsv'
        if short is None:
            short = np.zeros(len(values), dtype=bool)
        pd.DataFrame({'sample': name, 'cluster': 'A', 'family': self.reference[:len(values)],
                      'class': 'shell', 'n_genes': 1, 'mean_gene_length': 800,
                      'reads': 10, 'covered_bases': 800, 'breadth': 1,
                      'depth': np.asarray(values) * depth, 'copy_number': values,
                      'short': short, 'present': True}).to_csv(family_path, sep='\t', index=False)
        pd.DataFrame([{'sample': name, 'cluster': 'A', 'core_depth': depth,
                       'core_breadth': 1, 'detected': detected, 'status': 'core'}]).to_csv(
                           species_path, sep='\t', index=False)
        return family_path, species_path

    def _run(self, paths, **kwargs):
        families, species = zip(*paths)
        return deconvolve.deconvolve('A', self.groups, self.profiles, families, species,
                                     **kwargs)

    def test_cli_list_files_and_exclusive_options(self):
        family, species = self._sample('one', np.r_[self.matrix[:, 0], np.zeros(80)])
        family_list, species_list = self.path / 'families.list', self.path / 'species.list'
        family_list.write_text(str(family) + '\n')
        species_list.write_text(str(species) + '\n')
        base = [sys.executable, str(SCRIPT), '--cluster', 'A', '--groups', str(self.groups),
                '--profiles', str(self.profiles), '--out-samples', str(self.path / 'samples.tsv'),
                '--out-proportions', str(self.path / 'proportions.tsv')]
        lists = ['--families-list', str(family_list), '--species-list', str(species_list)]
        result = subprocess.run(base + lists, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(pd.read_csv(self.path / 'samples.tsv', sep='\t')['sample'].tolist(), ['one'])
        self.assertNotEqual(subprocess.run(base + lists + ['--families', str(family)], capture_output=True).returncode, 0)
        self.assertNotEqual(subprocess.run(base + ['--families', str(family)], capture_output=True).returncode, 0)
        family_list.write_text('')
        self.assertNotEqual(subprocess.run(base + lists, capture_output=True).returncode, 0)

    def test_simulated_recovery_and_novel_residual(self):
        mixtures = {'pure': (1, 0, 0, 0), 'two': (.7, .3, 0, 0),
                    'three': (.5, .3, .2, 0), 'four': (.25, .25, .25, .25)}
        paths = []
        for name, proportions in mixtures.items():
            values = self.matrix @ proportions + self.rng.normal(0, .05, 400)
            values[self.rng.random(400) < .03] = 0
            paths.append(self._sample(name, np.r_[values, np.zeros(80)]))
        novel = self.matrix @ np.array([.7, .3, 0, 0])
        novel = np.r_[novel, np.ones(80)]
        paths.append(self._sample('unseen', novel))
        samples, proportions = self._run(paths)
        samples = samples.set_index('sample')
        print('Mixture recovery (max absolute error):', file=sys.stderr)
        for name, truth in mixtures.items():
            recovered = proportions[proportions['sample'].eq(name)].set_index('group').loc[self.names, 'proportion'].to_numpy()
            error = float(np.max(np.abs(recovered - truth)))
            print(f'  {name}: {error:.4f}; estimates {np.round(recovered, 3)}', file=sys.stderr)
            self.assertLess(error, .08)
            self.assertEqual(samples.loc[name, 'status'], 'ok')
            self.assertEqual(samples.loc[name, 'n_informative'], 400)
            self.assertAlmostEqual(float(recovered.sum()), 1)
        self.assertEqual(samples.loc['pure', 'dominant_group'], 'g0')
        self.assertLess(samples.loc['unseen', 'residual'], 1e-10)
        self.assertEqual(len(proportions), 5 * 4)
        self.assertEqual(proportions.loc[proportions['sample'].eq('pure'), 'proportion'].eq(0).sum(), 3)

    def test_diagnostics_for_explained_and_unseen_strains(self):
        paths = []
        mixtures = {'explained_a': np.array([.7, .3, 0, 0]),
                    'explained_b': np.array([.5, .3, .2, 0])}
        for name, truth in mixtures.items():
            values = self.matrix @ truth + self.rng.normal(0, .05, 400)
            paths.append(self._sample(name, np.r_[values, np.ones(80)]))
        # The unseen strain shares reference families in the same pattern as
        # g0, and carries 150 additional families absent from all references.
        values = self.matrix @ np.array([.4, .3, 0, 0])
        values += self.rng.normal(0, .05, 400)
        family, species = self._sample('unseen', np.r_[values, np.full(80, .3)])
        table = pd.read_csv(family, sep='\t')
        extra = table.iloc[:70].copy()
        extra['family'] = [f'extra{i:03}' for i in range(70)]
        extra['copy_number'] = .3
        extra['depth'] = .3 * 30
        pd.concat([table, extra], ignore_index=True).to_csv(family, sep='\t', index=False)
        paths.append((family, species))
        samples, _ = self._run(paths)
        samples = samples.set_index('sample')
        for name in [*mixtures, 'unseen']:
            row = samples.loc[name]
            print(f"  {name}: residual={row['residual']:.4f}, "
                  f"r_squared={row['r_squared']:.4f}, sum_weights={row['sum_weights']:.4f}",
                  file=sys.stderr)
        for name in mixtures:
            row = samples.loc[name]
            self.assertLess(row['residual'], .15)
            self.assertGreater(row['r_squared'], .9)
            self.assertLess(abs(row['sum_weights'] - 1), .05)
        self.assertLess(samples.loc['unseen', 'sum_weights'], .85)
        self.assertEqual(samples.loc['unseen', 'status'], 'ok')
        for name in mixtures:
            self.assertEqual(samples.loc[name, 'status'], 'ok')

    def test_noise_and_cli_fit_thresholds(self):
        values = self.rng.uniform(0, 1.5, 400)
        family, species = self._sample('noise', np.r_[values, np.zeros(80)])
        samples, proportions = self._run([(family, species)])
        row = samples.iloc[0]
        print(f"  noise: status={row['status']}, residual={row['residual']:.4f}, "
              f"r_squared={row['r_squared']:.4f}, sum_weights={row['sum_weights']:.4f}", file=sys.stderr)
        self.assertEqual(row['status'], 'poor_fit')
        self.assertTrue(np.isfinite(row[['sum_weights', 'residual', 'r_squared']].astype(float)).all())
        self.assertTrue(pd.isna(row[['n_groups_present', 'dominant_proportion', 'effective_strains']]).all())
        self.assertEqual(row['dominant_group'], '')
        self.assertTrue(proportions.empty)
        family, species = self._sample('fit', np.r_[self.matrix[:, 0], np.zeros(80)])
        base = [sys.executable, str(SCRIPT), '--cluster', 'A', '--groups', str(self.groups),
                '--profiles', str(self.profiles), '--families', str(family), '--species', str(species),
                '--out-samples', str(self.path / 'cli_samples.tsv'),
                '--out-proportions', str(self.path / 'cli_proportions.tsv')]
        for options, status in [([], 'ok'), (['--min-sum-weights', '1.1'], 'poor_fit'),
                                (['--max-sum-weights', '.9'], 'poor_fit'),
                                (['--min-r-squared', '.99'], 'ok')]:
            subprocess.run(base + options, check=True, capture_output=True, text=True)
            self.assertEqual(pd.read_csv(self.path / 'cli_samples.tsv', sep='\t').iloc[0]['status'], status)
        noisy = self.matrix[:, 0] + self.rng.normal(0, .05, 400)
        family, species = self._sample('fit', np.r_[noisy, np.zeros(80)])
        subprocess.run(base + ['--min-r-squared', '.999'], check=True, capture_output=True, text=True)
        self.assertEqual(pd.read_csv(self.path / 'cli_samples.tsv', sep='\t').iloc[0]['status'], 'poor_fit')
        for options in (['--min-r-squared', 'nan'], ['--min-sum-weights', '0'],
                        ['--max-sum-weights', '.5']):
            self.assertNotEqual(subprocess.run(base + options, capture_output=True).returncode, 0)

    def test_high_noise_dominant_and_deterministic(self):
        truth = np.array([.7, .3, 0, 0])
        values = self.matrix @ truth + self.rng.normal(0, .15, 400)
        values[self.rng.random(400) < .03] = 0
        paths = [self._sample('noisy', np.r_[values, np.zeros(80)])]
        first = self._run(paths)
        second = self._run(paths)
        pd.testing.assert_frame_equal(first[0], second[0])
        pd.testing.assert_frame_equal(first[1], second[1])
        self.assertEqual(first[0].iloc[0]['dominant_group'], 'g0')

    def test_statuses_missing_values_zero_and_short(self):
        paths = [self._sample('absent', np.full(480, np.nan), detected=False),
                 self._sample('shallow', np.r_[self.matrix[:, 0], np.zeros(80)], depth=5),
                 self._sample('few', np.r_[self.matrix[:, 0], np.zeros(80)],
                              short=np.r_[np.arange(400) >= 20, np.zeros(80, dtype=bool)]),
                 self._sample('zero', np.zeros(480))]
        family_path = self.path / 'missing.families.tsv.xz'
        pd.DataFrame(columns=['sample', 'cluster', 'family', 'copy_number', 'short']).to_csv(
            family_path, sep='\t', index=False)
        species_path = self.path / 'missing.species.tsv'
        pd.DataFrame([{'sample': 'missing', 'cluster': 'B', 'core_depth': 20,
                       'detected': True}]).to_csv(species_path, sep='\t', index=False)
        paths.append((family_path, species_path))
        samples, proportions = self._run(paths)
        status = samples.set_index('sample')['status']
        self.assertEqual(status.to_dict(), {'absent': 'not_detected', 'few': 'too_few_informative',
                                            'missing': 'not_detected', 'shallow': 'low_depth',
                                            'zero': 'poor_fit'})
        self.assertEqual(samples.set_index('sample').loc['few', 'n_informative'], 20)
        zero = samples.set_index('sample').loc['zero']
        self.assertEqual((zero['sum_weights'], zero['residual']), (0, 0))
        self.assertTrue(np.isnan(zero['n_groups_present']))
        self.assertTrue(np.isnan(zero['r_squared']))
        self.assertTrue(proportions.empty)
        self._write_groups(['g0'])
        one, one_proportions = self._run([paths[3]])
        self.assertEqual(one.iloc[0]['status'], 'single_group')
        self.assertTrue(one_proportions.empty)

    def test_identifiability_warning_and_minimum_norm(self):
        near = self.matrix[:, 0].copy()
        near[:2] = 1 - near[:2]
        profiles = pd.read_csv(self.profiles, sep='\t')
        profiles['g1.copy_number'] = np.r_[near, np.zeros(80)]
        profiles['g1.fraction'] = profiles['g1.copy_number']
        profiles.to_csv(self.profiles, sep='\t', index=False)
        self._write_groups(['g0', 'g1'], distance=.005)
        with self._capture_stderr() as stream:
            self._run([self._sample('near', np.r_[self.matrix[:, 0], np.zeros(80)])])
        self.assertIn('not separable', stream.getvalue())
        identical = np.column_stack([self.matrix[:, 0], self.matrix[:, 0]])
        weights = deconvolve.nnls(identical, self.matrix[:, 0])
        np.testing.assert_allclose(weights, [.5, .5], atol=1e-5)
        np.testing.assert_array_equal(weights, deconvolve.nnls(identical, self.matrix[:, 0]))
        redundant = np.array([[1., 0., 1.], [0., 1., 1.]])
        np.testing.assert_allclose(deconvolve.nnls(redundant, [1., 1.]),
                                   [1 / 3, 1 / 3, 2 / 3], atol=1e-8)
        np.testing.assert_allclose(deconvolve.nnls(redundant, [1., 0.]),
                                   [1, 0, 0], atol=1e-8)

    @staticmethod
    def _capture_stderr():
        import contextlib
        import io
        return contextlib.redirect_stderr(io.StringIO())

    def test_nnls_against_all_active_sets_and_kkt(self):
        rng = np.random.default_rng(941)
        for _ in range(30):
            matrix = rng.normal(size=(9, 4))
            values = rng.normal(size=9)
            solution = deconvolve.nnls(matrix, values)
            objective = np.linalg.norm(matrix @ solution - values)
            candidates = [np.linalg.norm(values)]
            for size in range(1, 5):
                for active in itertools.combinations(range(4), size):
                    fit = np.linalg.lstsq(matrix[:, active], values, rcond=None)[0]
                    if np.all(fit >= 0):
                        candidates.append(np.linalg.norm(matrix[:, active] @ fit - values))
            best = min(candidates)
            self.assertAlmostEqual(objective, best, places=8)
            gradient = matrix.T @ (matrix @ solution - values)
            self.assertTrue(np.all(solution >= -1e-10))
            self.assertTrue(np.all(gradient >= -1e-8))
            self.assertLess(np.max(np.abs(solution * gradient)), 1e-8)
        interior = rng.normal(size=(30, 4))
        positive = np.array([.2, .4, .6, .8])
        values = interior @ positive
        np.testing.assert_allclose(deconvolve.nnls(interior, values),
                                   np.linalg.lstsq(interior, values, rcond=None)[0], atol=1e-9)

    def test_cli_xz_outputs(self):
        values = np.r_[self.matrix @ np.array([.7, .3, 0, 0]), np.zeros(80)]
        family, species = self._sample('cli', values)
        samples_out = self.path / 'out' / 'samples.tsv.xz'
        proportions_out = self.path / 'out' / 'proportions.tsv.xz'
        result = subprocess.run([sys.executable, str(SCRIPT), '--cluster', 'A',
                                 '--groups', str(self.groups), '--profiles', str(self.profiles),
                                 '--families', str(family), '--species', str(species),
                                 '--out-samples', str(samples_out),
                                 '--out-proportions', str(proportions_out)],
                                check=True, capture_output=True, text=True)
        self.assertIn('experimental', result.stderr)
        self.assertEqual(samples_out.read_bytes()[:6], b'\xfd7zXZ\x00')
        self.assertEqual(proportions_out.read_bytes()[:6], b'\xfd7zXZ\x00')
        self.assertEqual(pd.read_csv(samples_out, sep='\t').iloc[0]['status'], 'ok')
        self.assertEqual(len(pd.read_csv(proportions_out, sep='\t')), 4)

    def test_large_matrix_speed(self):
        rng = np.random.default_rng(127)
        matrix = rng.binomial(1, .4, size=(35000, 30)).astype(float)
        truth = rng.dirichlet(np.ones(30), size=260).T
        values = matrix @ truth + rng.normal(0, .05, size=(35000, 260))
        start = time.perf_counter()
        fitted = deconvolve.fit_mixtures(matrix, values)
        seconds = time.perf_counter() - start
        print(f'Deconvolution speed: {seconds:.2f} seconds for 35,000 families x 30 groups x 260 samples',
              file=sys.stderr)
        self.assertEqual(fitted.shape, (30, 260))
        self.assertTrue(np.isfinite(fitted).all())
        self.assertLess(seconds, 60)


if __name__ == '__main__':
    unittest.main()
