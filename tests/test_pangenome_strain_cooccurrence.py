import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from drakkar.workflow.scripts import pg_strain_cooccurrence as strain


SCRIPT = Path(__file__).resolve().parents[1] / 'drakkar/workflow/scripts/pg_strain_cooccurrence.py'
PROPORTION_COLUMNS = ['sample', 'cluster', 'group', 'proportion', 'weight', 'identifiability']
SAMPLE_COLUMNS = ['sample', 'cluster', 'status', 'core_depth', 'n_informative',
                  'sum_weights', 'residual', 'r_squared', 'n_groups_present',
                  'dominant_group', 'dominant_proportion', 'effective_strains']


def sample_row(sample, cluster='species', status='ok', dominant='C', effective=1.2, residual=.1):
    return [sample, cluster, status, 10, 20, 1, residual, .9, 2, dominant, .5, effective]


def proportion_rows(sample, values, cluster='species'):
    return [[sample, cluster, group, value, 1, .9] for group, value in values.items()]


def brute_fisher(a, b, c, d):
    total, successes, draws = a + b + c + d, a + c, a + b
    lo, hi = max(0, draws - (total - successes)), min(draws, successes)
    denominator = math.comb(total, draws)
    probabilities = [math.comb(successes, x) * math.comb(total - successes, draws - x) / denominator
                     for x in range(lo, hi + 1)]
    observed = probabilities[a - lo]
    return min(1., sum(p for p in probabilities if p <= observed * (1 + 1e-7)))


class StrainCooccurrenceTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.directory = Path(self.tmp.name)

    def run_script(self, proportions, samples, *extra, suffix='.tsv'):
        p = self.directory / ('proportions' + suffix)
        s = self.directory / ('samples' + suffix)
        d = self.directory / ('dominance' + suffix)
        c = self.directory / ('cooccurrence' + suffix)
        m = self.directory / ('mixing' + suffix)
        proportions.to_csv(p, sep='\t', index=False)
        samples.to_csv(s, sep='\t', index=False)
        result = subprocess.run([sys.executable, str(SCRIPT), '--proportions', str(p),
                                 '--samples', str(s), '--out-dominance', str(d),
                                 '--out-cooccurrence', str(c), '--out-mixing', str(m),
                                 *map(str, extra)], capture_output=True, text=True, check=True)
        return (pd.read_csv(d, sep='\t'), pd.read_csv(c, sep='\t'),
                pd.read_csv(m, sep='\t'), result.stderr)

    def planted_data(self):
        samples, proportions = [], []
        for ab in range(2):
            for cd in range(2):
                for e in range(2):
                    for replicate in range(8):
                        name = f's{ab}{cd}{e}{replicate}'
                        values = dict(A=.12 * ab, B=.12 * ab, C=0., D=0., E=.1 * e)
                        dominant = 'C' if cd == 0 else 'D'
                        values[dominant] = 1 - values['A'] - values['B'] - values['E']
                        samples.append(sample_row(name, dominant=dominant,
                                                  effective=1.8 if ab else 1.2,
                                                  residual=.1 if cd == 0 else .3))
                        proportions.extend(proportion_rows(name, values))
        samples.append(sample_row('ignored', status='low_depth', dominant='A', effective=10))
        proportions.extend(proportion_rows('ignored', dict(A=1., B=0., C=0., D=0., E=0.)))
        return (pd.DataFrame(proportions, columns=PROPORTION_COLUMNS),
                pd.DataFrame(samples, columns=SAMPLE_COLUMNS))

    def test_planted_relationships_dominance_mixing_and_status(self):
        proportions, samples = self.planted_data()
        dominance, pairs, mixing, stderr = self.run_script(proportions, samples, suffix='.tsv.xz')
        pairs = pairs.set_index(['group_a', 'group_b'])
        self.assertEqual(pairs.loc[('A', 'B'), 'relationship'], 'co-occur')
        self.assertEqual(pairs.loc[('C', 'D'), 'relationship'], 'exclude')
        self.assertEqual(pairs.loc[('A', 'E'), 'relationship'], 'ns')
        self.assertEqual(pairs.loc[('C', 'E'), 'relationship'], 'ns')
        self.assertEqual(tuple(pairs.loc[('A', 'B'), ['n_both', 'n_a_only', 'n_b_only', 'n_neither']]),
                         (32, 0, 0, 32))
        self.assertEqual(tuple(pairs.loc[('C', 'D'), ['n_both', 'n_a_only', 'n_b_only', 'n_neither']]),
                         (0, 32, 32, 0))
        self.assertEqual(pairs.loc[('A', 'B'), 'expected_both'], 16)
        self.assertEqual(pairs.loc[('C', 'D'), 'expected_both'], 16)
        dominance = dominance.set_index('group')
        self.assertEqual(dominance.loc['A', 'n_samples_ok'], 64)
        self.assertEqual(dominance.loc['A', 'n_present'], 32)
        self.assertEqual(dominance.loc['A', 'n_dominant'], 0)
        self.assertEqual(dominance.loc['C', 'n_dominant'], 32)
        self.assertEqual(dominance.loc['D', 'n_dominant'], 32)
        self.assertAlmostEqual(dominance.loc['A', 'mean_proportion_when_present'], .12)
        self.assertAlmostEqual(dominance.loc['A', 'prevalence'], .5)
        self.assertAlmostEqual(dominance.loc['A', 'max_proportion'], .12)
        self.assertAlmostEqual(dominance.loc['A', 'identifiability'], .9)
        self.assertEqual(tuple(mixing.iloc[0][['n_ok_samples', 'n_single_strain', 'n_mixed']]), (64, 32, 32))
        self.assertAlmostEqual(mixing.iloc[0]['fraction_mixed'], .5)
        self.assertAlmostEqual(mixing.iloc[0]['median_effective_strains'], 1.5)
        self.assertAlmostEqual(mixing.iloc[0]['median_residual'], .2)
        self.assertIn('Skipped 0 group pairs', stderr)

    def test_poor_fit_ignored_by_cli(self):
        proportions, samples = self.planted_data()
        baseline = self.run_script(proportions, samples)
        samples.loc[len(samples)] = sample_row('poor', status='poor_fit', dominant='A', effective=10)
        proportions = pd.concat([proportions, pd.DataFrame(
            proportion_rows('poor', dict(A=1., B=0., C=0., D=0., E=0.)),
            columns=PROPORTION_COLUMNS)], ignore_index=True)
        actual = self.run_script(proportions, samples)
        for expected, observed in zip(baseline[:3], actual[:3]):
            pd.testing.assert_frame_equal(expected, observed)

    def test_fisher_and_bh_against_brute_force(self):
        proportions, samples = [], []
        for i in range(10):
            name = f's{i}'
            both = i < 5
            values = dict(X=.3 if both else 0., Y=.3 if both else 0.,
                          Z=.4 if both else 1.)
            proportions.extend(proportion_rows(name, values))
            samples.append(sample_row(name, dominant='Z'))
        dominance, pairs, _, _ = self.run_script(
            pd.DataFrame(proportions, columns=PROPORTION_COLUMNS),
            pd.DataFrame(samples, columns=SAMPLE_COLUMNS), '--min-proportion', '.25')
        row = pairs.set_index(['group_a', 'group_b']).loc[('X', 'Y')]
        p = brute_fisher(5, 0, 0, 5)
        self.assertEqual(tuple(row[['n_both', 'n_a_only', 'n_b_only', 'n_neither']]), (5, 0, 0, 5))
        self.assertAlmostEqual(row['p_value'], p)
        self.assertAlmostEqual(row['q_value'], min(1., 3 * p))
        self.assertAlmostEqual(row['odds_ratio'], 121)
        self.assertEqual(row['relationship'], 'co-occur')
        self.assertEqual(len(dominance), 3)

    def test_spearman_ties_and_too_few_samples(self):
        x = [.1, .2, .2, .4, 0.]
        y = [.5, .4, .4, .2, .1]
        self.assertAlmostEqual(strain.spearman_proportion(x, y), 1 / 19)
        self.assertTrue(math.isnan(strain.spearman_proportion(x[:4], y[:4])))
        self.assertTrue(math.isnan(strain.spearman_proportion([1] * 5, y)))
        proportions, samples = [], []
        for i, (a, b) in enumerate(zip(x, y)):
            name = f's{i}'
            proportions.extend(proportion_rows(name, dict(A=a, B=b, C=1 - a - b)))
            samples.append(sample_row(name, dominant='C'))
        _, pairs, _, _ = self.run_script(
            pd.DataFrame(proportions, columns=PROPORTION_COLUMNS),
            pd.DataFrame(samples, columns=SAMPLE_COLUMNS), '--min-samples', '1')
        observed = pairs.set_index(['group_a', 'group_b']).loc[('A', 'B'), 'spearman_proportion']
        self.assertAlmostEqual(observed, 1 / 19)

    def test_min_samples_skips_pairs_and_zero_presence(self):
        proportions, samples = self.planted_data()
        for name in samples.loc[samples['status'].eq('ok'), 'sample']:
            value = .06 if name in ('s0000', 's0001') else 0.
            rows = proportions['sample'].eq(name) & proportions['group'].eq('C')
            if proportions.loc[rows, 'proportion'].iloc[0] > 0:
                proportions.loc[rows, 'proportion'] -= value
            else:
                rows = proportions['sample'].eq(name) & proportions['group'].eq('D')
                proportions.loc[rows, 'proportion'] -= value
            proportions.loc[len(proportions)] = [name, 'species', 'F', value, 1, .8]
            proportions.loc[len(proportions)] = [name, 'species', 'G', 0., 1, .7]
        proportions.loc[len(proportions)] = ['ignored', 'species', 'F', 0., 1, .8]
        proportions.loc[len(proportions)] = ['ignored', 'species', 'G', 0., 1, .7]
        dominance, pairs, _, stderr = self.run_script(proportions, samples)
        self.assertEqual(len(pairs), 10)
        self.assertIn('Skipped 11 group pairs', stderr)
        dominance = dominance.set_index('group')
        self.assertEqual(dominance.loc['F', 'n_present'], 2)
        self.assertEqual(dominance.loc['G', 'n_present'], 0)
        self.assertTrue(np.isnan(dominance.loc['G', 'mean_proportion_when_present']))
        self.assertEqual(dominance.loc['G', 'max_proportion'], 0)

    def test_empty_inputs_and_determinism(self):
        proportions = pd.DataFrame(columns=PROPORTION_COLUMNS)
        samples = pd.DataFrame(columns=SAMPLE_COLUMNS)
        dominance, pairs, mixing, _ = self.run_script(proportions, samples)
        self.assertEqual(list(dominance.columns), strain.DOMINANCE_COLUMNS)
        self.assertEqual(list(pairs.columns), strain.COOCCURRENCE_COLUMNS)
        self.assertEqual(list(mixing.columns), strain.MIXING_COLUMNS)
        self.assertTrue(dominance.empty and pairs.empty and mixing.empty)
        proportions, samples = self.planted_data()
        first = self.run_script(proportions, samples)
        second = self.run_script(proportions.sample(frac=1, random_state=7),
                                 samples.sample(frac=1, random_state=11))
        for a, b in zip(first[:3], second[:3]):
            pd.testing.assert_frame_equal(a, b)
        self.assertEqual(first[3], second[3])


if __name__ == '__main__':
    unittest.main()
