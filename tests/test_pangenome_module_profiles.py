import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

SCRIPTS = Path(__file__).resolve().parents[1] / 'drakkar' / 'workflow' / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import pg_module_profiles as module_profiles


def make_modules(cluster='C', module='C_M1', families=('a', 'b', 'c', 'd')):
    return pd.DataFrame([(cluster, module, family, 'shell', 3, len(families))
                         for family in families],
                        columns=['cluster', 'module', 'family', 'class',
                                 'n_genomes', 'module_size'])


def write_matrices(directory, presence, copy):
    directory.mkdir(parents=True, exist_ok=True)
    presence.to_csv(directory / 'profile_presence.tsv.xz', sep='\t', index_label='family')
    copy.to_csv(directory / 'profile_copy_number.tsv.xz', sep='\t', index_label='family')


def example_matrices():
    samples = ['present', 'partial', 'absent', 'low', 'undetected', 'unassessable']
    families = ['a', 'b', 'c', 'd']
    presence = pd.DataFrame([
        [1, 1, 0, 1, np.nan, 1],
        [1, 1, 0, np.nan, np.nan, 1],
        [1, 0, 0, np.nan, np.nan, 1],
        [1, 0, 0, np.nan, np.nan, np.nan],
    ], index=families, columns=samples)
    copy = pd.DataFrame([
        [1, 1, 0, 5, np.nan, 2],
        [2, 3, 0, np.nan, np.nan, 3],
        [3, 0, 0, np.nan, np.nan, 4],
        [4, 0, 0, np.nan, np.nan, np.nan],
    ], index=families, columns=samples)
    return presence, copy


class ModuleProfileTests(unittest.TestCase):
    def test_calls_and_prevalence(self):
        with tempfile.TemporaryDirectory() as tmp:
            write_matrices(Path(tmp) / 'C', *example_matrices())
            profiles, prevalence = module_profiles.profile_modules(make_modules(), tmp)
        self.assertEqual(list(profiles.columns), module_profiles.PROFILE_COLUMNS)
        self.assertEqual(list(prevalence.columns), module_profiles.PREVALENCE_COLUMNS)
        by_sample = profiles.set_index('sample')
        self.assertEqual(by_sample.loc['present', 'call'], 'present')
        self.assertEqual(by_sample.loc['partial', 'call'], 'partial')
        self.assertEqual(by_sample.loc['absent', 'call'], 'absent')
        self.assertEqual(by_sample.loc['low', 'call'], 'NA')
        self.assertEqual(by_sample.loc['undetected', 'call'], 'NA')
        self.assertEqual(by_sample.loc['unassessable', 'call'], 'present')
        self.assertEqual(by_sample.loc['partial', ['n_families', 'n_assessable', 'n_present']].tolist(),
                         [4, 4, 2])
        self.assertEqual(by_sample.loc['partial', 'fraction_present'], 0.5)
        self.assertEqual(by_sample.loc['partial', 'median_copy_number'], 2)
        self.assertEqual(by_sample.loc['unassessable', 'n_assessable'], 3)
        self.assertEqual(by_sample.loc['unassessable', 'median_copy_number'], 3)
        self.assertTrue(np.isnan(by_sample.loc['absent', 'median_copy_number']))
        self.assertTrue(np.isnan(by_sample.loc['undetected', 'fraction_present']))
        self.assertEqual(by_sample.loc['undetected', 'n_assessable'], 0)
        self.assertEqual(prevalence.iloc[0][['n_families', 'n_samples_assessable', 'n_present',
                                             'n_partial', 'n_absent']].tolist(), [4, 4, 2, 1, 1])
        self.assertEqual(prevalence.iloc[0]['prevalence'], 0.5)
        self.assertEqual(prevalence.iloc[0]['median_copy_number_when_present'], 2.75)

    def test_minimum_assessable_rounds_half_up(self):
        presence = pd.DataFrame({'two': [1, 1, np.nan, np.nan, np.nan],
                                 'three': [1, 1, 1, np.nan, np.nan]},
                                index=list('abcde'))
        copy = presence.copy()
        with tempfile.TemporaryDirectory() as tmp:
            write_matrices(Path(tmp) / 'C', presence, copy)
            profiles, _ = module_profiles.profile_modules(make_modules(families=list('abcde')), tmp)
        self.assertEqual(profiles.set_index('sample')['call'].to_dict(),
                         {'three': 'present', 'two': 'NA'})

    def test_constant_absent_cutoff_and_min_fraction(self):
        presence, copy = example_matrices()
        presence['quarter'] = [1, 0, 0, 0]
        copy['quarter'] = [1, 0, 0, 0]
        with tempfile.TemporaryDirectory() as tmp:
            write_matrices(Path(tmp) / 'C', presence, copy)
            profiles, _ = module_profiles.profile_modules(make_modules(), tmp, min_fraction=0.6)
        calls = profiles.set_index('sample')['call']
        self.assertEqual(calls['quarter'], 'partial')
        self.assertEqual(calls['absent'], 'absent')

    def test_missing_profile_directory_and_deterministic_order(self):
        presence, copy = example_matrices()
        modules = pd.concat([make_modules('Z', 'Z_M1'), make_modules(),
                             make_modules('C', 'C_M2', ('a',))], ignore_index=True)
        with tempfile.TemporaryDirectory() as tmp:
            write_matrices(Path(tmp) / 'C', presence, copy)
            first = module_profiles.profile_modules(modules, tmp)
            write_matrices(Path(tmp) / 'C', presence.sample(frac=1, random_state=4)
                           .sample(frac=1, axis=1, random_state=5),
                           copy.sample(frac=1, random_state=6)
                           .sample(frac=1, axis=1, random_state=7))
            second = module_profiles.profile_modules(modules.sample(frac=1, random_state=8), tmp)
        for left, right in zip(first, second):
            pd.testing.assert_frame_equal(left, right)
            self.assertEqual(set(left['cluster']), {'C'})
        self.assertEqual(first[0][['module', 'sample']].iloc[0].tolist(), ['C_M1', 'absent'])
        self.assertTrue(np.isnan(first[1].set_index('module').loc['C_M2', 'prevalence']))

    def test_invalid_inputs(self):
        modules = make_modules()
        with tempfile.TemporaryDirectory() as tmp:
            for value in (-0.1, 0.2, 1.1, np.nan, np.inf):
                with self.subTest(min_fraction=value), self.assertRaisesRegex(ValueError, 'min-fraction'):
                    module_profiles.profile_modules(modules, tmp, value)
            with self.assertRaisesRegex(ValueError, 'No cluster has read profiles'):
                module_profiles.profile_modules(modules, tmp)
            with self.assertRaisesRegex(ValueError, 'Missing module columns'):
                module_profiles.profile_modules(modules.drop(columns='family'), tmp)
            with self.assertRaisesRegex(ValueError, 'Missing module columns'):
                module_profiles.profile_modules(modules.drop(columns='class'), tmp)
            with self.assertRaisesRegex(ValueError, 'Duplicate module/family'):
                module_profiles.profile_modules(pd.concat([modules, modules.iloc[[0]]]), tmp)
            for cluster in ('../escape', '.', '..', 'a/b'):
                with self.subTest(cluster=cluster), self.assertRaisesRegex(ValueError, 'Unsafe cluster'):
                    module_profiles.profile_modules(make_modules(cluster=cluster), tmp)

    def test_cli_end_to_end(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_matrices(root / 'clusters' / 'C', *example_matrices())
            modules_path = root / 'modules.tsv'
            pd.concat([make_modules('Z', 'Z_M1'), make_modules()]).to_csv(
                modules_path, sep='\t', index=False)
            out_profiles = root / 'out' / 'profiles.tsv'
            out_prevalence = root / 'out' / 'prevalence.tsv'
            argv = ['pg_module_profiles.py', '--modules', str(modules_path),
                    '--clusters-dir', str(root / 'clusters'), '--out-profiles', str(out_profiles),
                    '--out-prevalence', str(out_prevalence)]
            with patch.object(sys, 'argv', argv):
                module_profiles.main()
            profiles = pd.read_csv(out_profiles, sep='\t', keep_default_na=False)
            prevalence = pd.read_csv(out_prevalence, sep='\t', keep_default_na=False)
            self.assertEqual(profiles['call'].tolist().count('NA'), 2)
            self.assertEqual(profiles.loc[profiles['sample'].eq('undetected'),
                                          'fraction_present'].iloc[0], '')
            self.assertEqual(prevalence.iloc[0]['prevalence'], 0.5)
            self.assertEqual(set(prevalence['cluster']), {'C'})


if __name__ == '__main__':
    unittest.main()
