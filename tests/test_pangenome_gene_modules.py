import io
import random
import sys
import tempfile
import time
import unittest
from contextlib import redirect_stderr
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPTS = Path(__file__).resolve().parents[1] / 'drakkar' / 'workflow' / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import pg_gene_modules as modules
import pg_graph as graph


def make_data(layouts, classes=None):
    genes, coords = [], []
    genomes = sorted(layouts)
    all_families = set()
    matrix_counts = {}
    for genome in genomes:
        for contig, sequence in layouts[genome].items():
            for index, family in enumerate(sequence, 1):
                gene = f'{genome}^{contig}_{index}'
                genes.append((gene, genome, family))
                coords.append((gene, genome, contig, index, 100 * index,
                               100 * index + 89, 1, 90, '00', index in (1, len(sequence))))
                all_families.add(family)
                matrix_counts[family, genome] = matrix_counts.get((family, genome), 0) + 1
    family_ids = sorted(all_families)
    matrix = pd.DataFrame([[family] + [matrix_counts.get((family, genome), 0) for genome in genomes]
                           for family in family_ids], columns=['family'] + genomes)
    families = pd.DataFrame({'family': family_ids,
                             'class': [(classes or {}).get(family, 'shell') for family in family_ids]})
    return (pd.DataFrame(genes, columns=graph.GENE_COLUMNS), matrix, families,
            pd.DataFrame(coords, columns=graph.COORD_COLUMNS))


class GeneModuleTests(unittest.TestCase):
    def island_layouts(self, split=0):
        layouts = {}
        for i in range(12):
            genome = f'g{i:02d}'
            sequence = ['core_a', 'core_b', 'left']
            if i < 6 and i >= split:
                sequence += [f'island_{j}' for j in range(5)]
            sequence += ['right', 'u' if i in (0, 3, 7, 10) else 'filler',
                         'core_a', 'v' if i in (1, 4, 8, 11) else 'filler']
            layouts[genome] = {'c': sequence}
            if i < split:
                layouts[genome]['island_left'] = ['island_0', 'island_1', 'island_2']
                layouts[genome]['island_right'] = ['island_3', 'island_4']
        return layouts

    def test_planted_island_and_core_excluded(self):
        data = make_data(self.island_layouts(), {'filler': 'unclassified'})
        found, islands, candidates = modules.find_modules(*data, 'C')
        self.assertEqual(set(found.family), {f'island_{j}' for j in range(5)})
        self.assertEqual(found.module.unique().tolist(), ['C_M1'])
        self.assertEqual(candidates, 7)  # five island families, u, and v
        row = islands.iloc[0]
        self.assertEqual((row.n_families, row.n_genomes_carrying, row.mean_span_genes), (5, 6, 5))
        self.assertEqual(row.mean_length_nt, 490)
        self.assertEqual(row.prevalence, 0.5)
        self.assertIn('shell:5', row.class_mix)

    def test_copresent_but_distant_is_not_module(self):
        layouts = {f'g{i:02d}': {'c': ['core', 'a', 'core', 'core', 'core', 'b',
                                      'core', 'core', 'core', 'c'] if i < 6 else ['core']}
                   for i in range(12)}
        found, islands, _ = modules.find_modules(*make_data(layouts), 'C')
        self.assertTrue(found.empty)
        self.assertTrue(islands.empty)

    def test_split_contigs_and_adjacent_fraction(self):
        data = make_data(self.island_layouts(split=2), {'filler': 'unclassified'})
        found, islands, _ = modules.find_modules(*data, 'C', min_adjacent_fraction=0.6)
        self.assertEqual(set(found.family), {f'island_{j}' for j in range(5)})
        self.assertEqual(islands.iloc[0].n_contigs_split, 2)
        found, _, _ = modules.find_modules(*data, 'C', min_adjacent_fraction=0.9)
        self.assertNotEqual(set(found.family), {f'island_{j}' for j in range(5)})

    def test_cosence_gap_and_module_size_thresholds(self):
        layouts = {f'g{i:02d}': {'c': ['core'] + (['a', 'b', 'c'] if i < 4 else
                                      ['a'] if i == 4 else [])} for i in range(10)}
        data = make_data(layouts)
        found, _, _ = modules.find_modules(*data, 'C')
        self.assertTrue(found.empty)
        found, _, _ = modules.find_modules(*data, 'C', min_cosence=0.8)
        self.assertEqual(set(found.family), {'a', 'b', 'c'})
        found, _, _ = modules.find_modules(*data, 'C', min_cosence=0.8, min_module_size=4)
        self.assertTrue(found.empty)
        spaced = {f'g{i:02d}': {'c': ['core', 'a', 'core', 'core', 'b', 'core', 'core', 'c']
                                if i < 5 else ['core']} for i in range(10)}
        data = make_data(spaced)
        found, _, _ = modules.find_modules(*data, 'C', max_gap_genes=1)
        self.assertTrue(found.empty)
        found, _, _ = modules.find_modules(*data, 'C', max_gap_genes=2)
        self.assertEqual(set(found.family), {'a', 'b', 'c'})

    def test_naming_and_determinism(self):
        layouts = {f'g{i:02d}': {'c': ['core']} for i in range(8)}
        for i in range(4):
            layouts[f'g{i:02d}'].update({'z': ['z1', 'z2', 'z3', 'z4'],
                                        'b': ['b1', 'b2', 'b3'],
                                        'a': ['a1', 'a2', 'a3']})
        data = make_data(layouts)
        first, islands, _ = modules.find_modules(*data, 'C')
        self.assertEqual(islands.module.tolist(), ['C_M1', 'C_M2', 'C_M3'])
        self.assertEqual([set(first.loc[first.module == name, 'family']) for name in islands.module],
                         [{'z1', 'z2', 'z3', 'z4'}, {'a1', 'a2', 'a3'}, {'b1', 'b2', 'b3'}])
        shuffled = (data[0].sample(frac=1, random_state=4), data[1].sample(frac=1, random_state=5),
                    data[2].sample(frac=1, random_state=6), data[3].sample(frac=1, random_state=7))
        second, second_islands, _ = modules.find_modules(*shuffled, 'C')
        pd.testing.assert_frame_equal(first, second)
        pd.testing.assert_frame_equal(islands, second_islands)

    def test_header_only_cli(self):
        data = make_data({f'g{i}': {'c': ['core']} for i in range(3)})
        with tempfile.TemporaryDirectory() as tmp:
            paths = [Path(tmp) / name for name in ('genes.tsv', 'matrix.tsv', 'families.tsv', 'coords.tsv')]
            for frame, path in zip(data, paths):
                frame.to_csv(path, sep='\t', index=False)
            out_modules, out_islands = Path(tmp) / 'modules.tsv', Path(tmp) / 'islands.tsv'
            with redirect_stderr(io.StringIO()) as stderr:
                original = sys.argv
                try:
                    sys.argv = ['pg_gene_modules.py', '--genes', str(paths[0]), '--matrix', str(paths[1]),
                                '--families', str(paths[2]), '--coords', str(paths[3]), '--cluster', 'C',
                                '--out-modules', str(out_modules), '--out-islands', str(out_islands)]
                    modules.main()
                finally:
                    sys.argv = original
            self.assertEqual(out_modules.read_text().strip().split('\t'), modules.MODULE_COLUMNS)
            self.assertEqual(out_islands.read_text().strip().split('\t'), modules.ISLAND_COLUMNS)
            self.assertIn('Candidate families: 0; modules: 0; largest module size: 0', stderr.getvalue())

    def test_speed_206_genomes_20000_families(self):
        rng = random.Random(17)
        n_genomes, n_families = 206, 20000
        genomes = [f'g{i:03d}' for i in range(n_genomes)]
        family_ids = [f'f{i:05d}' for i in range(n_families)]
        matrix_values = np.zeros((n_families, n_genomes), dtype=np.uint8)
        layouts = {genome: {'c': []} for genome in genomes}
        for i, family in enumerate(family_ids):
            for g in rng.sample(range(n_genomes), 12):
                matrix_values[i, g] = 1
                layouts[genomes[g]]['c'].append(family)
        genes, _, families, coords = make_data(layouts)
        matrix = pd.DataFrame(matrix_values, columns=genomes)
        matrix.insert(0, 'family', family_ids)
        start = time.monotonic()
        found, islands, candidates = modules.find_modules(genes, matrix, families, coords, 'C')
        elapsed = time.monotonic() - start
        print(f'Gene module speed: {elapsed:.2f}s, {len(genes)} genes, {candidates} candidates', file=sys.stderr)
        self.assertEqual(candidates, n_families)
        self.assertTrue(found.empty)
        self.assertTrue(islands.empty)
        self.assertLess(elapsed, 120)


if __name__ == '__main__':
    unittest.main()
