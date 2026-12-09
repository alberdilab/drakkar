import sys
import tempfile
import time
import random
import unittest
from pathlib import Path

import pandas as pd

SCRIPTS = Path(__file__).resolve().parents[1] / 'drakkar' / 'workflow' / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import pg_graph as graph
import pg_merge_fragments as merge
import pg_split_paralogs as split
import pg_flag_contamination as flag
import pg_build_families as build
import pg_classify as classify


class RefineTests(unittest.TestCase):
    def make_data(self, layouts):
        genes, coords = [], []
        for genome, contigs in layouts.items():
            for contig, families in contigs.items():
                for i, family in enumerate(families, 1):
                    gene = f'{genome}^{contig}_{i}'
                    genes.append([gene, genome, family])
                    coords.append([gene, genome, contig, i, i*110, i*110+99, 1, 100, '00', i in (1, len(families))])
        return pd.DataFrame(genes, columns=graph.GENE_COLUMNS), pd.DataFrame(coords, columns=graph.COORD_COLUMNS)

    def test_scale_backbone_and_hub(self):
        genome_count, family_count = 150, 2000
        planted = set(random.Random(1).sample(range(family_count), family_count // 20))
        for hub in (False, True):
            with self.subTest(hub=hub):
                rows, coords = [], []
                for g in range(genome_count):
                    genome = f'g{g}'
                    for i in range(family_count):
                        family = f'f{i:05d}' if i not in planted or g % 2 == 0 else f'f{family_count+i:05d}'
                        gene = f'{genome}^c_{i+1}'
                        index = 2*i+1 if hub else i+1
                        rows.append((gene, genome, family))
                        coords.append((gene, genome, 'c', index, index*110, index*110+99, 1, 100, '00', i == 0 or i == family_count-1))
                        if hub:
                            gene = f'{genome}^c_h{i}'
                            rows.append((gene, genome, 'hub'))
                            coords.append((gene, genome, 'c', index+1, (index+1)*110, (index+1)*110+99, 1, 100, '00', False))
                genes = pd.DataFrame(rows, columns=graph.GENE_COLUMNS)
                coordinates = pd.DataFrame(coords, columns=graph.COORD_COLUMNS)
                start = time.monotonic()
                result, log = merge.merge_fragments(genes, coordinates)
                elapsed = time.monotonic() - start
                print(f'scale hub={hub}: {elapsed:.2f}s, {len(log)} merges', file=sys.stderr)
                self.assertLess(elapsed, 60)
                mapping = dict(zip(genes.family, result.family))
                merged = sum(mapping[f'f{i:05d}'] == mapping[f'f{family_count+i:05d}'] for i in planted)
                self.assertGreaterEqual(merged, int(len(planted) * 0.9))
                self.assertEqual(len(log), merged)

    def test_coords_and_adjacency(self):
        with tempfile.TemporaryDirectory() as tmp:
            faa = Path(tmp) / 'x.faa'
            faa.write_text('>g^c_1 # 1 # 90 # 1 # ID=1;partial=00;\nAA\n>g^c_2 # 100 # 150 # -1 # ID=2;partial=01;\nAA\n>g^c_3 # 160 # 200 # 1 # ID=3;partial=00;\nAA\n')
            coords = graph.parse_coords([faa])
            self.assertEqual(coords.contig_edge.tolist(), [True, True, True])
            self.assertEqual(coords.partial.tolist(), ['00', '01', '00'])
            self.assertEqual(coords.length_nt.tolist(), [90, 51, 41])
        genes, coords = self.make_data({g: {'c': ['a', 'b', 'c']} for g in ('g1', 'g2')})
        adj = graph.build_adjacency(genes, coords)
        self.assertEqual(adj.edges.iloc[0].tolist(), ['a', 'b', 2, 2])
        self.assertEqual(adj.neighbour_families('g1^c_2', 1), {'a', 'c'})

    def test_operon_and_edge_veto(self):
        genes, coords = self.make_data({f'g{i}': {'c': ['x', 'a', 'b', 'y']} for i in range(6)})
        for short in (False, True):
            if short:
                coords.loc[coords.gene.str.endswith('_2'), 'length_nt'] = 30
            for edges in (False, True):
                if edges:
                    coords.loc[coords.gene.isin(['g0^c_2', 'g1^c_2']), 'contig_edge'] = True
                result, log = merge.merge_fragments(genes, coords)
                self.assertEqual(set(result.family), set(genes.family))
                self.assertTrue(log.empty)

    def test_operon_veto_with_split_support(self):
        genes, coords = self.make_data({f'g{i}': {'c': ['x', 'a', 'b', 'y']} for i in range(6)})
        coords.loc[coords.gene.str.endswith('_2'), 'length_nt'] = 30
        coords.loc[coords.gene.str.endswith('_3'), 'length_nt'] = 30
        coords.loc[coords.gene.isin([f'g{i}^c_2' for i in range(3)]), 'contig_edge'] = True
        # A full-length member establishes the split length threshold.
        extra_genes, extra_coords = self.make_data({'g6': {'c': ['a']}})
        extra_coords.loc[:, 'length_nt'] = 250
        genes = pd.concat([genes, extra_genes], ignore_index=True)
        coords = pd.concat([coords, extra_coords], ignore_index=True)
        result, log = merge.merge_fragments(genes, coords)
        self.assertNotEqual(result.loc[genes.family == 'a', 'family'].iloc[0], result.loc[genes.family == 'b', 'family'].iloc[0])
        result, log = merge.merge_fragments(genes, coords, operon_fraction=1.1)
        self.assertEqual(result.loc[genes.family == 'a', 'family'].iloc[0], result.loc[genes.family == 'b', 'family'].iloc[0])

    def test_split_with_proteins(self):
        layouts = {f'g{i}': {'c': ['x', 'a', 'b']} for i in range(3)}
        layouts['g3'] = {'c': ['a']}
        genes, coords = self.make_data(layouts)
        coords.loc[coords.gene == 'g3^c_1', 'length_nt'] = 250
        coords.loc[coords.gene.str.endswith('_1') & (coords.genome != 'g3'), 'strand'] = -1
        proteins = {gene: ('AAAAACCCCC' if gene == 'g3^c_1' else 'CCCCC' if family == 'b' else 'AAAAA')
                    for gene, family in zip(genes.gene, genes.family)}
        _, log = merge.merge_fragments(genes, coords, proteins=proteins)
        self.assertEqual(log.rule.tolist(), ['split_gene'])
        proteins.update({gene: 'GGGGG' for gene, family in zip(genes.gene, genes.family) if family == 'a' and gene != 'g3^c_1'})
        rejected = []
        _, log = merge.merge_fragments(genes, coords, proteins=proteins, rejected=rejected)
        self.assertTrue(log.empty)
        self.assertEqual(rejected[0]['reason'], 'low_homology')

    def test_exclusive_context_and_idempotence(self):
        layouts = {f'g{i}': {'c': ['x', 'a' if i < 4 else 'b', 'y']} for i in range(6)}
        genes, coords = self.make_data(layouts)
        result, log = merge.merge_fragments(genes, coords)
        self.assertEqual(set(result.family), {'a', 'x', 'y'})
        self.assertEqual(log.rule.tolist(), ['exclusive'])
        again, log = merge.merge_fragments(result, coords)
        pd.testing.assert_frame_equal(result, again)
        self.assertTrue(log.empty)
        for i in (4, 5):
            layouts[f'g{i}'] = {'c': ['z', 'b', 'w']}
        genes, coords = self.make_data(layouts)
        result, log = merge.merge_fragments(genes, coords)
        self.assertNotEqual(result.loc[genes.family == 'a', 'family'].iloc[0], result.loc[genes.family == 'b', 'family'].iloc[0])

    def test_homology_confirmation_and_sampling(self):
        layouts = {f'g{i}': {'c': ['x', 'a' if i < 4 else 'b', 'y']} for i in range(8)}
        genes, coords = self.make_data(layouts)
        proteins = {gene: ('AAAAAA' if family == 'a' else 'CCCCCC')
                    for gene, family in zip(genes.gene, genes.family)}
        rejected = []
        result, log = merge.merge_fragments(genes, coords, proteins=proteins, rejected=rejected)
        self.assertNotEqual(result.loc[genes.family == 'a', 'family'].iloc[0], result.loc[genes.family == 'b', 'family'].iloc[0])
        self.assertEqual(rejected, [dict(family_a='a', family_b='b', rule='exclusive', homology=0.0, reason='low_homology')])
        proteins['g4^c_2'] = 'AAAAAA'
        result, log = merge.merge_fragments(genes, coords, proteins=proteins)
        self.assertEqual(log.homology.tolist(), [1.0])
        # Equal-length members are selected lexically, irrespective of input order.
        proteins['g4^c_2'] = 'CCCCCC'
        proteins['g7^c_2'] = 'AAAAAA'
        result, log = merge.merge_fragments(genes.sample(frac=1, random_state=4), coords, proteins=proteins)
        self.assertTrue(log.empty)
        result, log = merge.merge_fragments(genes, coords)
        self.assertTrue(pd.isna(log.homology.iloc[0]))

    def test_nonadjacent_cooccurrence(self):
        genes, coords = self.make_data({f'g{i}': {'c': ['x', 'a', 'z', 'b', 'y']} for i in range(6)})
        result, log = merge.merge_fragments(genes, coords)
        self.assertNotEqual(result.loc[genes.family == 'a', 'family'].iloc[0], result.loc[genes.family == 'b', 'family'].iloc[0])

    def test_split_gene_and_full_length_control(self):
        layouts = {f'g{i}': {'c': ['x', 'a', 'b']} for i in range(3)}
        layouts['g3'] = {'c': ['a']}
        genes, coords = self.make_data(layouts)
        coords.loc[coords.gene == 'g3^c_1', 'length_nt'] = 250
        coords.loc[coords.gene.str.endswith('_1') & (coords.genome != 'g3'), 'strand'] = -1
        result, log = merge.merge_fragments(genes, coords)
        self.assertEqual(log.rule.tolist(), ['split_gene'])
        self.assertEqual(set(result.loc[genes.family.isin(['a', 'b']), 'family']), {'a'})
        coords.loc[coords.gene.str.endswith('_3'), 'length_nt'] = 250
        result, log = merge.merge_fragments(genes, coords)
        self.assertTrue(log.empty)

    def test_split_and_idempotence(self):
        genes, coords = self.make_data({f'g{i}': {'c': ['a', 'p', 'b'], 'd': ['x', 'p', 'y'], 'e': ['z', 't', 't', 'z']} for i in range(6)})
        result, log = split.split_paralogs(genes, coords)
        self.assertEqual(set(result.loc[genes.family == 'p', 'family']), {'p_p1', 'p_p2'})
        self.assertEqual(set(result.loc[genes.family == 't', 'family']), {'t'})
        again, log = split.split_paralogs(result, coords)
        pd.testing.assert_frame_equal(result, again)
        self.assertTrue(log.empty)

    def test_flags_and_classify(self):
        genes, coords = self.make_data({'g1': {'c': [f'u{i}' for i in range(5)], 'd': ['shared']}, 'g2': {'d': ['shared']}})
        flags, contigs = flag.flag_contamination(genes, coords)
        self.assertEqual(int(flags.flag.sum()), 5)
        self.assertTrue(contigs.loc[contigs.contig == 'c', 'alien'].iloc[0])
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            flags.to_csv(root / 'flags', sep='\t', index=False)
            pd.DataFrame({'family': ['u0'], 'g1': [1], 'g2': [0]}).to_csv(root / 'matrix', sep='\t', index=False)
            pd.DataFrame({'genome': ['g1', 'g2'], 'completeness': [100, 100]}).to_csv(root / 'comp', sep='\t', index=False)
            classify.classify(root / 'matrix', root / 'comp', 'sp', root / 'out', root / 'summary', contamination=root / 'flags')
            self.assertTrue(pd.read_csv(root / 'out', sep='\t').flagged.iloc[0])
            pd.testing.assert_frame_equal(flags, flag.flag_contamination(genes, coords)[0])

    def test_roundtrip_and_empty(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / 'input').write_text('g1^c_1\tg1^c_1\ng1^c_1\tg2^c_1\n')
            outputs = [root / x for x in ('families', 'matrix', 'genes')]
            rebuilt = [root / x for x in ('families2', 'matrix2', 'genes2')]
            build.build_families('sp', root / 'input', *outputs)
            build.build_from_genes(outputs[2], *rebuilt)
            self.assertEqual([x.read_text() for x in outputs], [x.read_text() for x in rebuilt])
            genes, coords = self.make_data({})
            self.assertTrue(graph.build_adjacency(genes, coords).edges.empty)
            self.assertTrue(merge.merge_fragments(genes, coords)[1].empty)
            self.assertTrue(split.split_paralogs(genes, coords)[1].empty)
            self.assertTrue(flag.flag_contamination(genes, coords)[0].empty)
            genes.to_csv(root / 'empty', sep='\t', index=False)
            build.build_from_genes(root / 'empty', *rebuilt)
            self.assertTrue(all(pd.read_csv(x, sep='\t').empty for x in rebuilt))


if __name__ == '__main__':
    unittest.main()


class RefinementGapTests(RefineTests):
    def test_conflict_merge_and_cap(self):
        genes, coords = self.make_data({f'g{i}': {'c': ['x', family, 'y']} for i, family in enumerate(['a', 'a', 'b', 'b', 'c', 'c'])})
        result, log = merge.merge_fragments(genes, coords, max_passes=1)
        self.assertEqual(set(result.family), {'a', 'x', 'y'})
        self.assertEqual(log.rule.tolist(), ['exclusive', 'exclusive'])
        again, log = merge.merge_fragments(result, coords)
        pd.testing.assert_frame_equal(result, again)
        self.assertTrue(log.empty)
        unchanged, log = merge.merge_fragments(genes, coords, max_passes=0)
        pd.testing.assert_frame_equal(genes, unchanged)
        self.assertTrue(log.empty)

    def test_empty_neighbours_and_limit(self):
        import contextlib
        import io
        layouts = {f'g{i}': {'c': ['a', 'p', 'b'], 'd': ['x', 'p', 'y']} for i in range(4)}
        layouts['extra'] = {'alone': ['p']}
        genes, coords = self.make_data(layouts)
        result, log = split.split_paralogs(genes, coords)
        self.assertEqual(len(log), 2)
        self.assertIn(result.loc[result.gene == 'extra^alone_1', 'family'].iloc[0], {'p_p1', 'p_p2'})
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            unchanged, log = split.split_paralogs(genes, coords, max_family_genes=2)
        self.assertIn('Skipping p:', stderr.getvalue())
        self.assertTrue(log.empty)

    def test_contamination_suffix_and_threshold(self):
        genes, coords = self.make_data({'g1': {'c': ['a', 'b', 'c', 'd', 'e']}, 'g2': {'c': ['shared']}})
        with tempfile.TemporaryDirectory() as tmp:
            meta = Path(tmp)/'metadata'
            meta.write_text('genome\tcontamination\ng1.fa\t10\ng2.fa\t1\n')
            flags, _ = flag.flag_contamination(genes, coords, meta, genome_contamination_threshold=5)
            self.assertIn('genome contamination', flags.loc[flags.family == 'a', 'reason'].iloc[0])
            flags, _ = flag.flag_contamination(genes, coords, meta, genome_contamination_threshold=15)
            self.assertNotIn('genome contamination', flags.loc[flags.family == 'a', 'reason'].iloc[0])
