import contextlib
import io
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from drakkar.workflow.scripts import pg_split_annotations as split
from drakkar.workflow.scripts import pg_feature_by_class as feature


class AnnotationTablesTest(unittest.TestCase):
    def test_split_and_xz(self):
        index = pd.DataFrame([['g1','A','f1','core','5'], ['g2','A','f2','shell','5'], ['g3','B','f3','cloud','6']], columns=['gene','cluster','family','class','n_genomes'])
        hits = pd.DataFrame([
            ['g1','kegg','K2','two','20','1e-4'], ['g1','kegg','K1','one','20','1e-5'],
            ['g1','pfam','PF2','p2','9','1e-3'], ['g1','pfam','PF1','p1','10','1e-4'],
            ['g1','pfam','PF1','p1','8','1e-4'], ['g1','cazy','GH1','glyco','7','1e-2'],
            ['g1','other','X','other','2','1'], ['g2','','','','',''], ['unknown','pfam','PF0','x','1','1']
        ], columns=['gene','source','annotation_id','annotation','bitscore','evalue'])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            with contextlib.redirect_stderr(io.StringIO()) as stderr:
                split.split_annotations(hits, index, path/'clusters', path/'hits.tsv.xz', path/'families.tsv.xz')
            self.assertIn('unknown', stderr.getvalue())
            output = pd.read_csv(path/'hits.tsv.xz', sep='\t')
            families = pd.read_csv(path/'families.tsv.xz', sep='\t', keep_default_na=False)
            self.assertEqual(len(output), 7)
            self.assertEqual(len(pd.read_csv(path/'clusters/B/annotations.tsv', sep='\t')), 0)
            self.assertEqual(families.loc[0, 'ko'], 'K1')
            self.assertEqual(families.loc[0, 'pfam'], 'PF1;PF2')
            self.assertEqual(families.loc[0, 'cazy'], 'GH1')
            self.assertEqual(families.loc[0, 'n_hits'], 7)
            self.assertEqual(families.loc[0, 'best_source'], 'kegg')
            self.assertFalse(families.loc[1, 'annotated'])
            self.assertEqual(families.loc[2, 'n_hits'], 0)

    def test_real_protein_merge_schema(self):
        root = Path(__file__).resolve().parents[1]
        merge = root / 'drakkar/workflow/scripts/merge_gene_annotations.py'
        fixture = root / 'tests/pg_protein_merge_fixture.tsv'
        genes = [f'HC00165_bin_4871^c_{i}' for i in range(1, 5)]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            if 'def parse_protein_calls(' in merge.read_text():
                def hmmer(model, gene, evalue, score, accession='-'):
                    return (f'{model:<20} {accession:<10} {gene:<12} - {evalue} {score} 0.0 '
                            f'{evalue} {score} 0.0 1.0 1 0 0 1 1 1 1 description\n')
                (path/'genes.faa').write_text(''.join(f'>{g}\nMKT\n' for g in genes))
                (path/'kegg.tsv').write_text(hmmer('K00001', genes[0], '1e-30', '100') + hmmer('K00001', genes[1], '1e-25', '90'))
                (path/'pfam.tsv').write_text(hmmer('FamilyA', genes[0], '1e-20', '80', 'PF00001.2') + hmmer('FamilyB', genes[2], '1e-10', '60', 'PF00002.1'))
                (path/'cutoffs.tsv').write_text('knum\tthreshold\tscore_type\nK00001\t50\tfull\n')
                (path/'hierarchy.json').write_text('{"children": []}')
                merged = path/'merged.tsv'
                subprocess.run([sys.executable, str(merge), '-faa', str(path/'genes.faa'), '-mag', 'TEST', '-kegg', str(path/'kegg.tsv'), '-keggdb', str(path/'hierarchy.json'), '-keggcutoffs', str(path/'cutoffs.tsv'), '-pfam', str(path/'pfam.tsv'), '--sources', 'kegg,pfam', '-o', str(merged)], check=True)
            else:
                merged = fixture
            annotations = split.read_table(merged)
            self.assertEqual(set(annotations['source']), {'prodigal', 'kegg', 'pfam'})
            index = pd.DataFrame([[g, 'A', f'f{i}', 'core' if i < 3 else 'shell', '5'] for i, g in enumerate(genes, 1)], columns=['gene', 'cluster', 'family', 'class', 'n_genomes'])
            split.split_annotations(annotations, index, path/'clusters', path/'hits.tsv', path/'families.tsv')
            hits = split.read_table(path/'hits.tsv')
            families = split.read_table(path/'families.tsv').set_index('gene')
            self.assertEqual(len(hits), 4)
            self.assertEqual(families.loc[genes[0], 'ko'], 'K00001')
            self.assertEqual(families.loc[genes[0], 'ko_name'], 'description')
            self.assertEqual(families.loc[genes[0], 'pfam'], 'PF00001')
            self.assertEqual(families.loc[genes[3], 'annotated'], 'False')
            self.assertEqual(families.loc[genes[3], 'n_hits'], '0')
            result = feature.feature_by_class(hits, index, min_families=1)
            a = result[result['cluster'] == 'A'].set_index('annotation_id')
            self.assertEqual(a.loc['K00001', 'n_core'], 2)
            self.assertEqual(a.loc['PF00002', 'n_shell'], 1)
            self.assertNotIn('', a.index)

    def test_cazy_fallback_order_is_deterministic(self):
        index = pd.DataFrame([['g', 'A', 'f', 'core', '5']], columns=['gene','cluster','family','class','n_genomes'])
        hits = pd.DataFrame([['g','cazy','GH2','two','','1e-8'], ['g','cazy','GH1','one','','1e-9']], columns=['gene','source','annotation_id','annotation','bitscore','evalue'])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            for i, table in enumerate((hits, hits.iloc[::-1])):
                split.split_annotations(table, index, path/str(i), path/f'h{i}.tsv', path/f'f{i}.tsv')
            first = split.read_table(path/'f0.tsv')
            pd.testing.assert_frame_equal(first, split.read_table(path/'f1.tsv'))
            self.assertEqual(first.loc[0, 'cazy'], 'GH1;GH2')
            self.assertEqual(first.loc[0, 'best_source'], 'cazy')

    def test_rank_priority_stale_and_validation(self):
        index = pd.DataFrame([['g', 'A', 'f', 'core', '5']], columns=['gene','cluster','family','class','n_genomes'])
        hits = pd.DataFrame([
            ['g','kegg','KA','a','300','1e-10','False','2','10'],
            ['g','kegg','KB','b','200','1e-10','True','1','100'],
            ['g','pfam','PF','p','999','1e-20','True','1','999']],
            columns=['gene','source','annotation_id','annotation','bitscore','evalue','is_primary','hit_rank','rank_score'])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            (path/'clusters/old').mkdir(parents=True)
            (path/'clusters/old/annotations.tsv').write_text('stale')
            split.split_annotations(hits, index, path/'clusters', path/'hits', path/'families')
            row = split.read_table(path/'families').iloc[0]
            self.assertEqual((row['ko'], row['best_source']), ('KB', 'kegg'))
            self.assertFalse((path/'clusters/old/annotations.tsv').exists())
            index.loc[0, 'cluster'] = '../bad'
            with self.assertRaisesRegex(ValueError, 'Invalid cluster'):
                split.split_annotations(hits, index, path/'clusters', path/'hits', path/'families')

    def test_unknown_warning_is_truncated(self):
        index = pd.DataFrame(columns=['gene','cluster','family','class','n_genomes'])
        hits = pd.DataFrame([[f'unknown{i:02}', 'pfam', 'PF', 'name', '1', '1'] for i in range(12)], columns=['gene','source','annotation_id','annotation','bitscore','evalue'])
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stderr(io.StringIO()) as stderr:
            path = Path(tmp)
            split.split_annotations(hits, index, path/'clusters', path/'hits', path/'families')
            self.assertIn('12 genes', stderr.getvalue())
            self.assertIn('unknown09', stderr.getvalue())
            self.assertNotIn('unknown10', stderr.getvalue())

    def test_pooled_option(self):
        index = pd.DataFrame([['g','A','f','core','5']], columns=['gene','cluster','family','class','n_genomes'])
        hits = pd.DataFrame([['A','f','core','pfam','PF','name']], columns=['cluster','family','class','source','annotation_id','annotation'])
        self.assertIn('__pooled__', set(feature.feature_by_class(hits, index, 1).cluster))
        self.assertNotIn('__pooled__', set(feature.feature_by_class(hits, index, 1, pooled=False).cluster))

    def test_exact_and_bh(self):
        self.assertAlmostEqual(feature.fisher_tail(3, 0, 0, 3), 0.05)
        self.assertAlmostEqual(feature.fisher_two_sided(3, 0, 0, 3), 0.1)
        self.assertAlmostEqual(feature.fisher_two_sided(1, 1, 1, 1), 1.0)
        for a in range(4):
            for b in range(4):
                for c in range(4):
                    for d in range(4):
                        n, k, draws = a+b+c+d, a+c, a+b
                        expected = sum(math.comb(k, x)*math.comb(n-k, draws-x) for x in range(a, min(k, draws)+1) if 0 <= draws-x <= n-k)/math.comb(n, draws)
                        self.assertAlmostEqual(feature.fisher_tail(a,b,c,d), expected)
                        weights = [math.comb(k, x)*math.comb(n-k, draws-x) for x in range(max(0, draws-(n-k)), min(k, draws)+1)]
                        observed = math.comb(k, a)*math.comb(n-k, draws-a)
                        expected_two = sum(w for w in weights if w <= observed * (1 + 1e-7))/math.comb(n, draws)
                        self.assertAlmostEqual(feature.fisher_two_sided(a,b,c,d), expected_two)
        self.assertEqual(feature.benjamini_hochberg([.01, .04, .03, .002]), [.02, .04, .04, .008])

    def test_enrichment_and_empty(self):
        index = pd.DataFrame([['g'+str(i), 'A', 'f'+str(i), 'core' if i < 10 else 'shell', '5'] for i in range(20)], columns=['gene','cluster','family','class','n_genomes'])
        hits = pd.DataFrame([['A', 'f'+str(i), 'core' if i < 10 else 'shell', 'pfam', 'PFcore' if i < 10 else 'PFshell', 'name'] for i in range(20)], columns=['cluster','family','class','source','annotation_id','annotation'])
        result = feature.feature_by_class(hits, index)
        a = result[result.cluster == 'A'].set_index('annotation_id')
        self.assertEqual(a.loc['PFcore', 'direction'], 'core')
        self.assertEqual(a.loc['PFshell', 'direction'], 'accessory')
        self.assertAlmostEqual(a.loc['PFshell', 'p_value'], 2/184756)
        self.assertAlmostEqual(a.loc['PFshell', 'p_accessory'], 1/184756)
        self.assertAlmostEqual(a.loc['PFcore', 'p_core'], 1/184756)
        self.assertEqual(a.loc['PFshell', 'n_shell'], 10)
        self.assertTrue(feature.feature_by_class(hits.iloc[:0], index.iloc[:0]).empty)
        with tempfile.TemporaryDirectory() as tmp:
            split.split_annotations(pd.DataFrame(columns=['gene','source','annotation_id','annotation','bitscore','evalue']), index.iloc[:0], Path(tmp)/'clusters', Path(tmp)/'hits.xz', Path(tmp)/'families.xz')
            self.assertTrue(pd.read_csv(Path(tmp)/'families.xz', sep='\t').empty)


if __name__ == '__main__':
    unittest.main()
