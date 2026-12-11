import contextlib
import io
import lzma
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

SCRIPTS = Path(__file__).resolve().parents[1] / 'drakkar/workflow/scripts'
sys.path.insert(0, str(SCRIPTS))
import pg_collect_genes as collect
import pg_make_catalogue as catalogue


class CatalogueTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.put('batches.tsv', 'batch\tclusters\n1\tC1_0,C2\n')
        self.put('clusters.tsv', 'cluster\tn_genomes\tgenomes\nC1_0\t1\ta\nC2\t1\tb\nC12_3_4\t1\tc\n')
        self.put('clusters/C1_0/genes.tsv', 'gene\tgenome\tfamily\na^x_1\ta\tF1\na^x_2\ta\tF1\n')
        self.put('clusters/C2/genes.tsv', 'gene\tgenome\tfamily\nb^x_1\tb\tF2\n')
        self.put('clusters/C1_0/families.tsv', 'family\tclass\tcorrected_frequency\tn_genomes\nF1\tcore\t1.0\t5\n')
        self.put('clusters/C2/families.tsv', 'family\tclass\tcorrected_frequency\tn_genomes\nF2\tsoft\t0.8\t4\n')
        self.put('prodigal/a.fna', '>a^x_1 # annotation\nACGT\n>a^x_2 # annotation\nACGA\n')
        self.put('prodigal/b.fna', '>b^x_1\nTTTT\n')
        self.put('mm.tsv', 'a^x_1\ta^x_1\na^x_1\ta^x_2\nb^x_1\tb^x_1\n')
        self.put('cdb.csv', 'genome,secondary_cluster,primary_cluster\na.fa,1_0,1\nb.fa,2,2\nc.fa,12.3_4,12\n')
        self.put('wdb.csv', 'genome,cluster,score\na.fa,1_0,1\nb.fa,2,1\nc.fa,12.3_4,1\n')
        self.put('genomes.fna', '>a^0\nAAAA\n>c^0\nCCCC\n')

    def put(self, path, text):
        path = self.root / path
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)

    def collect(self):
        collect.collect_genes(self.root / 'clusters', self.root / 'batches.tsv', self.root / 'prodigal', self.root / 'genes.fna')

    def make(self, decoys='all'):
        paths = [self.root / p for p in ('genes.fna', 'mm.tsv', 'clusters', 'batches.tsv', 'genomes.fna', 'wdb.csv', 'clusters.tsv', 'cdb.csv', 'out.fna', 'map.tsv', 'members.tsv.xz', 'decoys.tsv')]
        if decoys == 'none':
            for index in (4, 5, 6, 7):
                paths[index] = self.root / 'absent'
        catalogue.make_catalogue(*paths, decoys=decoys)

    def test_genome_stem_and_reserved_name(self):
        self.assertEqual([catalogue.genome_stem(x) for x in ('X.FA', 'X.fa', 'X.fna', 'X.fasta', 'X.fa.fna')], ['X.FA', 'X', 'X', 'X', 'X.fa'])
        self.put('clusters/C1_0/genes.tsv', 'gene\tgenome\tfamily\ndecoy^x\tdecoy\tF1\n')
        with self.assertRaisesRegex(ValueError, 'Invalid genome name: decoy'):
            self.collect()

    def test_catalogue_and_determinism(self):
        self.collect()
        self.make()
        self.assertEqual((self.root / 'out.fna').read_text(), '>a^x_1\nACGT\n>b^x_1\nTTTT\n>decoy^c^0\nCCCC\n')
        self.assertEqual((self.root / 'map.tsv').read_text(), 'gene\tcluster\tfamily\tclass\tlength\tn_members\tcorrected_frequency\tn_genomes\na^x_1\tC1_0\tF1\tcore\t4\t2\t1.0\t5\nb^x_1\tC2\tF2\tsoft\t4\t1\t0.8\t4\n')
        with lzma.open(self.root / 'members.tsv.xz', 'rt') as stream:
            self.assertEqual(stream.read(), 'member\trepresentative\na^x_1\ta^x_1\na^x_2\ta^x_1\nb^x_1\tb^x_1\n')
        self.assertIn('decoy^c^0\tc\tC12_3_4\t4\t12', (self.root / 'decoys.tsv').read_text())
        before = [(self.root / p).read_bytes() for p in ('out.fna', 'map.tsv', 'members.tsv.xz', 'decoys.tsv')]
        self.make()
        self.assertEqual(before, [(self.root / p).read_bytes() for p in ('out.fna', 'map.tsv', 'members.tsv.xz', 'decoys.tsv')])

    def test_errors(self):
        self.put('prodigal/a.fna', '>a^x_1\nACGT\n')
        with self.assertRaisesRegex(ValueError, 'Missing gene a\\^x_2.*C1_0'):
            self.collect()
        self.put('clusters/C2/genes.tsv', 'gene\tgenome\tfamily\na^x_1\ta\tF2\n')
        with self.assertRaisesRegex(ValueError, 'Duplicate gene'):
            self.collect()
        self.put('batches.tsv', 'batch\tclusters\n1\t../bad\n')
        with self.assertRaisesRegex(ValueError, 'Invalid cluster'):
            self.collect()
        self.put('batches.tsv', 'batch\tclusters\n1\tC1_0\n')
        self.put('clusters/C1_0/genes.tsv', 'gene\tgenome\tfamily\nx\t../bad\tF1\n')
        with self.assertRaisesRegex(ValueError, 'Invalid genome'):
            self.collect()
        self.put('batches.tsv', 'batch\tclusters\n1\tCmissing\n')
        with self.assertRaisesRegex(ValueError, 'Missing genes.tsv.*Cmissing'):
            self.collect()

    def test_groups_split_by_family(self):
        self.put('clusters/C2/genes.tsv', 'gene\tgenome\tfamily\nb^x_1\tb\tF2\nb^x_2\tb\tF2\nb^x_3\tb\tF2\n')
        self.put('prodigal/b.fna', '>b^x_1\nTT\n>b^x_2\nTTTTTT\n>b^x_3\nAAAAAA\n')
        self.put('mm.tsv', 'a^x_1\ta^x_1\na^x_1\ta^x_2\na^x_1\tb^x_1\na^x_1\tb^x_2\na^x_1\tb^x_3\n')
        self.collect()
        self.make()
        self.assertEqual((self.root / 'out.fna').read_text(), '>a^x_1\nACGT\n>b^x_2\nTTTTTT\n>decoy^c^0\nCCCC\n')
        self.assertEqual((self.root / 'map.tsv').read_text(), 'gene\tcluster\tfamily\tclass\tlength\tn_members\tcorrected_frequency\tn_genomes\na^x_1\tC1_0\tF1\tcore\t4\t2\t1.0\t5\nb^x_2\tC2\tF2\tsoft\t6\t3\t0.8\t4\n')
        with lzma.open(self.root / 'members.tsv.xz', 'rt') as stream:
            self.assertEqual(stream.read(), 'member\trepresentative\na^x_1\ta^x_1\na^x_2\ta^x_1\nb^x_1\tb^x_2\nb^x_2\tb^x_2\nb^x_3\tb^x_2\n')

    def test_no_decoys(self):
        self.collect()
        self.make(decoys='none')
        self.assertEqual((self.root / 'out.fna').read_text(), '>a^x_1\nACGT\n>b^x_1\nTTTT\n')
        self.assertEqual((self.root / 'decoys.tsv').read_text(), 'decoy_contig\tgenome\tcluster\tlength\tprimary_cluster\n')

    def test_decoy_modes_select_only_relatives(self):
        self.put('clusters.tsv', 'cluster\tn_genomes\tgenomes\nC1_0\t1\ta\nC1_1\t1\td\nC1_2\t1\te\nC12_3_4\t1\tc\nC2\t1\tb\n')
        self.put('cdb.csv', 'genome,secondary_cluster,primary_cluster\na.fa,1_0,1\nb.fa,2,3\nc.fa,12.3_4,2\nd.fa,1_1,1\ne.fa,1_2,1\n')
        self.put('wdb.csv', 'genome,cluster,score\na.fa,1_0,1\nb.fa,2,1\nc.fa,12.3_4,1\nd.fa,1_1,1\ne.fa,1_2,1\n')
        self.put('genomes.fna', '>a^0\nAAAA\n>b^0\nBBBB\n>c^0\nCCCC\n>d^0\nDDDD\n>e^0\nEEEE\n')
        self.collect()
        expected = {'related': {'d', 'e'}, 'all': {'c', 'd', 'e'}, 'none': set()}
        for mode, genomes in expected.items():
            with self.subTest(mode=mode), contextlib.redirect_stderr(io.StringIO()) as error:
                self.make(decoys=mode)
                lines = (self.root / 'decoys.tsv').read_text().splitlines()
                self.assertEqual({line.split('\t')[1] for line in lines[1:]}, genomes)
                self.assertNotIn('decoy^a^0', (self.root / 'out.fna').read_text())
                self.assertNotIn('decoy^b^0', (self.root / 'out.fna').read_text())
                if mode != 'none':
                    self.assertIn('Pangenome primary clusters: 2; related decoys: 2 genomes, 8 bp; all decoys: 3 genomes, 12 bp', error.getvalue())
        with self.assertRaisesRegex(ValueError, 'Invalid decoy mode'):
            self.make(decoys='invalid')
        with patch.object(sys, 'argv', ['pg_make_catalogue.py', '--decoys', 'invalid']), contextlib.redirect_stderr(io.StringIO()) as error, self.assertRaises(SystemExit):
            catalogue.main()
        self.assertIn('invalid choice', error.getvalue())

    def test_missing_winner(self):
        self.collect()
        self.put('wdb.csv', 'genome,cluster,score\na.fa,1_0,1\n')
        with self.assertRaisesRegex(ValueError, 'No winner for cluster C12_3_4'):
            self.make()

    def test_empty_and_names(self):
        self.put('batches.tsv', 'batch\tclusters\n')
        self.collect()
        self.assertEqual((self.root / 'genes.fna').read_text(), '')
        self.assertEqual(catalogue.cluster_name('1_0'), 'C1_0')
        self.assertEqual(catalogue.cluster_name('12.3_4'), 'C12_3_4')


if __name__ == '__main__':
    unittest.main()
