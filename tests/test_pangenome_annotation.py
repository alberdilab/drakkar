import importlib.util
from pathlib import Path
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / 'drakkar/workflow/scripts/pg_representatives.py'
spec = importlib.util.spec_from_file_location('pg_representatives', SCRIPT)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class RepresentativeTests(unittest.TestCase):
    def test_collection_and_determinism(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / 'proteins').mkdir()
            (root / 'proteins/g.faa').write_text('>g^c_a_1 description\nMA*\n>g^c_a_2\n' + 'C' * 81 + '*\n')
            for cluster, gene in [('z', 'g^c_a_2'), ('a', 'g^c_a_1')]:
                path = root / 'clusters' / cluster
                path.mkdir(parents=True)
                (path / 'families.tsv').write_text('family\trepresentative\tclass\tn_genomes\nf1\t' + gene + '\tcore\t2\n')
            args = (root / 'clusters', root / 'proteins', root / 'out.faa', root / 'index.tsv')
            module.collect_representatives(*args)
            first = (args[2].read_text(), args[3].read_text())
            self.assertEqual(first[0], '>g^c_a_1\nMA\n>g^c_a_2\n' + 'C' * 80 + '\nC\n')
            self.assertIn('g^c_a_1\ta\tf1\tcore\t2', first[1])
            module.collect_representatives(*args)
            self.assertEqual(first, (args[2].read_text(), args[3].read_text()))
            (root / 'clusters/z/families.tsv').write_text('family\trepresentative\nf2\tg^c_a_1\n')
            with self.assertRaisesRegex(ValueError, 'Duplicate.*cluster z.*family f2.*g\\^c_a_1'):
                module.collect_representatives(*args)
            (root / 'clusters/z/families.tsv').write_text('family\trepresentative\nf2\tg^missing\n')
            with self.assertRaisesRegex(ValueError, 'Missing.*cluster z.*family f2.*g\\^missing'):
                module.collect_representatives(*args)

    def test_batches_and_names(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root/'clusters/a').mkdir(parents=True)
            (root/'clusters/a/families.tsv').write_text('family\trepresentative\nf\tg^x\n')
            (root/'g.faa').write_text('>unused\nLOTS\n>g^x\nMA\n')
            table = root/'batches.tsv'
            table.write_text('batch\tclusters\nb1\ta\n')
            args = (root/'clusters', root, root/'out', root/'index')
            module.collect_representatives(*args, batches_table=table)
            self.assertEqual((root/'out').read_text(), '>g^x\nMA\n')
            table.write_text('batch\tclusters\nb1\tmissing\n')
            with self.assertRaisesRegex(ValueError, 'Missing families.tsv'):
                module.collect_representatives(*args, batches_table=table)
            table.write_text('batch\tclusters\nb1\t../escape\n')
            with self.assertRaisesRegex(ValueError, 'Invalid cluster'):
                module.collect_representatives(*args, batches_table=table)
            table.write_text('batch\tclusters\nb1\ta\n')
            (root/'clusters/a/families.tsv').write_text('family\trepresentative\nf\t../g^x\n')
            with self.assertRaisesRegex(ValueError, 'Invalid genome'):
                module.collect_representatives(*args, batches_table=table)

    def test_empty(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            module.collect_representatives(root / 'clusters', root, root / 'out', root / 'index')
            self.assertEqual((root / 'out').read_text(), '')
            self.assertEqual((root / 'index').read_text(), 'gene\tcluster\tfamily\tclass\tn_genomes\n')
