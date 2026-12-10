import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

try:
    from Bio import SearchIO
except ImportError:
    SearchIO = None

ROOT = Path(__file__).resolve().parents[1]
CONCAT = ROOT / 'drakkar/workflow/scripts/pg_concat_tblout.py'
MERGE = ROOT / 'drakkar/workflow/scripts/merge_gene_annotations.py'
HEADER = (
    '#                                                               --- full sequence ---- --- best 1 domain ---- --- domain number estimation ----\n'
    '# target name  accession  query name  accession   E-value  score  bias   E-value  score  bias   exp reg clu  ov env dom rep inc description of target\n'
    '#------------------- ---------- -------------------- ---------- --------- ------ ----- --------- ------ -----   --- --- --- --- --- --- --- --- ---------------------\n'
)
FOOTER = (
    '#\n# Program:         hmmscan\n# Version:         3.3.2 (Nov 2020)\n'
    '# Pipeline mode:   SCAN\n# Query file:      chunk_000.faa\n# Target file:     db\n'
    '# Option settings: hmmscan ...\n# Current dir:     /x\n'
    '# Date:            Wed Dec  9 11:50:00 2026\n# [ok]\n'
)


def row(gene):
    return f'FamilyA PF00001.1 {gene} - 1e-30 100.0 0.0 1e-30 100.0 0.0 1.0 1 0 0 1 1 1 1 model description\n'


def parse(path):
    with path.open() as handle:
        return list(SearchIO.parse(handle, 'hmmer3-tab'))


class ConcatTbloutTests(unittest.TestCase):
    def run_concat(self, output, *chunks):
        subprocess.run([sys.executable, str(CONCAT), '--out', str(output), *map(str, chunks)], check=True)

    def test_concat_and_downstream_merge(self):
        if SearchIO is None:
            self.skipTest('Biopython is required to test hmmer3-tab parsing')
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            chunks = [root / f'{i}.tsv' for i in range(4)]
            chunks[0].write_text(HEADER + row('gene1') + FOOTER)
            chunks[1].write_text(HEADER + FOOTER.replace('chunk_000', 'chunk_001'))
            chunks[2].write_text(HEADER + row('gene2') + row('gene3') + FOOTER.replace('chunk_000', 'chunk_002'))
            chunks[3].write_text('')
            out = root / 'combined.tsv'
            self.run_concat(out, *chunks)
            self.assertEqual(out.read_text(), HEADER + row('gene1') + row('gene2') + row('gene3') + FOOTER.replace('chunk_000', 'chunk_002'))
            parts = [result for chunk in chunks[:3] for result in parse(chunk)]
            combined = parse(out)
            self.assertEqual((len(combined), sum(len(q) for q in combined)), (len(parts), sum(len(q) for q in parts)))
            plain = root / 'plain.tsv'
            plain.write_bytes(b''.join(chunk.read_bytes() for chunk in chunks))
            self.assertEqual([q.id for q in parse(plain)], ['gene1'])
            self.assertEqual([q.id for q in combined], ['gene1', 'gene2', 'gene3'])
            faa = root / 'genes.faa'
            faa.write_text(''.join(f'>gene{i}\nMKT\n' for i in range(1, 4)))
            qc = root / 'qc.json'
            subprocess.run([sys.executable, str(MERGE), '-faa', str(faa), '--mag', 'MAG', '-pfam', str(out), '--sources', 'pfam', '-o', str(root / 'out.tsv'), '--qc-output', str(qc)], check=True, capture_output=True, text=True)
            sources = json.loads(qc.read_text())['sources']
            self.assertEqual(next(source for source in sources if source['source'] == 'pfam')['reported_records'], 3)

    def test_empty_and_hitless_chunks(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            empty = root / 'empty'
            empty.write_bytes(b'')
            hitless = root / 'hitless'
            hitless.write_text(HEADER + FOOTER)
            hit = root / 'hit'
            hit.write_text(HEADER + row('gene1') + FOOTER)
            out = root / 'out'
            self.run_concat(out, empty, empty)
            self.assertEqual(out.read_bytes(), b'')
            self.run_concat(out, hitless, hit, hitless, empty)
            self.assertEqual(out.read_text(), HEADER + row('gene1') + FOOTER)
            self.run_concat(out, hitless)
            self.assertEqual(out.read_text(), HEADER + FOOTER)

    def test_missing_newlines_and_footers(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            first, second, out = (root / name for name in ('first', 'second', 'out'))
            first.write_text(HEADER + row('gene1').rstrip('\n'))
            second.write_text(HEADER + row('gene2') + FOOTER)
            self.run_concat(out, first, second)
            self.assertEqual(out.read_text(), HEADER + row('gene1') + row('gene2') + FOOTER)

            first.write_text(HEADER + row('gene1') + FOOTER.rstrip('\n'))
            second.write_text(HEADER + row('gene2'))
            self.run_concat(out, first, second)
            self.assertEqual(out.read_text(), HEADER + row('gene1') + row('gene2') + FOOTER)

            first.write_text(HEADER + row('gene1'))
            self.run_concat(out, first, second)
            self.assertEqual(out.read_text(), HEADER + row('gene1') + row('gene2'))


if __name__ == '__main__':
    unittest.main()
