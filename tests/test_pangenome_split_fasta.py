import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / 'drakkar/workflow/scripts/pg_split_fasta.py'


class SplitFastaTest(unittest.TestCase):
    def run_split(self, data, count):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            fasta = root / 'input.faa'
            fasta.write_bytes(data)
            result = subprocess.run([sys.executable, str(SCRIPT), '--fasta', str(fasta),
                                     '--chunks', str(count), '--out-prefix', str(root / 'part.'),
                                     '--out-suffix', '.faa'], capture_output=True)
            outputs = sorted(root.glob('part.*.faa'))
            return result, [path.read_bytes() for path in outputs]

    def test_round_robin_preserves_records_and_is_deterministic(self):
        records = [b'>a description\r\nAA\r\nBB\r\n', b'>b\n', b'>c\nC C\n',
                   b'>d\nDD\n', b'>e\nE']
        data = b''.join(records)
        result, parts = self.run_split(data, 3)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(parts, [records[0] + records[3], records[1] + records[4], records[2]])
        self.assertEqual(sorted(b'>' + record for record in b''.join(parts).split(b'>') if record), sorted(records))
        self.assertEqual(parts, self.run_split(data, 3)[1])

    def test_more_chunks_than_records(self):
        result, parts = self.run_split(b'>a\nA\n>b\nB\n', 4)
        self.assertEqual(result.returncode, 0)
        self.assertEqual(parts, [b'>a\nA\n', b'>b\nB\n', b'', b''])

    def test_empty_fasta(self):
        result, parts = self.run_split(b'', 3)
        self.assertEqual(result.returncode, 0)
        self.assertEqual(parts, [b'', b'', b''])

    def test_blank_lines_before_first_header(self):
        result, parts = self.run_split(b'\n \t\r\n>a\nAA\n', 2)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(parts, [b'>a\nAA\n', b''])
        result, parts = self.run_split(b'\nnot a header\n>a\nAA\n', 2)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(b'FASTA data encountered before first header', result.stderr)
        self.assertEqual(parts, [])

    def test_invalid_chunk_count(self):
        for count in (0, -1, 1001):
            result, parts = self.run_split(b'>a\nA\n', count)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(b'--chunks must be between 1 and 1000', result.stderr)
            self.assertEqual(parts, [])


if __name__ == '__main__':
    unittest.main()
