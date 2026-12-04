import os
import stat
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RUNNER = ROOT / "drakkar/workflow/scripts/run_amrfinder.py"

# Stand-in for amrfinder: one table row per protein whose ordinal is 1, with the
# header amrfinder prints for --print_node. It logs each call to $FAKE_LOG.
FAKE_AMRFINDER = """#!/usr/bin/env python3
import os, sys
args = sys.argv[1:]
value = lambda flag: args[args.index(flag) + 1]
with open(os.environ["FAKE_LOG"], "a") as log:
    log.write(" ".join(args) + "\\n")
if os.environ.get("FAKE_FAIL"):
    sys.exit(3)
header = ["Protein id", "Contig id", "Hierarchy node"] if "--print_node" in args else ["Protein id", "Contig id"]
rows = []
with open(value("--protein")) as handle:
    for line in handle:
        if line.startswith(">"):
            pid = line[1:].split()[0]
            if pid.endswith("_1"):
                rows.append([pid, pid.rsplit("_", 1)[0], "node"][: len(header)])
# the GFF and nucleotide inputs must cover exactly this chunk's contigs
contigs = {row[1] for row in rows}
gff = {l.split("\\t")[0] for l in open(value("--gff")) if not l.startswith("#") and l.strip()}
fna = {l[1:].split()[0] for l in open(value("--nucleotide")) if l.startswith(">")}
assert gff <= fna and contigs <= fna, (gff, fna, contigs)
with open(value("--output"), "w") as out:
    out.write("\\t".join(header) + "\\n")
    for row in rows:
        out.write("\\t".join(row) + "\\n")
"""


def build_inputs(directory, contig_proteins):
    fna, faa, gff = [], [], ["##gff-version 3"]
    for contig, count in contig_proteins.items():
        fna.append(f">{contig} len=100\nACGT\n")
        for ordinal in range(1, count + 1):
            faa.append(f">{contig}_{ordinal} # 1 # 9 # 1 # ID=x\nMKV\n")
            gff.append("\t".join([contig, "Prodigal", "CDS", "1", "9", ".", "+", "0", f"ID={contig}_{ordinal}"]))
    (directory / "a.fna").write_text("".join(fna))
    (directory / "a.faa").write_text("".join(faa))
    (directory / "a.gff").write_text("\n".join(gff) + "\n")


class RunAmrfinderTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self._tmp.name)
        self.addCleanup(self._tmp.cleanup)
        bin_dir = self.dir / "bin"
        bin_dir.mkdir()
        fake = bin_dir / "amrfinder"
        fake.write_text(FAKE_AMRFINDER)
        fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
        self.env = {**os.environ, "PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}",
                    "FAKE_LOG": str(self.dir / "calls.log")}
        # five contigs of 3 proteins each, plus one without proteins
        build_inputs(self.dir, {"c1": 3, "c2": 3, "c0": 0, "c3": 3, "c4": 3, "c5": 3})

    def run_runner(self, threshold, chunk, output, extra=("--print_node", "--name", "A"), env=None):
        return subprocess.run(
            [sys.executable, "-I", str(RUNNER),
             "--nucleotide", str(self.dir / "a.fna"), "--protein", str(self.dir / "a.faa"),
             "--gff", str(self.dir / "a.gff"), "--output", str(output),
             "--chunk-threshold", str(threshold), "--chunk-proteins", str(chunk),
             "--", *extra],
            capture_output=True, text=True, env=env or self.env,
        )

    def calls(self):
        return (self.dir / "calls.log").read_text().splitlines()

    def test_small_input_runs_amrfinder_once_on_the_original_files(self):
        output = self.dir / "out.tsv"
        result = self.run_runner(threshold=100, chunk=6, output=output)

        self.assertEqual(result.returncode, 0, result.stderr)
        calls = self.calls()
        self.assertEqual(len(calls), 1)
        self.assertIn(f"--nucleotide {self.dir / 'a.fna'}", calls[0])
        self.assertIn(f"--protein {self.dir / 'a.faa'}", calls[0])
        self.assertIn("--print_node --name A", calls[0])
        self.assertEqual(len(output.read_text().splitlines()), 1 + 5)

    def test_large_input_is_chunked_by_contig_and_merged_without_duplicate_headers(self):
        whole = self.dir / "whole.tsv"
        self.run_runner(threshold=100, chunk=6, output=whole)
        (self.dir / "calls.log").unlink()

        chunked = self.dir / "chunked.tsv"
        result = self.run_runner(threshold=10, chunk=6, output=chunked)

        self.assertEqual(result.returncode, 0, result.stderr)
        # 15 proteins at <=6 per chunk: {c1,c2,c0}, {c3,c4}, {c5}
        self.assertEqual(len(self.calls()), 3)
        lines = chunked.read_text().splitlines()
        self.assertEqual(lines, whole.read_text().splitlines())
        self.assertEqual(lines[0], "Protein id\tContig id\tHierarchy node")
        self.assertEqual(sum(1 for line in lines if line.startswith("Protein id")), 1)
        self.assertTrue(all(len(line.split("\t")) == 3 for line in lines))
        self.assertEqual([p.name for p in self.dir.iterdir() if p.name.startswith(".")], [])

    def test_contigs_are_never_split_across_chunks(self):
        build_inputs(self.dir, {"big": 10, "small": 2})
        output = self.dir / "out.tsv"
        result = self.run_runner(threshold=5, chunk=4, output=output)

        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(len(self.calls()), 2)
        self.assertEqual(len(output.read_text().splitlines()), 1 + 2)

    def test_amrfinder_failure_fails_the_run_and_leaves_no_output_or_chunks(self):
        output = self.dir / "out.tsv"
        result = self.run_runner(threshold=10, chunk=6, output=output, env={**self.env, "FAKE_FAIL": "1"})

        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(output.exists())
        self.assertEqual([p.name for p in self.dir.iterdir() if p.name.startswith(".")], [])

    def test_plan_only_runs_nothing(self):
        result = subprocess.run(
            [sys.executable, "-I", str(RUNNER), "--nucleotide", str(self.dir / "a.fna"),
             "--protein", str(self.dir / "a.faa"), "--gff", str(self.dir / "a.gff"),
             "--output", str(self.dir / "o.tsv"), "--chunk-threshold", "10",
             "--chunk-proteins", "6", "--plan-only"],
            capture_output=True, text=True, env=self.env,
        )

        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("3 contig chunks", result.stderr)
        self.assertFalse((self.dir / "calls.log").exists())


if __name__ == "__main__":
    unittest.main()
