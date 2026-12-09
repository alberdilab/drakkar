import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / 'drakkar/workflow'


class WorkflowTest(unittest.TestCase):
    def test_rules_and_targets(self):
        workflow = (ROOT/'rules/profiling_pangenomes.smk').read_text()
        snake = (ROOT/'Snakefile').read_text()
        for name in ('pg_prodigal', 'pg_clusters', 'pg_families_batch', 'pg_aggregate'):
            self.assertRegex(workflow, rf'(?:rule|checkpoint) {name}:')
        self.assertIn('"genomes" in PROFILING_TYPE or "pangenomes" in PROFILING_TYPE', snake)
        self.assertIn('families.tsv.xz', snake)
        self.assertNotIn('profiling_pangenomes/final/final.tsv', snake)
        self.assertNotRegex(workflow, r'=\{[A-Z_]+\}')
        self.assertTrue((ROOT/'envs/pangenome.yaml').exists())
        self.assertIn('env11.txt', (ROOT/'rules/environments.smk').read_text())

    def test_no_duplicate_rule_names(self):
        names = []
        for path in [ROOT/'Snakefile', *(ROOT/'rules').glob('*.smk')]:
            # Different top-level workflows can each define their own all rule.
            names.extend(n for n in re.findall(r'^\s*(?:rule|checkpoint)\s+(\w+)\s*:', path.read_text(), re.M) if n != 'all')
        pg_names = [name for name in names if name.startswith('pg_')]
        self.assertEqual(len(pg_names), len(set(pg_names)))
