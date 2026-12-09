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

    def test_checkpoint_writers_use_unix_newlines(self):
        workflow = (ROOT/'rules/profiling_pangenomes.smk').read_text()
        block = workflow.split('checkpoint pg_clusters:', 1)[1].split('rule pg_families_batch:', 1)[0]
        self.assertEqual(block.count("lineterminator='\\n'"), 2)

    def test_no_duplicate_rule_names(self):
        names = []
        for path in [ROOT/'Snakefile', *(ROOT/'rules').glob('*.smk')]:
            # Different top-level workflows can each define their own all rule.
            names.extend(n for n in re.findall(r'^\s*(?:rule|checkpoint)\s+(\w+)\s*:', path.read_text(), re.M) if n != 'all')
        pg_names = [name for name in names if name.startswith('pg_')]
        self.assertEqual(len(pg_names), len(set(pg_names)))

    def test_shells_do_not_look_up_checkpoint_inputs_by_name(self):
        # In a Slurm job's own Snakemake process the checkpoint-dependent inputs
        # are still unresolved (<TBD>) and named lookups misresolved: the batch
        # job received clusters.tsv for --batches. Shell blocks must use params.
        workflow = (ROOT/'rules/profiling_pangenomes.smk').read_text()
        for name in ('pg_families_batch', 'pg_aggregate'):
            block = re.search(rf'^rule {name}:.*?(?=^rule |\Z)', workflow, re.M | re.S).group(0)
            shell = block.split('shell:', 1)[1]
            self.assertNotRegex(shell, r'\{input\.')
            self.assertNotIn('input.metadata', block)
        self.assertIn('--batches {params.batches_table:q}', workflow)

    def test_annotation_resources(self):
        workflow = (ROOT/'rules/profiling_pangenomes.smk').read_text()
        for source in ('kegg', 'pfam', 'cazy'):
            block = re.search(rf'^\s*rule pg_annotate_{source}:.*?(?=^\s*(?:rule|checkpoint) \w+:|\Z)', workflow, re.M | re.S).group(0)
            self.assertNotIn('input.size_mb * 1024', block)
            self.assertIn('/ threads', block)
        self.assertIn('--batches-table {params.batches_table:q}', workflow)
        self.assertIn("trap 'rm -rf \"$tmp\"' EXIT".replace('\\"', '"'), workflow)

    def test_annotation_rules_and_guards(self):
        workflow = (ROOT/'rules/profiling_pangenomes.smk').read_text()
        snake = (ROOT/'Snakefile').read_text()
        names = ('pg_reps_faa', 'pg_annotate_kegg', 'pg_annotate_pfam',
                 'pg_annotate_cazy', 'pg_annotate_merge', 'pg_annotate_split')
        for name in names:
            match = re.search(rf'^\s*rule {name}:.*?(?=^\s*(?:rule|checkpoint) \w+:|\Z)', workflow, re.M | re.S)
            self.assertIsNotNone(match, name)
            self.assertNotRegex(match.group(0).split('shell:', 1)[1], r'\{input\.')
        self.assertNotRegex(workflow, r'=\{[A-Z_]+\}')
        self.assertNotRegex(workflow, r'\b(?:MAGS_TO_FILES|mags)\b')
        guard = workflow.index('if PG_ANNOTATE:')
        for token in ('import importlib.util', 'database_artifact_path', 'config["KEGG_DB"]',
                      'config["PFAM_DB"]', 'config["CAZY_DB"]'):
            self.assertGreater(workflow.index(token), guard)
        for source in ('kegg', 'pfam', 'cazy'):
            self.assertIn(f'if "{source}" in PG_ANNOTATE:', workflow)
        profiling = snake.split('if WORKFLOW == "profiling":', 1)[1].split('if WORKFLOW == "dereplicating":', 1)[0]
        target = next(line for line in profiling.splitlines() if 'family_annotations.tsv.xz' in line)
        for name in ('family_functions.tsv.xz', 'feature_by_class.tsv', '"pangenomes" in PROFILING_TYPE', 'PANGENOME_ANNOTATE'):
            self.assertIn(name, target)
