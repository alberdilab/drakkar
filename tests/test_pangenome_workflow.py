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
            block = re.search(rf'^rule {name}:.*?(?=^rule |^PG_PROFILE =|\Z)', workflow, re.M | re.S).group(0)
            shell = block.split('shell:', 1)[1]
            self.assertNotRegex(shell, r'\{input\.')
            self.assertNotIn('input.metadata', block)
        self.assertIn('--batches {params.batches_table:q}', workflow)

    def test_annotation_resources(self):
        workflow = (ROOT/'rules/profiling_pangenomes.smk').read_text()
        for source in ('kegg_chunk', 'pfam_chunk'):
            block = re.search(rf'^\s*rule pg_annotate_{source}:.*?(?=^\s*(?:rule|checkpoint) \w+:|\Z)', workflow, re.M | re.S).group(0)
            self.assertNotIn('input.size_mb * 1024', block)
            self.assertIn('/ threads', block)
        for name, expected in (
                ('pg_families_batch', ('max(4096, int(1024 + input.size_mb * 12))', 'max(90, int(input.size_mb * 0.25))')),
                ('pg_reps_faa', ('cap_mem_mb(1024 * 2 ** (attempt - 1))', 'cap_runtime(30 * 2 ** (attempt - 1))')),
                ('pg_annotate_cazy', ('threads: 4', 'cap_mem_mb(2048 * 2 ** (attempt - 1))', 'cap_runtime(30 * 2 ** (attempt - 1))'))):
            block = re.search(rf'^\s*rule {name}:.*?(?=^\s*(?:rule|checkpoint) \w+:|\Z)', workflow, re.M | re.S).group(0)
            for value in expected:
                self.assertIn(value, block)
        self.assertIn('--batches-table {params.batches_table:q}', workflow)
        self.assertIn("trap 'rm -rf \"$tmp\"' EXIT".replace('\\"', '"'), workflow)
        merge = re.search(r'^\s*rule pg_annotate_merge:.*?(?=^\s*rule \w+:|\Z)', workflow, re.M | re.S).group(0)
        split = re.search(r'^\s*rule pg_annotate_split:.*?(?=^\s*rule \w+:|\Z)', workflow, re.M | re.S).group(0)
        self.assertIn('cap_mem_mb(max(2048, int(input.size_mb * 8)) * 2 ** (attempt - 1))', merge)
        self.assertIn('cap_runtime(max(15, int(input.size_mb * 0.1)) * 2 ** (attempt - 1))', merge)
        self.assertIn('cap_mem_mb(max(2048, int(input.size_mb * 4)) * 2 ** (attempt - 1))', split)
        self.assertIn('cap_runtime(max(15, int(input.size_mb * 0.2)) * 2 ** (attempt - 1))', split)

    def test_chunked_hmmscan(self):
        workflow = (ROOT/'rules/profiling_pangenomes.smk').read_text()
        for source, flags in (('kegg', '-E 10 --domE 10 --noali'),
                              ('pfam', '--cut_ga --noali')):
            block = re.search(rf'^\s*rule pg_annotate_{source}_chunk:.*?(?=^\s*rule \w+:|\Z)', workflow, re.M | re.S).group(0)
            self.assertIn(flags, block)
            self.assertIn('--cpu {threads}', block)
            self.assertIn('chunk="[0-9]{3}"', block)
            self.assertIn('-o /dev/null', block)
            self.assertIn(f'{source}/pg_reps.tsv', workflow)
        self.assertNotIn('input.size_mb * 20 / threads', workflow)
        self.assertIn('PANGENOME_ANNOTATE_CHUNKS', workflow)
        self.assertIn('if not 1 <= PG_ANNOTATE_CHUNKS <= 1000:', workflow)
        self.assertIn('chunks_n{PG_ANNOTATE_CHUNKS}/pg_reps.{{chunk}}.faa', workflow)
        self.assertIn('prefix=f"{PG_ANNOTATING}/chunks_n{PG_ANNOTATE_CHUNKS}/pg_reps."', workflow)
        for source in ('kegg', 'pfam'):
            table = f'PG_{source.upper()}_CHUNK_TABLE'
            self.assertIn(f'{source}/chunks_n{{PG_ANNOTATE_CHUNKS}}/', workflow)
            self.assertIn(f'output: {table}', workflow)
            self.assertIn(f'input: expand({table}, chunk=PG_CHUNKS)', workflow)
            self.assertIn(f'params: tables=expand({table}, chunk=PG_CHUNKS)', workflow)

    def test_concat_rules_and_chunk_resources(self):
        workflow = (ROOT/'rules/profiling_pangenomes.smk').read_text()
        for source, memory, minutes, factor in (('kegg', 4096, 30, 350), ('pfam', 2048, 30, 250)):
            chunk = re.search(rf'^\s*rule pg_annotate_{source}_chunk:.*?(?=^\s*rule \w+:|\Z)', workflow, re.M | re.S).group(0)
            self.assertIn(f'cap_mem_mb({memory} * 2 ** (attempt - 1))', chunk)
            self.assertIn(f'max({minutes}, int(input.size_mb * {factor} / threads * 1.5))', chunk)
            block = re.search(rf'^\s*rule pg_annotate_{source}:.*?(?=^\s*rule \w+:|\Z)', workflow, re.M | re.S).group(0)
            self.assertIn('pg_concat_tblout.py', block)
            self.assertIn('${{CONDA_PREFIX}}/bin/python {params.script:q} --out {output:q} {params.tables:q}', block)
            self.assertIn('workflow/envs/pangenome.yaml', block)
            self.assertIn('localrule: True', block)
            self.assertNotRegex(block, r'\bcat\s')

    def test_annotation_rules_and_guards(self):
        workflow = (ROOT/'rules/profiling_pangenomes.smk').read_text()
        snake = (ROOT/'Snakefile').read_text()
        names = ('pg_reps_faa', 'pg_reps_split', 'pg_annotate_kegg_chunk', 'pg_annotate_pfam_chunk', 'pg_annotate_kegg', 'pg_annotate_pfam',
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

    def test_profile_rules_are_guarded_and_have_unique_names(self):
        workflow = (ROOT/'rules/profiling_pangenomes.smk').read_text()
        names = ('pg_collect_genes', 'pg_catalogue_linclust', 'pg_catalogue',
                 'pg_index', 'pg_map', 'pg_coverage', 'pg_profile_sample',
                 'pg_profile_sample_stats', 'pg_profile_merge', 'pg_profile_stats_merge')
        guard = workflow.index('if PG_PROFILE:')
        annotation = workflow.index('PG_ANNOTATE =', guard)
        profile = workflow[guard:annotation]
        for name in names:
            self.assertIsNotNone(re.search(rf'^    rule {name}:', profile, re.M), name)
            found = sum(len(re.findall(rf'^\s*rule {name}:', path.read_text(), re.M))
                        for path in (ROOT/'rules').glob('*.smk'))
            self.assertEqual(found, 1, name)
        for key in ('NR_IDENTITY', 'MIN_READ_IDENTITY', 'MIN_COPY_NUMBER',
                    'MIN_CORE_DEPTH', 'MIN_CORE_BREADTH', 'MIN_BREADTH',
                    'CORE_MIN_FREQUENCY', 'MIN_SHORT_BREADTH', 'DECOYS'):
            self.assertNotIn(f'config.get("PANGENOME_{key}"', workflow[:guard])
            self.assertIn(f'config.get("PANGENOME_{key}"', profile)
        self.assertNotRegex(profile, r'=\{[A-Z_]+\}')

    def test_profile_options_and_resources(self):
        workflow = (ROOT/'rules/profiling_pangenomes.smk').read_text()
        for name, snippets in (
                ('pg_catalogue', ('if PG_DECOYS_MODE != "none" else []', '--decoys {params.decoys:q}',
                                  'cap_mem_mb(max(2048, int(input.size_mb * 0.2)) * 2 ** (attempt - 1))',
                                  'cap_runtime(max(20, int(input.size_mb * 0.01)) * 2 ** (attempt - 1))')),
                ('pg_index', ('cap_mem_mb(max(8192, int(input.size_mb * 4)) * 2 ** (attempt - 1))',
                              'cap_runtime(max(30, int(input.size_mb * 0.03)) * 2 ** (attempt - 1))',
                              'trap \'rm -rf "$tmp"\' EXIT TERM')),
                ('pg_map', ('cap_mem_mb(16384 * 2 ** (attempt - 1))',)),
                ('pg_profile_sample', ('--core-min-frequency {params.core_min_frequency}',
                                       '--min-short-breadth {params.min_short_breadth}'))):
            block = re.search(rf'^    rule {name}:.*?(?=^    rule |^# PANGENOME_ANNOTATE|\Z)', workflow, re.M | re.S).group(0)
            for snippet in snippets:
                self.assertIn(snippet, block)
        self.assertIn('PG_DECOYS_MODE not in ("all", "related", "none")', workflow)

    def test_profile_decoy_modes_and_none_inputs(self):
        workflow = (ROOT/'rules/profiling_pangenomes.smk').read_text()
        self.assertIn('config.get("PANGENOME_DECOYS", "related")', workflow)
        self.assertIn('{"true": "all", "false": "none"}', workflow)
        self.assertIn('PANGENOME_DECOYS must be all, related or none', workflow)
        block = re.search(r'^    rule pg_catalogue:.*?(?=^    rule |^# PANGENOME_ANNOTATE|\Z)', workflow, re.M | re.S).group(0)
        for name, path in (('genome', 'PG_GENOME_CATALOGUE'), ('wdb', 'PG_WDB'),
                           ('clusters', 'PG_CLUSTERS_TSV'), ('cdb', 'PG_CDB')):
            self.assertIn(f'{name}={path} if PG_DECOYS_MODE != "none" else []', block)
        self.assertIn('decoys=PG_DECOYS_MODE', block)
        self.assertNotIn('merge_catalogue', block)

    def test_profile_checkpoint_inputs_use_fixed_paths_in_shells(self):
        workflow = (ROOT/'rules/profiling_pangenomes.smk').read_text()
        names = ('pg_collect_genes', 'pg_catalogue_linclust', 'pg_catalogue',
                 'pg_index', 'pg_profile_sample', 'pg_profile_sample_stats',
                 'pg_profile_merge', 'pg_profile_stats_merge')
        for name in names:
            block = re.search(rf'^    rule {name}:.*?(?=^    rule |^# PANGENOME_ANNOTATE|\Z)',
                              workflow, re.M | re.S).group(0)
            self.assertNotRegex(block.split('shell:', 1)[1], r'\{input\.', name)
        map_block = re.search(r'^    rule pg_map:.*?(?=^    rule )', workflow, re.M | re.S).group(0)
        self.assertNotIn('{input.index', map_block.split('shell:', 1)[1])
        self.assertIn('batches=pg_batches', workflow)
        self.assertIn('wdb=PG_WDB', workflow)
        self.assertIn('cdb=PG_CDB', workflow)
        self.assertIn('--batches-table {params.batches_table:q}', workflow)

    def test_profile_config_guards(self):
        workflow = (ROOT/'rules/profiling_pangenomes.smk').read_text()
        self.assertIn('if PG_PROFILE and not batches:', workflow)
        self.assertIn('--pangenome-profile needs at least one species cluster with >=', workflow)
        self.assertIn('math.isfinite(value)', workflow)
        self.assertIn('PANGENOME_PROFILE_MIN_SAMPLES', workflow)
        self.assertIn('samtools sort -@ 4 -m 1G', workflow)
        self.assertIn('samtools view -c -F 4 -q 2', workflow)
        self.assertIn('profiling_pangenomes/final/profile', workflow)

    def test_profile_mapping_and_final_targets(self):
        workflow = (ROOT/'rules/profiling_pangenomes.smk').read_text()
        snake = (ROOT/'Snakefile').read_text()
        map_block = re.search(r'^    rule pg_map:.*?(?=^    rule )', workflow, re.M | re.S).group(0)
        index_block = re.search(r'^    rule pg_index:.*?(?=^    rule )', workflow, re.M | re.S).group(0)
        self.assertIn('--no-unal', map_block)
        self.assertIn("samtools view -b -e '[NM] <= qlen * {params.max_divergence}'", map_block)
        self.assertIn('1 - PG_MIN_READ_IDENTITY', map_block)
        self.assertIn('samtools quickcheck', map_block)
        self.assertIn('bowtie2-build --large-index', index_block)
        self.assertIn('profiling_genomes/bowtie2/{{sample}}.totalreads', workflow)
        self.assertIn('--total-reads {params.total_reads:q}', workflow)
        profiling = snake.split('if WORKFLOW == "profiling":', 1)[1].split('if WORKFLOW == "dereplicating":', 1)[0]
        self.assertIn('PG_PROFILE = "pangenomes" in PROFILING_TYPE and str(config.get("PANGENOME_PROFILE", False))', profiling)
        target = next(line for line in profiling.splitlines() if 'profile_matrices.done' in line)
        self.assertIn('profile_species.tsv', target)
        self.assertIn('profiling_pangenomes.tsv', target)
        self.assertIn('if PG_PROFILE else []', target)
        self.assertIn('if SAMPLE_TO_SUBSAMPLE and ("genomes" in PROFILING_TYPE or "pangenomes" in PROFILING_TYPE):', profiling)

    def test_profile_rule_resources_and_restart_markers(self):
        workflow = (ROOT/'rules/profiling_pangenomes.smk').read_text()
        names = ('pg_collect_genes', 'pg_catalogue_linclust', 'pg_catalogue',
                 'pg_index', 'pg_map', 'pg_coverage', 'pg_profile_sample',
                 'pg_profile_sample_stats', 'pg_profile_merge', 'pg_profile_stats_merge')
        for name in names:
            block = re.search(rf'^    rule {name}:.*?(?=^    rule |^# PANGENOME_ANNOTATE|\Z)',
                              workflow, re.M | re.S).group(0)
            for field in ('input:', 'output:', 'log:', 'threads:', 'resources:',
                          'mem_mb=', 'runtime='):
                self.assertIn(field, block, f'{name}: {field}')
        merge = re.search(r'^    rule pg_profile_merge:.*?(?=^    rule )',
                          workflow, re.M | re.S).group(0)
        self.assertIn('--out-clusters-dir "$tmp/clusters"', merge)
        self.assertLess(merge.index('for cluster_dir in'), merge.index("printf 'complete"))
        self.assertIn('mv {output.done:q}.tmp {output.done:q}', merge)

    def test_strain_rules_guard_and_targets(self):
        workflow = (ROOT/'rules/profiling_pangenomes.smk').read_text()
        snake = (ROOT/'Snakefile').read_text()
        guard = workflow.index('if PG_STRAINS:')
        strain = workflow[guard:]
        for name in ('pg_strain_groups', 'pg_gene_modules_cluster',
                     'pg_strain_deconvolve', 'pg_strain_merge', 'pg_strain_cooccurrence',
                     'pg_module_profiles'):
            block = re.search(rf'^    rule {name}:.*?(?=^    rule |\Z)', strain, re.M | re.S)
            self.assertIsNotNone(block, name)
            self.assertNotRegex(block.group(0).split('shell:', 1)[1], r'\{input\.')
            for field in ('input:', 'output:', 'log:', 'threads:', 'mem_mb=', 'runtime='):
                self.assertIn(field, block.group(0))
        for key in ('STRAIN_DISTANCE', 'STRAIN_MIN_CORE_DEPTH', 'STRAIN_MIN_PROPORTION',
                    'STRAIN_MIN_INFORMATIVE', 'STRAIN_MIN_R_SQUARED', 'STRAIN_MIN_SUM_WEIGHTS',
                    'STRAIN_MAX_SUM_WEIGHTS', 'MODULE_MIN_COSENCE', 'MODULE_MIN_ADJACENT_FRACTION',
                    'MODULE_MIN_SIZE', 'MODULE_MAX_GAP_GENES'):
            self.assertNotIn(f'config.get("PANGENOME_{key}"', workflow[:guard])
            self.assertIn(f'config.get("PANGENOME_{key}"', strain)
            self.assertIn(f'("PANGENOME_{key}",', strain)
        self.assertIn('if not math.isfinite(value) or not valid:', strain)
        for fragment in ('-1 <= PG_STRAIN_R_SQUARED < 1', 'PG_STRAIN_MIN_SUM > 0',
                         'PG_STRAIN_MAX_SUM > PG_STRAIN_MIN_SUM', '--min-r-squared {params.r_squared}',
                         '--min-sum-weights {params.min_sum}', '--max-sum-weights {params.max_sum}'):
            self.assertIn(fragment, strain)
        self.assertIn('if PG_STRAINS and not PG_PROFILE:', workflow)
        self.assertIn('PANGENOME_STRAINS requires PANGENOME_PROFILE', workflow)
        self.assertNotRegex(strain, r'=\{[A-Z_]+\}')
        target = next(line for line in snake.splitlines() if 'strain_dominance.tsv' in line)
        self.assertIn('if PG_PROFILE and PG_STRAINS else []', target)
        for name in ('strain_groups', 'strain_samples', 'strain_proportions', 'strain_dominance',
                     'strain_cooccurrence', 'strain_mixing', 'gene_modules', 'gene_islands',
                     'module_profiles', 'module_prevalence'):
            self.assertIn(name + '.tsv', target)

    def test_batch_cluster_tables_are_not_rule_outputs(self):
        workflow = (ROOT/'rules/profiling_pangenomes.smk').read_text()
        self.assertNotRegex(workflow, r'(?m)^\s*rule pg_strain_cluster_tables\s*:')
        blocks = re.split(r'^\s*(?:rule|checkpoint)\s+(\w+)\s*:', workflow, flags=re.M)
        for name, block in zip(blocks[1::2], blocks[2::2]):
            if name == 'pg_families_batch':
                continue
            output = re.search(r'^\s*output\s*:(.*?)(?=^\s*\w+\s*:|\Z)', block, re.M | re.S)
            if output:
                self.assertNotRegex(output.group(1), r'PG_CLUSTER_DIR|clusters/\{+[^}/]+\}+/')

    def test_strain_cluster_table_dependencies_and_checks(self):
        workflow = (ROOT/'rules/profiling_pangenomes.smk').read_text()
        for name, tables in (('pg_strain_groups', ('matrix', 'families')),
                             ('pg_gene_modules_cluster', ('matrix', 'families', 'genes')),
                             ('pg_strain_deconvolve', ())):
            block = re.search(rf'^    rule {name}:.*?(?=^    rule |\Z)', workflow, re.M | re.S).group(0)
            inputs = block.split('input:', 1)[1].split('output:', 1)[0]
            self.assertIn('batch=pg_strain_batch', inputs)
            self.assertNotRegex(inputs, r'PG_CLUSTER_DIR|clusters/\{+[^}/]+\}+/')
            shell = block.split('shell:', 1)[1]
            self.assertNotRegex(shell, r'test\s+-f[^\n]*&&')
            if tables:
                for table in tables:
                    self.assertIn(f'{{params.{table}:q}}', shell.split('; do', 1)[0])
                self.assertIn('if [ ! -s "$f" ]; then', shell)
                self.assertIn('ERROR: missing or empty pangenome table $f', shell)
                self.assertIn('exit 1; fi; done', shell)
