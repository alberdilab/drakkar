import contextlib
import importlib.util
import io
import itertools
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd


SCRIPTS = Path(__file__).resolve().parents[1] / "drakkar" / "workflow" / "scripts"


def load(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / (name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


build = load("pg_build_families")
classify = load("pg_classify")


class PangenomeTests(unittest.TestCase):
    def test_build_counts_determinism_and_empty(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source, genomes = root / "input", root / "genomes"
            source.write_text("b^1\tb^1\na^1\ta^2\na^1\tb^2\na^1\ta^1\n")
            genomes.write_text("a\nb\nc\n")
            outputs = [root / name for name in ("families", "matrix", "genes")]
            build.build_families("sp", source, *outputs, genomes)
            before = [p.read_text() for p in outputs]
            families = pd.read_csv(outputs[0], sep="\t")
            matrix = pd.read_csv(outputs[1], sep="\t")
            self.assertEqual(families["family"].tolist(), ["sp_F000001", "sp_F000002"])
            self.assertEqual(families["n_genomes"].tolist(), [2, 1])
            self.assertEqual(families["n_paralog_genomes"].tolist(), [1, 0])
            self.assertEqual(matrix.iloc[0].tolist(), ["sp_F000001", 2, 1, 0])
            source.write_text("a^1\ta^1\na^1\tb^2\nb^1\tb^1\na^1\ta^2\n")
            build.build_families("sp", source, *outputs, genomes)
            self.assertEqual(before, [p.read_text() for p in outputs])
            source.write_text("")
            build.build_families("sp", source, *outputs, genomes)
            self.assertTrue(all(pd.read_csv(p, sep="\t").empty for p in outputs))
            self.assertEqual(pd.read_csv(outputs[1], sep="\t").columns.tolist(), ["family", "a", "b", "c"])

    def test_cdf_brute_force(self):
        probs = [0.1, 0.4, 0.6, 0.8, 0.9, 0.95]
        for k in range(len(probs) + 1):
            expected = sum(np.prod([p if bit else 1-p for p, bit in zip(probs, bits)])
                           for bits in itertools.product((0, 1), repeat=len(probs)) if sum(bits) <= k)
            self.assertAlmostEqual(classify.poisson_binomial_cdf(probs, k), expected)

    def test_classification_boundaries_and_missing(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            matrix, comp, out, summary = [root / x for x in ("matrix", "comp.csv", "out", "summary")]
            genomes = [f"g{i}" for i in range(20)]
            pd.DataFrame([[str(n)] + [int(i < n) for i in range(20)] for n in (20, 18, 5, 1)],
                         columns=["family"] + genomes).to_csv(matrix, sep="\t", index=False)
            pd.DataFrame({"genome": [g + ".fna" for g in genomes[:-1]], "completeness": [100] * 19}).to_csv(comp, index=False)
            warning = io.StringIO()
            with contextlib.redirect_stderr(warning):
                classify.classify(matrix, comp, "sp", out, summary, default_completeness=100)
            result = pd.read_csv(out, sep="\t")
            self.assertEqual(result["class"].tolist(), ["core", "core", "shell", "cloud"])
            self.assertEqual(result["observed_frequency"].tolist(), result["corrected_frequency"].tolist())
            self.assertIn("g19", warning.getvalue())
            self.assertEqual(pd.read_csv(summary, sep="\t").iloc[0]["status"], "ok")
            for n, status in ((5, "ok"), (2, "below_min_genomes")):
                pd.DataFrame([["x"] + [1] * n], columns=["family"] + genomes[:n]).to_csv(matrix, sep="\t", index=False)
                classify.classify(matrix, comp, "sp", out, summary)
                self.assertEqual(pd.read_csv(summary, sep="\t").iloc[0]["status"], status)
                self.assertEqual(pd.read_csv(out, sep="\t").iloc[0]["class"], "core" if n == 5 else "unclassified")
            with self.assertRaises(ValueError):
                classify.classify(matrix, comp, "sp", out, summary, core=0.8)

    def test_large_cluster_soft_core(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            matrix, comp, out, summary = [root / x for x in ('matrix', 'comp.csv', 'out', 'summary')]
            names = [f'g{i}' for i in range(200)]
            rng = np.random.default_rng(42)
            fractions = [.99, .97, .93, .91, .85, .5, .1, .02]
            # Plant each prevalence exactly, then simulate independent detection.
            rows = []
            for fraction in fractions:
                present = np.zeros(200, dtype=int)
                present[rng.choice(200, size=round(200 * fraction), replace=False)] = 1
                rows.append(present * (rng.random(200) < .88))
            data = pd.DataFrame(rows, columns=names)
            data.insert(0, 'family', [f'f{i}' for i in range(len(rows))])
            data.to_csv(matrix, sep='\t', index=False)
            pd.DataFrame({'genome': names, 'completeness': [88] * 200}).to_csv(comp, index=False)
            classify.classify(matrix, comp, 'sp', out, summary)
            result = pd.read_csv(out, sep='\t')
            self.assertEqual(result['class'].tolist(), ['core', 'core', 'core', 'soft_core', 'soft_core', 'shell', 'cloud', 'cloud'])
            self.assertEqual(result.columns.get_loc('softcore_pvalue'), result.columns.get_loc('core_pvalue') + 1)

    def test_clipping_and_flags(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            matrix, comp, flags, out, summary = [root / x for x in ("matrix", "comp.tsv", "flags.tsv", "out", "summary")]
            pd.DataFrame([["x", 1, 0]], columns=["family", "a", "b"]).to_csv(matrix, sep="\t", index=False)
            pd.DataFrame({"genome": ["a", "b"], "completeness": [0, 120]}).to_csv(comp, sep="\t", index=False)
            pd.DataFrame({"family": ["x"], "flag": [True]}).to_csv(flags, sep="\t", index=False)
            classify.classify(matrix, comp, "sp", out, summary, min_genomes=2, contamination=flags)
            row = pd.read_csv(out, sep="\t").iloc[0]
            self.assertAlmostEqual(row["expected_frequency_if_universal"], 0.525)
            self.assertTrue(row["flagged"])

    def test_completeness_and_representatives(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            matrix, comp, out, summary = [root / x for x in ('matrix', 'comp.csv', 'out', 'summary')]
            names = [f'g{i}' for i in range(20)]
            pd.DataFrame([['x'] + [1]*15 + [0]*5], columns=['family'] + names).to_csv(matrix, sep='\t', index=False)
            pd.DataFrame({'genome': names, 'completeness': [100]*15 + [20]*5}).to_csv(comp, index=False)
            classify.classify(matrix, comp, 'sp', out, summary)
            self.assertEqual(pd.read_csv(out, sep='\t')['class'][0], 'core')
            pd.DataFrame({'genome': names, 'completeness': [100]*20}).to_csv(comp, index=False)
            classify.classify(matrix, comp, 'sp', out, summary)
            self.assertNotEqual(pd.read_csv(out, sep='\t')['class'][0], 'core')
            pd.DataFrame({'genome': names, 'completeness': [float('nan')]*20}).to_csv(comp, index=False)
            with self.assertRaisesRegex(ValueError, 'NaN'):
                classify.classify(matrix, comp, 'sp', out, summary)
            genes, prev, coords = root/'genes', root/'prev', root/'coords'
            pd.DataFrame({'gene': ['g^a', 'g^b'], 'genome': ['g', 'g'], 'family': ['f', 'f']}).to_csv(genes, sep='\t', index=False)
            pd.DataFrame({'family': ['f'], 'representative': ['g^b']}).to_csv(prev, sep='\t', index=False)
            pd.DataFrame({'gene': ['g^a', 'g^b'], 'length_nt': [100, 50]}).to_csv(coords, sep='\t', index=False)
            build.build_from_genes(genes, out, matrix, summary, prev_families=prev, coords=coords)
            self.assertEqual(pd.read_csv(out, sep='\t').representative[0], 'g^b')
            build.build_from_genes(genes, out, matrix, summary, coords=coords)
            self.assertEqual(pd.read_csv(out, sep='\t').representative[0], 'g^a')

    def test_simulated_recovery(self):
        rng = np.random.default_rng(42)
        probabilities = np.linspace(0.7, 0.98, 20)
        core = rng.random((300, 20)) < probabilities
        accessory = rng.random((100, 20)) < 0.3 * probabilities
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            matrix, comp, out, summary = [root / x for x in ("matrix", "comp.csv", "out", "summary")]
            names = [f"g{i}" for i in range(20)]
            data = pd.DataFrame(np.vstack([core, accessory]).astype(int), columns=names)
            data.insert(0, "family", [f"f{i}" for i in range(400)])
            data.to_csv(matrix, sep="\t", index=False)
            pd.DataFrame({"genome": names, "completeness": probabilities * 100}).to_csv(comp, index=False)
            classify.classify(matrix, comp, "sp", out, summary)
            recovered = (pd.read_csv(out, sep="\t")["class"].iloc[:300] == "core").sum()
            naive = (core.mean(axis=1) >= 0.95).sum()
            self.assertGreater(recovered, naive + 50)


if __name__ == "__main__":
    unittest.main()


class PangenomeGapTests(unittest.TestCase):
    def test_bin_names(self):
        validate = load('pg_aggregate').validate_bin_names
        validate(['good-1', 'good_2.fa'])
        with self.assertRaises(ValueError) as error:
            validate(['z bad', 'good', 'a/b'])
        message = str(error.exception)
        self.assertLess(message.index('a/b'), message.index('z bad'))
        self.assertIn('[A-Za-z0-9._-]+', message)
        self.assertIn('rename', message)

    def test_fraction_and_mixed_completeness(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            matrix, comp, out, summary = [root/x for x in ('matrix', 'comp', 'out', 'summary')]
            pd.DataFrame([['x', 1, 0]], columns=['family', 'a', 'b']).to_csv(matrix, sep='\t', index=False)
            for values, expected, warning in [([.5, 1], 75, True), ([.5, 90], 45.25, False)]:
                pd.DataFrame({'genome': ['a', 'b'], 'completeness': values}).to_csv(comp, sep='\t', index=False)
                stderr = io.StringIO()
                with contextlib.redirect_stderr(stderr):
                    classify.classify(matrix, comp, 'sp', out, summary)
                self.assertEqual('fractions' in stderr.getvalue(), warning)
                self.assertAlmostEqual(pd.read_csv(summary, sep='\t').mean_completeness.iloc[0], expected)
            comp.write_text('genome\tcompleteness\na\tNaN\nb\t90\n')
            with self.assertRaisesRegex(ValueError, 'NaN'):
                classify.classify(matrix, comp, 'sp', out, summary)
