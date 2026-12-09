import contextlib
import io
import sys
import unittest
from unittest.mock import patch

from drakkar.cli_main import main
from drakkar.cli_parser import PANGENOME_DEFAULTS, build_parser
from drakkar import cli as cli_module


class PangenomeCliTests(unittest.TestCase):
    def test_defaults_and_overrides(self):
        for command in ("profiling", "complete"):
            with self.subTest(command=command):
                args = build_parser().parse_args([command])
                self.assertEqual(args.pangenome_annotate, "")
                self.assertEqual(build_parser().parse_args([command, "--pangenome-annotate", "kegg,pfam"]).pangenome_annotate, "kegg,pfam")
                for name, value in PANGENOME_DEFAULTS.items():
                    self.assertEqual(getattr(args, "pangenome_" + name), value)
                args = build_parser().parse_args([command, "--pangenome-identity", "0.7", "--pangenome-cov-mode", "2", "--pangenome-min-genomes", "3", "--no-pangenome-merge-fragments", "--no-pangenome-split-paralogs", "--no-pangenome-flag-contamination"])
                self.assertEqual((args.pangenome_identity, args.pangenome_cov_mode, args.pangenome_min_genomes), (0.7, 2, 3))
                for name in ("merge_fragments", "split_paralogs", "flag_contamination"):
                    self.assertFalse(getattr(args, "pangenome_" + name))
                    enabled = build_parser().parse_args([command, "--pangenome-" + name.replace("_", "-")])
                    self.assertTrue(getattr(enabled, "pangenome_" + name))

    def test_invalid_values_fail_early(self):
        cases = [["--pangenome-core", "0.8"], ["--pangenome-identity", "0"], ["--pangenome-coverage", "1.1"], ["--pangenome-sensitivity", "8"], ["--pangenome-core-alpha", "1"], ["--pangenome-min-genomes", "1"], ["--pangenome-cov-mode", "3"], ["--skip-derep", "-t", "pangenomes"]]
        for options in cases:
            with self.subTest(options=options), patch.object(sys, "argv", ["drakkar", "profiling", *options]), contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                main()

    def test_nonfinite_annotation_evalue(self):
        for command in ('profiling', 'complete'):
            for value in ('nan', 'inf', '-inf'):
                with self.subTest(command=command, value=value), contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                    build_parser().parse_args([command, '--annotation-evalue=' + value])

    def test_ignored_warning(self):
        with patch.object(sys, "argv", ["drakkar", "profiling", "--pangenome-core", "0.99"]), patch("drakkar.cli_main.display_drakkar", side_effect=RuntimeError), patch("drakkar.cli_main.print") as output:
            with self.assertRaises(RuntimeError):
                main()
            self.assertIn("ignored", output.call_args.args[0])

    def test_annotation_normalization_and_invalid_sources(self):
        for command in ("profiling", "complete"):
            with self.subTest(command=command), patch.object(sys, "argv", ["drakkar", command, "-t", "pangenomes", "--pangenome-annotate", " KEGG, pfam,kegg,CAZY "]), patch("drakkar.cli_main.display_drakkar", side_effect=RuntimeError), patch("drakkar.cli_main.module_requirements"):
                parser = build_parser()
                args = parser.parse_args(sys.argv[1:])
                with patch("drakkar.cli_main.build_parser", return_value=parser), patch.object(parser, "parse_args", return_value=args):
                    with self.assertRaises(RuntimeError):
                        main()
                    self.assertEqual(args.pangenome_annotate, "kegg,pfam,cazy")
        with patch.object(sys, "argv", ["drakkar", "profiling", "--pangenome-annotate", "unknown"]), contextlib.redirect_stderr(io.StringIO()) as error, self.assertRaises(SystemExit):
            main()
        self.assertIn("kegg, pfam, cazy", error.getvalue())

    def test_annotation_ignored_warning(self):
        with patch.object(sys, "argv", ["drakkar", "profiling", "--pangenome-annotate", "kegg"]), patch("drakkar.cli_main.display_drakkar", side_effect=RuntimeError), patch("drakkar.cli_main.print") as output:
            with self.assertRaises(RuntimeError):
                main()
            self.assertIn("ignored unless pangenomes", output.call_args.args[0])

    def test_default_launcher_omits_annotation(self):
        with patch.object(cli_module, "config_vars", {"SNAKEMAKE_MODULE": "snakemake"}), patch.object(cli_module, "run_subprocess_with_logging") as run:
            cli_module.run_snakemake_profiling("profiling", "project", "pangenomes", "/tmp/output", "/tmp/envs", "local", False, 0.98, False, None)
            self.assertNotIn("PANGENOME_ANNOTATE", run.call_args.args[0][2])

    def test_launcher_config(self):
        options = {"PANGENOME_IDENTITY": 0.8, "PANGENOME_MERGE_FRAGMENTS": False, "PANGENOME_ANNOTATE": "kegg,pfam"}
        for kind in ("genomes", "pangenomes"):
            with self.subTest(kind=kind), patch.object(cli_module, "config_vars", {"SNAKEMAKE_MODULE": "snakemake"}), patch.object(cli_module, "run_subprocess_with_logging") as run:
                cli_module.run_snakemake_profiling("profiling", "project", kind, "/tmp/output", "/tmp/envs", "local", False, 0.98, False, None, pangenome_options=options)
                command = run.call_args.args[0][2]
                self.assertEqual("PANGENOME_ANNOTATE=kegg,pfam" in command, kind == "pangenomes")
                self.assertEqual("PANGENOME_IDENTITY=0.8" in command, kind == "pangenomes")
                self.assertEqual("PANGENOME_MERGE_FRAGMENTS=False" in command, kind == "pangenomes")


if __name__ == "__main__":
    unittest.main()
