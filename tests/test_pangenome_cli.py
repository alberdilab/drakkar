import contextlib
import io
import inspect
import sys
import unittest
from unittest.mock import patch

from drakkar.cli_main import main
from drakkar.cli_parser import PANGENOME_DEFAULTS, PANGENOME_PROFILE_DEFAULTS, PANGENOME_STRAIN_DEFAULTS, build_parser
from drakkar import cli as cli_module


class PangenomeCliTests(unittest.TestCase):
    def test_profile_nonfinite_values_rejected(self):
        for option in ('nr-identity', 'min-read-identity', 'min-copy-number', 'min-core-depth', 'min-core-breadth', 'min-breadth', 'core-min-frequency', 'min-short-breadth'):
            for value in ('nan', 'inf', '-inf'):
                with self.subTest(option=option, value=value), self.assertRaises(SystemExit):
                    build_parser().parse_args(['profiling', '--pangenome-' + option + '=' + value])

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

    def test_profile_defaults_overrides_and_decoy_choices(self):
        for command in ("profiling", "complete"):
            with self.subTest(command=command):
                args = build_parser().parse_args([command])
                for name, value in PANGENOME_PROFILE_DEFAULTS.items():
                    self.assertEqual(getattr(args, "pangenome_" + name), value)
                options = ["--pangenome-profile", "--pangenome-nr-identity", "0.97",
                           "--pangenome-min-read-identity", "0.8", "--pangenome-min-copy-number", "1",
                           "--pangenome-min-core-depth", "0", "--pangenome-min-core-breadth", "1",
                           "--pangenome-min-breadth", "0", "--pangenome-core-min-frequency", ".8",
                           "--pangenome-min-short-breadth", "1", "--pangenome-decoys", "none"]
                args = build_parser().parse_args([command, *options])
                self.assertEqual([getattr(args, "pangenome_" + name) for name in PANGENOME_PROFILE_DEFAULTS],
                                 [True, 0.97, 0.8, 1, 0, 1, 0, .8, 1, "none"])
                for mode in ("all", "related", "none"):
                    self.assertEqual(build_parser().parse_args([command, "--pangenome-decoys", mode]).pangenome_decoys, mode)
                with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                    build_parser().parse_args([command, "--pangenome-decoys", "unknown"])
                with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                    build_parser().parse_args([command, "--no-pangenome-decoys"])
                self.assertFalse(build_parser().parse_args([command, "--pangenome-profile", "--no-pangenome-profile"]).pangenome_profile)

    def test_profile_invalid_values(self):
        invalid = {"nr-identity": ("0.9", "1.1"), "min-read-identity": ("0", "1.1"),
                   "min-copy-number": ("0", "-1"), "min-core-depth": ("-1",),
                   "min-core-breadth": ("-0.1", "1.1"), "min-breadth": ("-0.1", "1.1"),
                   "core-min-frequency": ("0", "1.1"), "min-short-breadth": ("-0.1", "1.1")}
        for command in ("profiling", "complete"):
            for name, values in invalid.items():
                for value in (*values, "nan", "inf", "-inf"):
                    with self.subTest(command=command, name=name, value=value), patch.object(sys, "argv", ["drakkar", command, "--pangenome-" + name + "=" + value]), contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                        main()
            with patch.object(sys, "argv", ["drakkar", command, "--skip-derep", "-t", "pangenomes"]), contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                main()

    def test_strain_defaults_overrides_and_boolean_pair(self):
        for command in ("profiling", "complete"):
            with self.subTest(command=command):
                args = build_parser().parse_args([command])
                for name, value in PANGENOME_STRAIN_DEFAULTS.items():
                    self.assertEqual(getattr(args, "pangenome_" + name), value)
                args = build_parser().parse_args([
                    command, "--pangenome-strains", "--pangenome-strain-distance", "0.2",
                    "--pangenome-strain-min-core-depth", "0", "--pangenome-strain-min-proportion", "0.5",
                    "--pangenome-strain-min-informative", "5",
                ])
                self.assertEqual(
                    [getattr(args, "pangenome_" + name) for name in PANGENOME_STRAIN_DEFAULTS],
                    [True, 0.2, 0.0, 0.5, 5],
                )
                self.assertFalse(build_parser().parse_args([command, "--pangenome-strains", "--no-pangenome-strains"]).pangenome_strains)
                self.assertTrue(build_parser().parse_args([command, "--no-pangenome-strains", "--pangenome-strains"]).pangenome_strains)

    def test_strain_invalid_values_and_profile_requirement(self):
        invalid = {
            "strain-distance": ("0", "1", "-0.1", "nan", "inf", "-inf"),
            "strain-min-core-depth": ("-1", "nan", "inf", "-inf"),
            "strain-min-proportion": ("0", "0.51", "-0.1", "nan", "inf", "-inf"),
            "strain-min-informative": ("4", "-1", "nan", "inf"),
        }
        for command in ("profiling", "complete"):
            for name, values in invalid.items():
                for value in values:
                    with self.subTest(command=command, name=name, value=value), patch.object(sys, "argv", ["drakkar", command, "--pangenome-" + name + "=" + value]), contextlib.redirect_stderr(io.StringIO()) as error, self.assertRaises(SystemExit):
                        main()
                    self.assertIn(name, error.getvalue())
            with self.subTest(command=command), patch.object(sys, "argv", ["drakkar", command, "-t", "pangenomes", "--pangenome-strains"]), contextlib.redirect_stderr(io.StringIO()) as error, self.assertRaises(SystemExit):
                main()
            self.assertIn("--pangenome-strains requires --pangenome-profile", error.getvalue())

    def test_strain_warnings_and_launcher_config(self):
        cases = (
            ("pangenomes", [], None, False),
            ("pangenomes", ["--pangenome-strain-distance", "0.2"], "ignored unless --pangenome-strains is set", False),
            ("pangenomes", ["--pangenome-profile", "--pangenome-strains"], None, True),
            ("pangenomes", ["--pangenome-profile", "--pangenome-strains", "--pangenome-strain-distance", "0.2", "--pangenome-strain-min-core-depth", "0", "--pangenome-strain-min-proportion", "0.5", "--pangenome-strain-min-informative", "5"], None, True),
            ("pangenomes", ["--pangenome-profile", "--pangenome-strains", "--no-pangenome-strains"], None, False),
            ("genomes", ["--pangenome-strains"], "ignored unless pangenomes is included in --type", False),
        )
        for command in ("profiling", "complete"):
            for kind, options, expected_warning, enabled in cases:
                captured = {}
                def stop():
                    captured.update(inspect.currentframe().f_back.f_locals["pangenome_options"])
                    raise RuntimeError
                with self.subTest(command=command, kind=kind, options=options), patch.object(sys, "argv", ["drakkar", command, "-t", kind, *options]), patch("drakkar.cli_main.display_drakkar", new=stop), patch("drakkar.cli_main.print") as output, self.assertRaises(RuntimeError):
                    main()
                if expected_warning:
                    self.assertTrue(any(expected_warning in call.args[0] for call in output.call_args_list))
                else:
                    output.assert_not_called()
                with patch.object(cli_module, "config_vars", {"SNAKEMAKE_MODULE": "snakemake"}), patch.object(cli_module, "run_subprocess_with_logging") as run:
                    cli_module.run_snakemake_profiling(command, "project", kind, "/tmp/output", "/tmp/envs", "local", False, 0.98, False, None, pangenome_options=captured)
                    cmd = run.call_args.args[0][2]
                    self.assertEqual("PANGENOME_STRAINS=True" in cmd, enabled)
                    for name in PANGENOME_STRAIN_DEFAULTS:
                        self.assertEqual("PANGENOME_" + name.upper() in cmd, enabled)
                    if enabled:
                        for name in PANGENOME_STRAIN_DEFAULTS:
                            self.assertIn("PANGENOME_" + name.upper() + "=" + str(captured["PANGENOME_" + name.upper()]), cmd)
                    else:
                        old_options = {"PANGENOME_" + name.upper(): value for name, value in PANGENOME_DEFAULTS.items()}
                        if "--pangenome-profile" in options:
                            old_options.update({"PANGENOME_" + name.upper(): getattr(build_parser().parse_args([command, *options]), "pangenome_" + name) for name in PANGENOME_PROFILE_DEFAULTS})
                        cli_module.run_snakemake_profiling(command, "project", kind, "/tmp/output", "/tmp/envs", "local", False, 0.98, False, None, pangenome_options=old_options)
                        self.assertEqual(cmd, run.call_args.args[0][2])

    def test_profile_warnings_and_config(self):
        for command in ("profiling", "complete"):
            for kind, options, expected_warning in (
                ("pangenomes", ["--pangenome-min-breadth", "0.4"], "ignored unless --pangenome-profile is set"),
                ("pangenomes", ["--pangenome-decoys", "all"], "ignored unless --pangenome-profile is set"),
                ("genomes", ["--pangenome-profile"], "ignored unless pangenomes is included in --type"),
                ("pangenomes", [], None),
                ("pangenomes", ["--pangenome-profile", "--pangenome-min-breadth", "0.4"], None),
                ("pangenomes", ["--pangenome-profile", "--pangenome-decoys", "all"], None),
                ("pangenomes", ["--pangenome-profile", "--pangenome-decoys", "none"], None),
            ):
                captured = {}
                def stop():
                    captured.update(inspect.currentframe().f_back.f_locals["pangenome_options"])
                    raise RuntimeError
                with self.subTest(command=command, kind=kind, options=options), patch.object(sys, "argv", ["drakkar", command, "-t", kind, *options]), patch("drakkar.cli_main.display_drakkar", new=stop), patch("drakkar.cli_main.print") as output, self.assertRaises(RuntimeError):
                    main()
                if expected_warning:
                    self.assertTrue(any(expected_warning in call.args[0] for call in output.call_args_list))
                with patch.object(cli_module, "config_vars", {"SNAKEMAKE_MODULE": "snakemake"}), patch.object(cli_module, "run_subprocess_with_logging") as run:
                    cli_module.run_snakemake_profiling(command, "project", kind, "/tmp/output", "/tmp/envs", "local", False, 0.98, False, None, pangenome_options=captured)
                    cmd = run.call_args.args[0][2]
                    enabled = kind == "pangenomes" and "--pangenome-profile" in options
                    for name, default in PANGENOME_PROFILE_DEFAULTS.items():
                        value = captured.get("PANGENOME_" + name.upper(), default)
                        self.assertEqual(f"PANGENOME_{name.upper()}={value}" in cmd, enabled)
                    if not enabled:
                        old_options = {"PANGENOME_" + name.upper(): value for name, value in PANGENOME_DEFAULTS.items()}
                        cli_module.run_snakemake_profiling(command, "project", kind, "/tmp/output", "/tmp/envs", "local", False, 0.98, False, None, pangenome_options=old_options)
                        self.assertEqual(cmd, run.call_args.args[0][2])
                        self.assertNotIn("PANGENOME_PROFILE", cmd)
                        self.assertNotIn("PANGENOME_MIN_BREADTH", cmd)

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
