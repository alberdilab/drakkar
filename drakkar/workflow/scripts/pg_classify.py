"""Classify families using completeness-adjusted frequencies.

A family present in at least one genome is core if its Poisson-binomial
lower-tail probability at the core threshold is at least core_alpha. Families
rejected as core are soft core if their lower-tail probability at the soft-core
threshold is at least core_alpha; remaining families use corrected frequency
to distinguish shell from cloud. Completeness values are percentages unless all are <= 1, in which
case they are treated as fractions with a warning. At shell=0.15, cloud
requires at least seven genomes because a singleton has frequency >= 1/6.

"""
import argparse
import csv
import re
import sys

import numpy as np
import pandas as pd


def poisson_binomial_distribution(probabilities):
    probabilities = np.asarray(probabilities, dtype=float)
    distribution = np.zeros(len(probabilities) + 1)
    distribution[0] = 1.0
    for p in probabilities:
        distribution[1:] = distribution[1:] * (1 - p) + distribution[:-1] * p
        distribution[0] *= 1 - p
    return np.cumsum(distribution)


def poisson_binomial_cdf(probabilities, k):
    if k < 0:
        return 0.0
    return float(poisson_binomial_distribution(probabilities)[min(k, len(probabilities))])


def read_table(path):
    with open(path, encoding="utf-8", newline="") as handle:
        sample = handle.read(4096)
    try:
        delimiter = csv.Sniffer().sniff(sample, delimiters=",\t").delimiter
    except csv.Error:
        delimiter = "\t" if str(path).lower().endswith((".tsv", ".txt")) else ","
    return pd.read_csv(path, sep=delimiter)


def classify(matrix_file, completeness_file, cluster, out_families, out_summary,
             core=0.95, softcore=0.90, shell=0.15, min_genomes=5,
             core_alpha=0.05, default_completeness=90, contamination=None):
    if not (1 >= core > softcore > shell > 0):
        raise ValueError("thresholds must satisfy 1 >= core > softcore > shell > 0")
    matrix = pd.read_csv(matrix_file, sep="\t")
    genome_names = [name for name in matrix.columns if name not in ("family", "n_genomes", "n_genes")]
    completeness = read_table(completeness_file)
    values = {re.sub(r"\.(?:fa|fna|fasta)$", "", str(row.genome), flags=re.IGNORECASE): float(row.completeness)
              for row in completeness.itertuples(index=False)}
    if any(np.isnan(value) for value in values.values()):
        raise ValueError("completeness contains NaN")
    if values and all(value <= 1 for value in values.values()):
        print("Warning: completeness values look like fractions; treating them as fractions", file=sys.stderr)
        values = {genome: value * 100 for genome, value in values.items()}
    missing = [genome for genome in genome_names if genome not in values]
    if missing:
        print("Warning: missing completeness for " + ", ".join(missing) + f"; using {default_completeness}", file=sys.stderr)
    raw = np.array([values.get(genome, default_completeness) for genome in genome_names], dtype=float)
    probabilities = np.clip(raw / 100, 0.05, 1.0)
    expected = float(probabilities.mean()) if len(probabilities) else 0.0
    low = len(genome_names) < min_genomes
    result = matrix[[column for column in ("family", "n_genomes", "n_genes") if column in matrix]].copy()
    counts = (matrix[genome_names] > 0).sum(axis=1)
    result["n_genomes"] = counts
    result["observed_frequency"] = counts / len(genome_names) if genome_names else 0.0
    result["expected_frequency_if_universal"] = expected
    result["corrected_frequency"] = (result["observed_frequency"] / expected).clip(upper=1) if expected else 0.0
    cdf = poisson_binomial_distribution(core * probabilities)
    result["core_pvalue"] = [cdf[int(k)] for k in counts]
    softcore_cdf = poisson_binomial_distribution(softcore * probabilities)
    result["softcore_pvalue"] = [softcore_cdf[int(k)] for k in counts]
    result["class"] = ["unclassified" if low else
                       "core" if p >= core_alpha and count > 0 else
                       "soft_core" if soft_p >= core_alpha else
                       "shell" if freq >= shell else "cloud"
                       for p, soft_p, freq, count in zip(result["core_pvalue"], result["softcore_pvalue"], result["corrected_frequency"], counts)]
    result["low_confidence"] = low
    result["cluster"] = cluster
    if contamination:
        flags = read_table(contamination).set_index("family")["flag"]
        result["flagged"] = result["family"].map(flags).fillna(False)
    result.to_csv(out_families, sep="\t", index=False)
    summary = {"cluster": cluster, "n_genomes": len(genome_names), "n_families": len(result)}
    for name in ("core", "soft_core", "shell", "cloud", "unclassified"):
        summary["n_" + name] = int((result["class"] == name).sum())
    summary["mean_completeness"] = float(raw.mean()) if len(raw) else float("nan")
    summary["status"] = "below_min_genomes" if low else "ok"
    pd.DataFrame([summary]).to_csv(out_summary, sep="\t", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for option in ("matrix", "completeness", "cluster", "out-families", "out-summary"):
        parser.add_argument("--" + option, required=True)
    for option, default, kind in (("core", 0.95, float), ("softcore", 0.90, float), ("shell", 0.15, float),
                                  ("min-genomes", 5, int), ("core-alpha", 0.05, float), ("default-completeness", 90, float)):
        parser.add_argument("--" + option, default=default, type=kind)
    parser.add_argument("--contamination")
    args = parser.parse_args()
    classify(args.matrix, args.completeness, args.cluster, args.out_families, args.out_summary,
             args.core, args.softcore, args.shell, args.min_genomes, args.core_alpha,
             args.default_completeness, args.contamination)


if __name__ == "__main__":
    main()
