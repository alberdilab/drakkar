"""Build deterministic gene-family tables from mmseqs easy-cluster output."""
import argparse
from collections import Counter, defaultdict

import pandas as pd


def build_families(cluster, mmseqs_tsv, out_families, out_matrix, out_genes, genomes=None):
    groups = defaultdict(list)
    with open(mmseqs_tsv, encoding="utf-8") as handle:
        for line in handle:
            if line.strip():
                representative, gene = line.rstrip("\n\r").split("\t")
                groups[representative].append(gene)
    genome_names = {gene.split("^", 1)[0] for genes in groups.values() for gene in genes}
    if genomes:
        with open(genomes, encoding="utf-8") as handle:
            genome_names.update(line.strip() for line in handle if line.strip())
    genome_names = sorted(genome_names)
    ordered = sorted(groups, key=lambda rep: (-len({g.split('^', 1)[0] for g in groups[rep]}), rep))
    families, matrix, genes = [], [], []
    for number, rep in enumerate(ordered, 1):
        family = f"{cluster}_F{number:06d}"
        counts = Counter(gene.split("^", 1)[0] for gene in groups[rep])
        families.append({"family": family, "representative": rep, "n_genomes": len(counts),
                         "n_genes": sum(counts.values()), "mean_copy_number": sum(counts.values()) / len(counts),
                         "max_copy_number": max(counts.values()),
                         "n_paralog_genomes": sum(count > 1 for count in counts.values())})
        matrix.append({"family": family, **{genome: counts[genome] for genome in genome_names}})
        genes.extend({"gene": gene, "genome": gene.split("^", 1)[0], "family": family}
                     for gene in sorted(groups[rep]))
    pd.DataFrame(families, columns=["family", "representative", "n_genomes", "n_genes", "mean_copy_number", "max_copy_number", "n_paralog_genomes"]).to_csv(out_families, sep="\t", index=False)
    pd.DataFrame(matrix, columns=["family", *genome_names]).to_csv(out_matrix, sep="\t", index=False)
    pd.DataFrame(genes, columns=["gene", "genome", "family"]).to_csv(out_genes, sep="\t", index=False)


def build_from_genes(source, out_families, out_matrix, out_genes, genomes=None, prev_families=None, coords=None):
    previous = {} if not prev_families else pd.read_csv(prev_families, sep="\t").set_index("family")["representative"].to_dict()
    lengths = {} if not coords else pd.read_csv(coords, sep="\t").set_index("gene")["length_nt"].to_dict()
    table = pd.read_csv(source, sep="\t", dtype=str)
    genome_names = set(table.genome)
    if genomes:
        with open(genomes, encoding="utf-8") as handle:
            genome_names.update(line.strip() for line in handle if line.strip())
    genome_names = sorted(genome_names)
    families, matrix, genes = [], [], []
    for family, group in table.groupby("family", sort=True):
        group = group.sort_values("gene")
        counts = Counter(group.genome)
        n = len(group)
        members = set(group.gene)
        rep = previous.get(family)
        if rep not in members:
            rep = min(members, key=lambda gene: (-lengths.get(gene, 0), gene))
        families.append({"family": family, "representative": rep, "n_genomes": len(counts),
                         "n_genes": n, "mean_copy_number": n / len(counts), "max_copy_number": max(counts.values()),
                         "n_paralog_genomes": sum(count > 1 for count in counts.values())})
        matrix.append({"family": family, **{genome: counts[genome] for genome in genome_names}})
        genes.extend(group[["gene", "genome", "family"]].to_dict("records"))
    pd.DataFrame(families, columns=["family", "representative", "n_genomes", "n_genes", "mean_copy_number", "max_copy_number", "n_paralog_genomes"]).to_csv(out_families, sep="\t", index=False)
    pd.DataFrame(matrix, columns=["family", *genome_names]).to_csv(out_matrix, sep="\t", index=False)
    pd.DataFrame(genes, columns=["gene", "genome", "family"]).to_csv(out_genes, sep="\t", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("cluster", "out-families", "out-matrix", "out-genes"):
        parser.add_argument("--" + option, required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--mmseqs-tsv")
    source.add_argument("--from-genes")
    parser.add_argument("--genomes")
    parser.add_argument("--prev-families")
    parser.add_argument("--coords")
    args = parser.parse_args()
    if args.from_genes:
        build_from_genes(args.from_genes, args.out_families, args.out_matrix, args.out_genes, args.genomes, args.prev_families, args.coords)
    else:
        build_families(args.cluster, args.mmseqs_tsv, args.out_families, args.out_matrix, args.out_genes, args.genomes)


if __name__ == "__main__":
    main()
