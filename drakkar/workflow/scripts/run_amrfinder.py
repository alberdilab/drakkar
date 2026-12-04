#!/usr/bin/env python3
"""Run AMRFinderPlus, splitting very large assemblies into contig chunks.

AMRFinderPlus runs one blastp over the whole protein FASTA. On the largest
assemblies (over about 1.2 million Prodigal proteins) that blastp dies with ``error
creating thread`` / ``mdb_env_open: Cannot allocate memory`` while using only a
few GB of the memory requested, so asking Slurm for more memory does not help.

Up to ``--chunk-threshold`` proteins the script runs ``amrfinder`` exactly once
on the whole input, as the rule always did. Above it, the contigs are grouped
into chunks of at most ``--chunk-proteins`` proteins (a contig is never split)
and ``amrfinder`` runs once per chunk on that chunk's contigs, proteins and GFF
records. Every AMRFinderPlus decision -- protein hits, translated hits and the
overlap between them -- is made per contig, so the union of the chunk tables
equals the table of a single run. The tables are concatenated under one header.

Arguments after ``--`` are passed to ``amrfinder`` unchanged.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def first_token(header_line):
    return header_line[1:].split(None, 1)[0]


def protein_contig(protein_id):
    """Prodigal names a protein ``<contig>_<ordinal>``."""
    return protein_id.rsplit("_", 1)[0]


def proteins_per_contig(proteins_path):
    counts = {}
    with open(proteins_path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                contig = protein_contig(first_token(line))
                counts[contig] = counts.get(contig, 0) + 1
    return counts


def contig_order(nucleotide_path):
    with open(nucleotide_path, encoding="utf-8") as handle:
        return [first_token(line) for line in handle if line.startswith(">")]


def plan_chunks(contigs, protein_counts, chunk_proteins):
    """Map each contig to a chunk index, keeping the assembly's contig order."""
    assignment = {}
    chunk, load = 0, 0
    for contig in contigs:
        count = protein_counts.get(contig, 0)
        if load and load + count > chunk_proteins:
            chunk, load = chunk + 1, 0
        assignment[contig] = chunk
        load += count
    unknown = sorted(set(protein_counts) - set(assignment))
    if unknown:
        raise ValueError(
            f"{len(unknown)} protein contig(s) are absent from the assembly, first: {unknown[0]}"
        )
    return assignment


def split_records(source, destinations, key_of_header):
    """Stream a FASTA into per-chunk files; ``key_of_header`` returns a chunk or None."""
    handle_out = None
    with open(source, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                handle_out = destinations[key_of_header(line)]
            handle_out.write(line)


def split_gff(source, destinations, assignment):
    with open(source, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                for out in destinations.values():
                    out.write(line)
                continue
            if not line.strip():
                continue
            destinations[assignment[line.split("\t", 1)[0]]].write(line)


def write_chunks(nucleotide, proteins, gff, assignment, directory):
    """Write chunk_<n>.fna/.faa/.gff under ``directory``; return the chunk indices."""
    indices = sorted(set(assignment.values()))
    files = {}
    try:
        for kind in ("fna", "faa", "gff"):
            files[kind] = {
                index: open(directory / f"chunk_{index}.{kind}", "w", encoding="utf-8")
                for index in indices
            }
        split_records(nucleotide, files["fna"], lambda line: assignment[first_token(line)])
        split_records(
            proteins, files["faa"], lambda line: assignment[protein_contig(first_token(line))]
        )
        split_gff(gff, files["gff"], assignment)
    finally:
        for group in files.values():
            for handle in group.values():
                handle.close()
    return indices


def merge_tables(tables, output):
    """Concatenate AMRFinderPlus tables, writing the header once."""
    header = None
    partial = Path(f"{output}.partial")
    with open(partial, "w", encoding="utf-8") as destination:
        for table in tables:
            with open(table, encoding="utf-8") as handle:
                table_header = handle.readline()
                if not table_header:
                    raise ValueError(f"AMRFinderPlus wrote an empty table: {table}")
                if header is None:
                    header = table_header
                    destination.write(header)
                elif table_header != header:
                    raise ValueError(f"AMRFinderPlus table headers differ: {table}")
                shutil.copyfileobj(handle, destination)
    os.replace(partial, output)


def amrfinder_command(nucleotide, proteins, gff, output, extra):
    return [
        "amrfinder",
        "--nucleotide", str(nucleotide),
        "--protein", str(proteins),
        "--gff", str(gff),
        *extra,
        "--output", str(output),
    ]


def count_proteins(proteins_path):
    with open(proteins_path, encoding="utf-8") as handle:
        return sum(1 for line in handle if line.startswith(">"))


def run(args, extra):
    total = count_proteins(args.protein)
    if total <= args.chunk_threshold:
        print(f"run_amrfinder: {total} proteins, running amrfinder once", file=sys.stderr)
        if args.plan_only:
            return 0
        subprocess.run(
            amrfinder_command(args.nucleotide, args.protein, args.gff, args.output, extra),
            check=True,
        )
        return 0

    counts = proteins_per_contig(args.protein)
    assignment = plan_chunks(contig_order(args.nucleotide), counts, args.chunk_proteins)
    chunk_total = len(set(assignment.values()))
    print(
        f"run_amrfinder: {total} proteins exceed {args.chunk_threshold}; "
        f"running amrfinder on {chunk_total} contig chunks of at most {args.chunk_proteins} proteins",
        file=sys.stderr,
    )
    if args.plan_only:
        return 0

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    workdir = Path(tempfile.mkdtemp(prefix=f".{output.name}.chunks.", dir=output.parent))
    try:
        indices = write_chunks(args.nucleotide, args.protein, args.gff, assignment, workdir)
        tables = []
        for index in indices:
            table = workdir / f"chunk_{index}.tsv"
            print(f"run_amrfinder: chunk {index + 1}/{chunk_total}", file=sys.stderr)
            subprocess.run(
                amrfinder_command(
                    workdir / f"chunk_{index}.fna",
                    workdir / f"chunk_{index}.faa",
                    workdir / f"chunk_{index}.gff",
                    table,
                    extra,
                ),
                check=True,
            )
            tables.append(table)
            # The chunk inputs are no longer needed once its table exists.
            for suffix in ("fna", "faa", "gff"):
                (workdir / f"chunk_{index}.{suffix}").unlink()
        merge_tables(tables, output)
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
    return 0


def positive_int(value):
    number = int(value)
    if number <= 0:
        raise argparse.ArgumentTypeError(f"must be positive, got {value}")
    return number


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    extra = []
    if "--" in argv:
        split = argv.index("--")
        argv, extra = argv[:split], argv[split + 1:]
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--nucleotide", required=True)
    parser.add_argument("--protein", required=True)
    parser.add_argument("--gff", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--chunk-threshold", type=positive_int, default=1_200_000,
                        help="chunk only when the protein count exceeds this")
    parser.add_argument("--chunk-proteins", type=positive_int, default=250_000,
                        help="maximum proteins per chunk")
    parser.add_argument("--plan-only", action="store_true",
                        help="report whether the input would be chunked, run nothing")
    args = parser.parse_args(argv)
    return run(args, extra)


if __name__ == "__main__":
    sys.exit(main())
