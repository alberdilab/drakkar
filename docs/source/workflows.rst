Workflow guide
==============

This page covers the analysis workflows in DRAKKAR: the complete pipeline and
the module-level commands used to run specific stages independently.

Workflow overview
-----------------

.. list-table::
   :header-rows: 1
   :widths: 18 42 40

   * - Command
     - Purpose
     - Typical outputs
   * - ``drakkar complete``
     - Run the main workflow end-to-end from reads to downstream products.
     - Full output tree across preprocessing, cataloging, profiling,
       annotation, and optional expression.
   * - ``drakkar preprocessing``
     - Clean reads and optionally remove host DNA.
     - Cleaned read files, preprocessing summaries, microbial fraction, and
       optional Nonpareil outputs.
   * - ``drakkar cataloging``
     - Assemble reads, bin contigs, and summarize the MAG catalog.
     - Assemblies, bins, bin metadata, and ``cataloging.tsv``.
   * - ``drakkar profiling``
     - Dereplicate MAGs and quantify genomes or pangenomes across samples.
     - Dereplicated genomes, abundance tables, and profiling outputs.
   * - ``drakkar annotating``
     - Annotate MAGs taxonomically and functionally.
     - Taxonomy tables plus gene- and cluster-level annotation tables.
   * - ``drakkar amr``
     - Reconcile assembly-level AMRFinderPlus and CARD/RGI calls and attach
       geNomad mobility context.
     - Lossless evidence, reconciled loci, drug-class, mobility, QC, and
       provenance tables under ``amr/``.
   * - ``drakkar expressing``
     - Map metatranscriptomes to annotated genes.
     - Gene expression tables under ``expressing/``.
   * - ``drakkar dereplicating``
     - Run dereplication only, without read mapping.
     - Dereplicated genomes in ``dereplicating/final``.
   * - ``drakkar inspecting``
     - Run microdiversity and mapping inspection steps.
     - Inspection outputs derived from MAGs, coverage tables, and BAM files.

Complete workflow
-----------------

Run the full pipeline in sequence:

.. code-block:: console

   $ drakkar complete -f input_info.tsv -o drakkar_output -m individual -t genomes

Options:

- ``-i/--input``: input directory for reads.
- ``-f/--file``: sample info table (TSV, CSV, or semicolon-separated), with
  read pairs provided either as ``rawreads1``/``rawreads2`` or as an ENA/SRA
  ``accession``.
- ``-o/--output``: output directory.
- ``-r/--reference``: local path, URL, or NCBI genome assembly accession such
  as ``GCF_000001405.40`` for a host reference genome used in preprocessing.
- ``-x/--reference-index``: local path or URL to a tarball containing a host
  reference FASTA and Bowtie2 index files; incompatible with ``-r/--reference``.
- ``-m/--mode``: assembly modes such as ``individual`` and ``all``.
- ``-b/--binners``: comma-separated binners for cataloging
  (``metabat``, ``maxbin``, ``semibin``, ``comebin``; default: all).
- ``-t/--type``: profiling type (``genomes`` or ``pangenomes``; see
  :ref:`pangenomes-workflow` for ``pangenomes`` and its ``--pangenome-*``
  options).
- ``--annotation-type``: comma-separated annotation targets. See *Annotating*
  below for the full set.
- ``--annotation-evalue``: maximum fallback e-value for applicable merged gene
  annotation hits (default: ``1e-10``); sources with native cutoffs retain
  those policies.
- ``--annotation-identity``: minimum percent identity for merged gene
  annotation hits with identity values, currently VFDB/MMseqs hits
  (default: ``50``).
- ``--annotation-query-coverage``: minimum VFDB/MMseqs query coverage as a
  fraction from 0 to 1 (default: ``0.5``).
- ``--annotation-target-coverage``: minimum VFDB/MMseqs target coverage as a
  fraction from 0 to 1 (default: ``0.5``).
- ``--min-completeness`` / ``--max-contamination`` / ``--min-bin-length`` /
  ``--max-bin-length``: bin filtering thresholds applied by Binette during
  cataloging. See *Cataloging* below.
- ``-c/--multicoverage``: enable multicoverage mapping.
- ``--fraction``: compute microbial fraction with SingleM.
- ``--nonpareil``: estimate metagenomic coverage and diversity with Nonpareil.
- ``--subsample``: reduce raw read depth before sanitizing and filtering;
  accepts a fraction (``0.25``), target pairs (``50M``), or total bases
  (``10Gb``) per sample. See :ref:`subsampling-reads`.
- ``--platform``: sequencing platform of the input reads, either ``illumina``
  (default) or ``bgi``. See :ref:`sequencing-platforms`.
- ``-a/--ani``: dRep ANI threshold (default: ``0.98``).
- ``-e/--env_path``: shared Conda environment directory.
- ``-p/--profile``: Snakemake profile (default: ``slurm``).
- ``--overwrite``: delete a locked output directory and rerun from scratch.
- ``--skip-benchmark``: skip SLURM resource benchmark collection after the run.
- ``--memory-multiplier N`` / ``--time-multiplier N``: scale per-rule resource
  requests before the configured caps are applied.
- ``--snakemake-*`` / ``--slurm-*``: Snakemake and SLURM override flags. See
  :ref:`snakemake-slurm-management` in :doc:`operations`.

Module reference
----------------

Preprocessing
^^^^^^^^^^^^^

Quality filters reads, optionally removes host DNA, and writes cleaned reads
and preprocessing summaries.

.. code-block:: console

   $ drakkar preprocessing -i /path/to/reads -o drakkar_output -r host.fna

Options:

- ``-i/--input``: input directory for raw reads.
- ``-f/--file``: sample info table, with read pairs provided either as
  ``rawreads1``/``rawreads2`` or as an ENA/SRA ``accession``.
- ``-o/--output``: output directory.
- ``-r/--reference``: local path, URL, or NCBI genome assembly accession such
  as ``GCF_000001405.40`` for a host reference genome file.
- ``-x/--reference-index``: local path or URL to a tarball containing a host
  reference FASTA and Bowtie2 index files; incompatible with ``-r/--reference``.
- ``--fraction``: compute microbial fraction with SingleM after preprocessing.
- ``--nonpareil``: estimate metagenomic coverage and diversity with Nonpareil.
- ``--subsample``: reduce raw read depth before sanitizing and filtering;
  accepts a fraction (``0.25``), target pairs (``50M``), or total bases
  (``10Gb``) per sample. See :ref:`subsampling-reads`.
- ``--platform``: sequencing platform of the input reads, either ``illumina``
  (default) or ``bgi``. See :ref:`sequencing-platforms`.
- ``-e/--env_path``: shared Conda environment directory.
- ``-p/--profile``: Snakemake profile.
- ``--overwrite``: delete a locked output directory and rerun from scratch.
- ``--skip-benchmark`` / ``--memory-multiplier`` / ``--time-multiplier`` /
  ``--snakemake-*`` / ``--slurm-*``: see :ref:`snakemake-slurm-management`.

.. _subsampling-reads:

Read subsampling
^^^^^^^^^^^^^^^^

Subsampling happens first, before ``--sanitize`` and fastp. A pair count or
total-base target larger than the input keeps the sample unchanged. The same
fixed seed (11) selects mates from both files, and ``preprocessing.tsv`` records
the retained number of reads across R1 and R2 in ``reads_subsampled`` (``NA``
when unused). The sample table's optional ``subsample`` column overrides the
CLI value; blank or ``NA`` uses the CLI value, and samples with neither are
not subsampled. See :ref:`sequencing-platforms` for platform-specific read names.

.. _sequencing-platforms:

Sequencing platforms
^^^^^^^^^^^^^^^^^^^^

DRAKKAR reads paired-end short reads. Everything from assembly onwards is
platform-agnostic, but two preprocessing steps are not, so the platform is
declared with ``--platform`` on ``drakkar preprocessing`` and
``drakkar complete``. The default, ``illumina``, preserves the behaviour of
earlier releases.

**Adapters.** fastp trims paired-end adapters mainly by per-read overlap
analysis, and falls back to explicit sequences when no overlap is found.
``--platform`` selects that fallback pair:

.. list-table::
   :header-rows: 1

   * - Platform
     - R1 adapter
     - R2 adapter
   * - ``illumina``
     - ``AGATCGGAAGAGCACACGTCTGAACTCCAGTCA``
     - ``AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT``
   * - ``bgi``
     - ``AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA``
     - ``AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG``

**polyG trimming.** polyG tails are an artefact of Illumina two-colour
chemistry, where ``G`` means no signal. BGI/DNBSEQ uses four-colour cPAS and
does not produce them, so ``--trim_poly_g`` is only requested for
``--platform illumina``. Genuine homopolymer tails are clipped on both
platforms by ``--trim_poly_x``.

**Read names under** ``--sanitize``. ``seqkit pair`` matches mates on the
leading non-space characters of the read name. Raw BGI/DNBSEQ headers contain
no space and end in ``/1`` and ``/2``
(``@V300026712L2C001R0010000372/1``), so the mate suffix becomes part of the
identifier and no pair ever matches. With ``--platform bgi`` the suffix is
stripped before pairing. If a sanitize step ever yields no pairs the run now
stops with an explicit error rather than passing empty files downstream.

Reads fetched through the ``accession`` column are renamed by ENA/SRA and are
unaffected by the read-name issue, but still need the correct adapter setting.

A run applies one platform to every sample, so sequencing runs from different
platforms should be preprocessed separately and combined at the cataloging
step.

Cataloging
^^^^^^^^^^

Assembles reads, bins contigs into MAGs, generates bin metadata, and writes
``cataloging.tsv`` with assembly, mapping, and binning summary statistics.

.. code-block:: console

   $ drakkar cataloging -i /path/to/preprocessed -o drakkar_output -m individual

Options:

- ``-i/--input``: directory with preprocessed reads or compatible workflow input.
- ``-f/--file``: sample info table. See *Read resolution* below for how the
  workflow decides which reads to use for assembly and mapping.
- ``-o/--output``: output directory.
- ``-m/--mode``: assembly modes such as ``individual`` and ``all``.
- ``-b/--binners``: comma-separated binners to run
  (``metabat``, ``maxbin``, ``semibin``, ``comebin``; default: all).
- ``--min-completeness``: minimum completeness (%) for a bin to be kept by
  Binette (default: ``70``).
- ``--max-contamination``: maximum contamination (%) for a bin to be kept by
  Binette (default: ``10``).
- ``--min-bin-length`` (``--min-length``): minimum bin length in bp
  (default: ``200000``).
- ``--max-bin-length`` (``--max-length``): maximum bin length in bp
  (default: ``10000000``).
- ``-c/--multicoverage``: enable multicoverage mapping.
- ``-e/--env_path``: shared Conda environment directory.
- ``-p/--profile``: Snakemake profile.
- ``--overwrite``: delete a locked output directory and rerun from scratch.
- ``--skip-benchmark`` / ``--memory-multiplier`` / ``--time-multiplier`` /
  ``--snakemake-*`` / ``--slurm-*``: see :ref:`snakemake-slurm-management`.

Read resolution when using ``-f/--file``
"""""""""""""""""""""""""""""""""""""""""

When a sample info table is provided, cataloging resolves the reads to assemble
and map in the following priority order per sample:

1. **Explicit preprocessed columns** — if the table contains
   ``preprocessedreads1`` and ``preprocessedreads2`` columns for a sample,
   those paths are used directly. Both columns must be present together.

2. **Auto-detected preprocessed reads** — if no ``preprocessedreads1``/
   ``preprocessedreads2`` columns are supplied, DRAKKAR checks whether
   ``preprocessing/final/<sample>_1.fq.gz`` and the matching R2 file exist
   inside the output directory. If they do, those quality-filtered reads are
   used. This covers the standard case of running cataloging after
   preprocessing in the same output directory without changing the input file.

3. **Raw reads or accession** — if neither of the above is available,
   cataloging falls back to ``rawreads1``/``rawreads2`` paths or an ENA/SRA
   ``accession`` from the table.

This allows a single input file to carry assembly grouping (``assembly``) and
coverage grouping (``coverage``) metadata alongside raw read paths, while
cataloging automatically upgrades to quality-filtered reads whenever they are
available.

Profiling
^^^^^^^^^

Dereplicates MAGs and maps reads to estimate abundance, with optional microbial
fraction estimation.

.. code-block:: console

   $ drakkar profiling -b /path/to/bins -R reads.tsv -o drakkar_output

Options:

- ``-b/--bins_dir``: directory with MAG/bin FASTA files.
- ``-B/--bins_file``: file listing MAG/bin paths.
- ``-r/--reads_dir``: directory with reads.
- ``-R/--reads_file``: sample info table with reads, using either
  ``rawreads1``/``rawreads2`` or an ENA/SRA ``accession``.
- ``-o/--output``: output directory.
- ``-t/--type``: profiling type (``genomes`` or ``pangenomes``). The
  ``pangenomes`` type builds one pangenome per species cluster and accepts the
  ``--pangenome-*`` options described in :ref:`pangenomes-workflow`.
- ``-f/--fraction``: compute microbial fraction with SingleM.
- ``--subsample``: subsample supplied genome-profiling reads before mapping,
  SingleM, and input read/base counting. The optional ``subsample`` table
  column overrides this per sample; see :ref:`subsampling-reads`.
- ``-a/--ani``: dRep ANI threshold.
- ``-n/--ignore_quality``: pass ``--ignoreGenomeQuality`` to dRep.
- ``--skip-derep``: map the reads against every genome given, without
  dereplicating them first (genomes profiling only). Each genome stands as its
  own cluster, so the tables below list every input genome.
- ``-q/--quality``: CSV/TSV with genome, completeness, and contamination; use
  this instead of CheckM2.
- ``-e/--env_path``: shared Conda environment directory.
- ``-p/--profile``: Snakemake profile.
- ``--overwrite``: delete a locked output directory and rerun from scratch.
- ``--skip-benchmark`` / ``--memory-multiplier`` / ``--time-multiplier`` /
  ``--snakemake-*`` / ``--slurm-*``: see :ref:`snakemake-slurm-management`.

Genome profiling writes three tables to ``profiling_genomes/final/``:

- ``counts.tsv``: reads mapped to each dereplicated genome per sample.
- ``bases.tsv``: genome bases covered in each sample.
- ``mags.tsv``: metadata of the dereplicated genomes listed in the two tables
  above, with one row per genome and the columns ``magid``, ``completeness``,
  ``contamination``, ``size``, ``contigs``, ``longest_contig``, ``n50``,
  ``gc``, ``cluster``, ``cluster_members``, and ``score``. Completeness and
  contamination come from CheckM2 or from the file passed with ``-q/--quality``
  and are ``NA`` when ``-n/--ignore_quality`` is used without a quality file;
  ``cluster``, ``cluster_members`` (number of input bins collapsed into the
  cluster), and ``score`` come from dRep.

.. _pangenomes-workflow:

Pangenomes
^^^^^^^^^^

``drakkar profiling -t pangenomes`` (and ``drakkar complete -t pangenomes``)
builds one pangenome for every species cluster, that is, every dRep secondary
cluster with at least ``--pangenome-min-genomes`` genomes (default: ``5``). The
dereplication and the genome catalogue are shared with genomes profiling, so the
``profiling_genomes/`` tables are produced as well.

.. code-block:: console

   $ drakkar profiling -b /path/to/bins -R reads.tsv -o drakkar_output -t pangenomes

Add the optional steps with ``--pangenome-annotate`` and ``--pangenome-profile``:

.. code-block:: console

   $ drakkar profiling -b /path/to/bins -R reads.tsv -o drakkar_output -t pangenomes \
       --pangenome-annotate kegg,pfam,cazy --pangenome-profile

For each species cluster the workflow:

1. Predicts genes with Prodigal.
2. Groups the proteins of all genomes of the cluster into gene families with
   MMseqs2.
3. Optionally refines the families with the gene-neighbourhood graph: merging
   fragmented genes (vetoed by a conserved operon and checked by protein
   homology), splitting paralogs by gene neighbourhood, and flagging families on
   contigs that look foreign to the species.
4. Classifies every family as ``core``, ``soft_core``, ``shell`` or ``cloud``
   with a test that accounts for the CheckM2 completeness of each genome (see
   :ref:`pangenomes-classes`).
5. Optionally annotates the family representatives (``--pangenome-annotate``).
6. Optionally maps the metagenomic reads to the pangenome genes
   (``--pangenome-profile``) to report per-sample family presence and copy
   number.
7. Optionally adds the experimental strain layer (``--pangenome-strains``; see
   :ref:`pangenomes-strains`).

Clusters with fewer genomes than ``--pangenome-min-genomes`` are not built. They
only appear in ``final/summary.tsv`` with ``status`` set to
``below_min_genomes`` (zero families, and the mean completeness of their
genomes). If every cluster is below the minimum and ``--pangenome-profile`` is
set, the workflow stops with an error. ``--skip-derep`` is rejected together
with ``pangenomes``, because the species clusters come from dRep.

Pangenome options
~~~~~~~~~~~~~~~~~

All options belong to ``drakkar profiling`` and ``drakkar complete``. They are
ignored, with a warning, unless ``pangenomes`` is part of ``-t/--type``; the
read-profiling options are also ignored, with a warning, unless
``--pangenome-profile`` is set. Options that are on by default are switched off
with ``--no-pangenome-<name>``, for example ``--no-pangenome-split-paralogs``.
The strain options are ignored, with a warning, unless ``--pangenome-strains``
is set.

.. list-table::
   :header-rows: 1
   :widths: 34 12 54

   * - Option
     - Default
     - Meaning
   * - ``--pangenome-min-genomes``
     - ``5``
     - Minimum genomes in a species cluster to build and classify its
       pangenome (at least 2).
   * - ``--pangenome-identity``
     - ``0.80``
     - Minimum protein identity of an MMseqs2 family, in (0, 1].
   * - ``--pangenome-coverage``
     - ``0.80``
     - Minimum alignment coverage for family membership, in (0, 1].
   * - ``--pangenome-cov-mode``
     - ``0``
     - MMseqs2 coverage mode: ``0`` both sequences, ``1`` target, ``2`` query.
   * - ``--pangenome-sensitivity``
     - ``7.5``
     - MMseqs2 sensitivity, from 1 to 7.5.
   * - ``--pangenome-core``
     - ``0.95``
     - Frequency a family must reach to be core.
   * - ``--pangenome-softcore``
     - ``0.90``
     - Frequency used to separate soft core from the accessory classes.
   * - ``--pangenome-shell``
     - ``0.15``
     - Corrected frequency from which a family is shell instead of cloud.
   * - ``--pangenome-core-alpha``
     - ``0.05``
     - Significance level of the core and soft-core tests, in (0, 1).
   * - ``--pangenome-merge-fragments``
     - on
     - Merge fragmented genes and alternative forms of the same gene.
   * - ``--pangenome-split-paralogs``
     - on
     - Split multicopy families into conserved gene neighbourhoods.
   * - ``--pangenome-flag-contamination``
     - on
     - Flag families located on contigs foreign to the species.
   * - ``--pangenome-annotate``
     - none
     - Comma-separated sources to annotate the family representatives:
       ``kegg``, ``pfam``, ``cazy``.
   * - ``--pangenome-profile``
     - off
     - Map the reads to the pangenome gene catalogue and write per-sample
       presence and copy number.
   * - ``--pangenome-decoys``
     - ``related``
     - Decoy genomes in the mapping index: ``all``, ``related`` or ``none``
       (see :ref:`pangenomes-interpretation`).
   * - ``--pangenome-nr-identity``
     - ``0.99``
     - Genes of a family are collapsed at this nucleotide identity in the
       mapping catalogue, in (0.9, 1].
   * - ``--pangenome-min-read-identity``
     - ``0.95``
     - Minimum identity of a read to the gene it maps to; reads below it are
       discarded, in (0, 1].
   * - ``--pangenome-min-copy-number``
     - ``0.35``
     - Minimum copy number for a family to be present.
   * - ``--pangenome-min-core-depth``
     - ``3.0``
     - Minimum median depth of the core families to call a species detected in
       a sample.
   * - ``--pangenome-min-core-breadth``
     - ``0.5``
     - Minimum mean breadth of the core families to call a species detected.
   * - ``--pangenome-min-breadth``
     - ``0.25``
     - Minimum breadth of a family to be present.
   * - ``--pangenome-core-min-frequency``
     - ``0.95``
     - Corrected frequency a core family needs to count towards the species
       core depth (strict core).
   * - ``--pangenome-min-short-breadth``
     - ``0.75``
     - Minimum breadth of a short family to be present.
   * - ``--pangenome-strains``
     - off
     - Experimental. Add strain groups, per-sample strain proportions,
       co-occurrence tables and gene modules. Requires
       ``--pangenome-profile`` (see :ref:`pangenomes-strains`).
   * - ``--pangenome-strain-distance``
     - ``0.10``
     - Largest gene-content distance (fraction of genes not shared), in (0, 1),
       at which reference genomes are merged into one strain group.
   * - ``--pangenome-strain-min-core-depth``
     - ``10``
     - Minimum species core depth in a sample for it to be deconvolved
       (at least 0).
   * - ``--pangenome-strain-min-proportion``
     - ``0.05``
     - Smallest reported strain-group proportion; also the threshold at which a
       group counts as present in the co-occurrence tables, in (0, 0.5].
   * - ``--pangenome-strain-min-informative``
     - ``50``
     - Minimum number of informative variable families in a sample (at least
       5).

The family and classification options apply to every cluster. Breadths and
fractions must lie in [0, 1]. The thresholds must satisfy
``core > softcore > shell > 0`` and ``core <= 1``.

Further settings have no command-line flag. Three of them are general. Add them to the installed
``config.yaml`` (see ``drakkar config --edit``):

- ``PANGENOME_ANNOTATE_CHUNKS``: number of chunks the representatives are split
  into for the parallel ``hmmscan`` runs of KEGG and Pfam (default: ``32``,
  between 1 and 1000).
- ``PANGENOME_BATCH_GENOMES``: number of genomes processed together in one
  Slurm job; small clusters are packed into batches up to this size, and a
  larger cluster gets a batch of its own (default: ``60``).
- ``PANGENOME_PROFILE_MIN_SAMPLES``: a species only gets per-sample matrices in
  ``final/profile/`` if it is detected in at least this many samples (default:
  ``1``).

``PANGENOME_MIN_HOMOLOGY`` (default: ``0.3``) is a fourth config-only setting:
the minimum protein homology that a fragment merge must show.

The strain layer has further config-only thresholds, used only with
``--pangenome-strains``:

- ``PANGENOME_STRAIN_MIN_R_SQUARED`` (default: ``0.25``),
  ``PANGENOME_STRAIN_MIN_SUM_WEIGHTS`` (``0.5``) and
  ``PANGENOME_STRAIN_MAX_SUM_WEIGHTS`` (``2.0``): a sample whose fit has an
  R-squared below the first, or a ``sum_weights`` outside the other two, gets the
  status ``poor_fit``.
- ``PANGENOME_MODULE_MIN_COSENCE`` (``0.9``): minimum overlap (Jaccard index) of
  the sets of genomes carrying two families for them to be linked in a module.
- ``PANGENOME_MODULE_MIN_ADJACENT_FRACTION`` (``0.7``): minimum fraction of the
  genomes carrying both families in which they are close on the same contig.
- ``PANGENOME_MODULE_MIN_SIZE`` (``3``): minimum number of families in a module.
- ``PANGENOME_MODULE_MAX_GAP_GENES`` (``2``): maximum number of genes between
  two families for them to count as adjacent.

Pangenome outputs
~~~~~~~~~~~~~~~~~

Everything is written under ``profiling_pangenomes/``, except the profiling
summary that sits next to the other top-level tables.

``final/`` holds the tables of all species clusters concatenated:

- ``final/families.tsv.xz``: one row per gene family.
- ``final/genes.tsv.xz``: one row per gene, linking it to its family.
- ``final/summary.tsv``: one row per species cluster.

``families.tsv.xz`` has the columns ``cluster``, ``family``,
``representative`` (the gene that represents the family), ``n_genomes``
(genomes containing the family), ``n_genes``, ``observed_frequency``,
``expected_frequency_if_universal`` (mean completeness of the cluster genomes),
``corrected_frequency`` (observed divided by expected, at most 1),
``core_pvalue``, ``softcore_pvalue``, ``class`` (``core``, ``soft_core``,
``shell``, ``cloud`` or ``unclassified``), ``low_confidence``,
``mean_copy_number``, ``max_copy_number`` and ``n_paralog_genomes`` (genomes with
more than one copy). When contamination flagging is on, a ``flagged`` column
marks families that sit mainly on contigs foreign to the species.

``genes.tsv.xz`` has the columns ``cluster``, ``gene``, ``genome`` and
``family``.

``summary.tsv`` has the columns ``cluster``, ``n_genomes``, ``n_families``,
``n_core``, ``n_soft_core``, ``n_shell``, ``n_cloud``, ``n_unclassified``,
``mean_completeness`` and ``status`` (``ok`` or ``below_min_genomes``).

The same tables exist per species cluster in ``clusters/<cluster>/``, where
``<cluster>`` is the dRep secondary cluster name prefixed with ``C``:

- ``families.tsv``, ``genes.tsv`` and ``summary.tsv``: the cluster's rows of the
  tables above.
- ``matrix.tsv``: copy number of every family (rows) in every genome (columns);
  0 means absent.
- ``refinement.log``: the log of the refinement and classification steps.
- ``merge_fragments.tsv``, ``merge_rejected.tsv``, ``split_paralogs.tsv``,
  ``contigs.tsv`` and ``flags.tsv``: the merges, rejected merges and splits
  made, the foreign-contig test per contig, and the per-family flags. They are
  written only for the refinements that are switched on.
- ``annotations.tsv``: the annotation hits of the cluster's families, when
  ``--pangenome-annotate`` is set.

Annotation outputs (``--pangenome-annotate``)
.............................................

The representative of every family is annotated: KEGG orthologs and Pfam
domains with ``hmmscan``, CAZy families with dbCAN. The configured annotation
e-value, identity and coverage thresholds apply (see ``--annotation-evalue`` and
the related options). Results are in ``final/``:

- ``final/family_annotations.tsv.xz``: one row per family with the columns
  ``cluster``, ``family``, ``class``, ``n_genomes``, ``gene``, ``annotated``,
  ``n_hits``, ``ko``, ``ko_name``, ``pfam``, ``pfam_names``, ``cazy`` and
  ``best_source``. Multiple Pfam and CAZy entries are separated by ``;``.
- ``final/family_functions.tsv.xz``: one row per family and annotation hit.
- ``final/feature_by_class.tsv``: enrichment of each function (KO, Pfam domain
  or CAZy family) in accessory (shell and cloud) against core (core and
  soft-core) families, with a two-sided Fisher exact test and Benjamini-Hochberg
  correction per cluster and source. Columns: ``cluster``, ``source``,
  ``annotation_id``, ``annotation``, ``n_families``, one ``n_<class>`` column per
  class, ``frac_accessory``, ``odds_ratio``, ``p_value``, ``p_accessory``,
  ``p_core``, ``q_value`` and ``direction`` (``accessory`` or ``core`` when
  ``q_value`` is below 0.05, otherwise ``ns``). Only functions found in at least
  three families are tested. A ``__pooled__`` cluster row pools all species; it
  violates the independence assumption because related species share functions,
  so treat it as exploratory.

Profiling outputs (``--pangenome-profile``)
...........................................

The reads are mapped with Bowtie2 (end to end) to a catalogue of the pangenome
genes, collapsed at ``--pangenome-nr-identity`` within each family, plus the
decoy genomes. Reads with more mismatches than ``1 - --pangenome-min-read-identity``
allows are discarded.

- ``final/profile_species.tsv``: one row per species cluster and sample, with
  the columns ``sample``, ``cluster``, ``n_families``, ``n_core_families``,
  ``n_core_families_used``, ``core_depth`` (median depth of the core families
  used), ``core_breadth``, ``core_reads``, ``family_reads``, ``read_length``,
  ``detected`` and ``status``. A species is detected when ``core_depth`` and
  ``core_breadth`` reach ``--pangenome-min-core-depth`` and
  ``--pangenome-min-core-breadth``. ``status`` is ``core`` (strict core used),
  ``core_fallback`` (no family reaches ``--pangenome-core-min-frequency``, so
  all core families are used), ``soft_core_fallback`` or ``unassessable``.
- ``final/profile/<cluster>/profile_copy_number.tsv.xz``,
  ``profile_presence.tsv.xz`` and ``profile_breadth.tsv.xz``: matrices with the
  families as rows and the samples as columns. Copy number is the family depth
  relative to the median core depth of the species in that sample. Presence is
  1 or 0. Breadth is the fraction of the family covered. Clusters appear here
  only if detected in at least ``PANGENOME_PROFILE_MIN_SAMPLES`` samples.
- ``profiling_pangenomes.tsv`` (in the output directory): one row per sample with
  ``sample``, ``total_reads``, ``mapped_reads_catalogue``,
  ``mapped_reads_pangenome_genes``, ``mapped_reads_decoys``,
  ``fraction_pangenome_of_mapped``, ``mapped_reads_mapq2plus`` and
  ``fraction_multimapped``.

A family is present in a sample when the species is detected there and the family
has a copy number of at least ``--pangenome-min-copy-number`` and a breadth of
at least ``--pangenome-min-breadth``. Short families are judged by breadth alone
(at least ``--pangenome-min-short-breadth``).

.. _pangenomes-strains:

Strain layer (experimental)
...........................

.. warning::

   All the strain-layer outputs are experimental. The method has been checked
   only on simulated mixtures with known proportions (the worst proportion error
   was 4.5% at a noise level of 0.05) and in the first tests on real data. It
   has not been validated against ground truth beyond that. Treat the results as
   exploratory.

``--pangenome-strains`` (with ``--pangenome-profile``) adds, for every species
cluster, four steps on top of the read profiling:

1. **Strain groups.** The reference genomes of the cluster are grouped by
   average-linkage clustering (UPGMA) on their full gene-content distance, the
   fraction of the families carried by either genome that they do not share.
   Genomes closer than ``--pangenome-strain-distance`` (default ``0.10``) fall
   in the same group. MAG incompleteness can add about 0.05 to the distance
   within a true strain, so the default is not a strict identity cutoff.
2. **Strain proportions per sample.** In each sample the species' variable
   families (those absent from at least one genome) are modelled as a mixture:
   the copy number of a family is the fraction of the community that carries it.
   Non-negative least squares gives one weight per strain group, and the
   proportions are the weights rescaled to sum to 1.
3. **Dominance, co-occurrence and mixing.** Across the samples that fit well,
   which groups are present and dominant, which pairs of groups occur together
   or exclude each other, and how mixed the samples are.
4. **Gene modules and genomic islands.** Variable families that are carried by
   the same genomes and sit next to each other on the contigs are joined into
   modules, and each module is summarised as an island.

Samples are deconvolved only where the species is detected, its core depth is at
least ``--pangenome-strain-min-core-depth`` and there are at least
``--pangenome-strain-min-informative`` informative variable families. Each
sample gets one ``status``: ``not_detected``, ``low_depth``,
``too_few_informative``, ``single_group`` (the cluster has one strain group, so
there is nothing to apportion), ``poor_fit`` or ``ok``.

The tables are written under ``profiling_pangenomes/final/strains/``:

- ``strain_groups.tsv``: one row per genome with the columns ``genome``,
  ``cluster``, ``group``, ``group_size``, ``max_within_distance``,
  ``min_between_distance`` (the distance to the nearest other group; small
  values mean the groups are hard to tell apart in a mixture) and ``status``
  (``ok``, ``single_group`` or ``few_variable_families``).
- ``strain_samples.tsv``: one row per species cluster and sample with the
  columns ``sample``, ``cluster``, ``status``, ``core_depth``,
  ``n_informative`` (variable families used in the fit), ``sum_weights`` (the
  sum of the fitted weights before rescaling), ``residual``, ``r_squared``,
  ``n_groups_present``, ``dominant_group``, ``dominant_proportion`` and
  ``effective_strains`` (the effective number of strains in the sample).
- ``strain_proportions.tsv``: one row per sample and strain group with the
  columns ``sample``, ``cluster``, ``group``, ``proportion``, ``weight`` and
  ``identifiability``. Only ``ok`` samples have proportions.
- ``strain_dominance.tsv``: one row per cluster and group with ``cluster``,
  ``group``, ``n_samples_ok``, ``n_present``, ``prevalence``, ``n_dominant``,
  ``mean_proportion_when_present``, ``max_proportion`` and ``identifiability``.
- ``strain_cooccurrence.tsv``: one row per pair of groups with ``cluster``,
  ``group_a``, ``group_b``, the 2x2 counts ``n_both``, ``n_a_only``,
  ``n_b_only`` and ``n_neither``, ``expected_both``, ``odds_ratio``,
  ``p_value`` (two-sided Fisher exact test on presence), ``q_value``
  (Benjamini-Hochberg correction per cluster), ``relationship`` and
  ``spearman_proportion`` (Spearman correlation of the proportions). A group is
  present in a sample when its proportion reaches
  ``--pangenome-strain-min-proportion``; groups present in fewer than 3 samples
  are not tested.
- ``strain_mixing.tsv``: one row per cluster with ``cluster``, ``n_ok_samples``,
  ``n_single_strain``, ``n_mixed``, ``fraction_mixed``,
  ``median_effective_strains`` and ``median_residual``.
- ``gene_modules.tsv``: one row per family in a module with ``cluster``,
  ``module``, ``family``, ``class``, ``n_genomes`` and ``module_size``.
- ``gene_islands.tsv``: one row per module with ``cluster``, ``module``,
  ``n_families``, ``n_genomes_carrying``, ``mean_span_genes``,
  ``mean_length_nt``, ``n_contigs_split``, ``prevalence`` and ``class_mix``.

- ``module_profiles.tsv``: one row per module and sample with ``cluster``,
  ``module``, ``sample``, ``n_families``, ``n_assessable`` (families with a
  presence call in that sample), ``n_present``, ``fraction_present``,
  ``median_copy_number`` and ``call``. The call is ``present`` when the fraction
  of assessable families present is at least 0.8, ``absent`` when it is at most
  0.2, ``partial`` in between, and ``NA`` when the species is not detected or
  fewer than half of the module's families can be assessed.
- ``module_prevalence.tsv``: one row per module with ``cluster``, ``module``,
  ``n_families``, ``n_samples_assessable``, ``n_present``, ``n_partial``,
  ``n_absent``, ``prevalence`` and ``median_copy_number_when_present``.

Module profiles use the family-level read profiles directly, so, unlike the
strain proportions, they do not depend on choosing reference genomes.

Each cluster also has ``<cluster>/groups.tsv``, ``strain_samples.tsv``,
``strain_proportions.tsv``, ``modules.tsv`` and ``islands.tsv`` (the cluster's
rows of the tables above), plus ``group_profiles.tsv.xz`` (the family profile of
each group) and ``distances.tsv.xz`` (the genome-by-genome distance matrix).

.. _pangenomes-classes:

Family classes
~~~~~~~~~~~~~~

Genomes from metagenomes are incomplete, so a family absent from a few genomes
is not necessarily accessory. For each family DRAKKAR compares the number of
genomes that carry it with the number expected if the family were universal,
given the CheckM2 completeness of every genome (a Poisson-binomial test at
``--pangenome-core-alpha``):

- ``core``: the number of genomes is compatible with a family present in at
  least ``--pangenome-core`` of the genomes.
- ``soft_core``: rejected as core, but not rejected at ``--pangenome-softcore``.
- ``shell``: neither, with a completeness-corrected frequency of at least
  ``--pangenome-shell``.
- ``cloud``: the rest.
- ``unclassified``: the cluster has fewer genomes than
  ``--pangenome-min-genomes``.

.. _pangenomes-interpretation:

How to read the results
~~~~~~~~~~~~~~~~~~~~~~~

- **Small clusters give coarse classes.** With 5 or 6 genomes the core test
  cannot separate a family found in 4 of 5 genomes from a true core family, and
  no cloud class is possible below 7 genomes at the default shell cutoff: a
  family present in a single genome has a corrected frequency of at least 1/6
  (above 0.15). Enrichment tests (``feature_by_class.tsv``) have little power in
  such clusters.
- **Flags are a heuristic.** The ``flagged`` column marks families located mainly
  on contigs that share few families with the rest of the species (possible alien
  or contaminating contigs). Flags never change the class of a family; filter on
  them yourself if needed.
- **Species core depth uses strict core.** The core depth that every copy number
  is relative to is the median depth of the core families whose corrected
  frequency is at least ``--pangenome-core-min-frequency`` (default ``0.95``).
  The ``status`` column of ``profile_species.tsv`` tells when a fallback was
  used.
- **Copy number is relative and corrected for read ends.** End-to-end alignment
  lowers the depth at both ends of a gene, so the depth is corrected for read
  length. Families shorter than about two read lengths are flagged ``short`` and
  are judged by breadth, not by copy number.
- **False absences are possible.** Reads from strain alleles that differ from the
  catalogue by more than ``1 - --pangenome-min-read-identity`` are not counted.
- **Shared reads are split.** A read that matches near-identical genes of
  different families is assigned to one of them at random, so their depths are
  split. ``fraction_multimapped`` in ``profiling_pangenomes.tsv`` shows how
  common this is.
- **Empty means not detected, not zero.** The copy-number and presence matrices
  hold ``NA`` (empty) in the samples where the species is not detected.
  Breadth is reported for all samples.
- **Decoys.** The mapping index can contain genomes of other species so that
  their reads do not map to the pangenome genes. ``all`` adds the representative
  genome of every non-pangenome species cluster, ``related`` only those of the
  same dRep primary cluster as a pangenome species, and ``none`` adds no decoys.
  On a real dataset without decoys, low-abundance species were inflated by
  related taxa (a core depth of 81x against 15x) while their detection did not
  change. The full decoy set cost 4 to 6 times more mapping time and a 4 GB
  index. ``related`` is the default. On the same dataset it called the same
  species as ``all`` and kept the core depths within 0.2 to 6.7% of it (the
  low-abundance species gave 16x against 15x), with 5 decoy genomes instead of
  754 (16 Mbp instead of 2 Gbp) and a 96 MB index instead of 4 GB. It leaves
  some leakage from more distant relatives: the reads on the pangenome genes
  were 9 to 20% above those of ``all``, and about 5% of the family presence
  calls differed, always in the direction of calling slightly more families
  present. Use ``all`` when accuracy for low-abundance species matters more
  than time.

- **Strain layer: interpret with care.** These notes come from the first tests
  on real data, not from guarantees.

  - The groups use the full gene-content distance. In real species most genomes
    are distinct strains (typical pairwise distances of 0.35 to 0.5), and
    near-clonal pairs below about 0.1 are rare. Groups are therefore often single
    genomes, and with only 5 or 6 reference genomes the proportions mostly answer
    which reference genomes a sample is closest to, not how many strains it
    contains.
  - The deconvolution works best in samples with a clear dominant strain. A good
    fit had an ``r_squared`` of about 0.5, with the dominant genome carrying 85
    to 92% of the sample's variable families.
  - ``sum_weights`` near 1 means that the reference strains cover the community.
    On real data it was often above 1 (1.1 to 1.4) even for good fits, because
    incomplete or different references need extra weight. A deviation in either
    direction signals an imperfect fit, and ``poor_fit`` flags the extremes
    (``r_squared`` below 0.25 or ``sum_weights`` outside 0.5 to 2.0 by default).
  - ``poor_fit`` samples are reported with their diagnostics but without
    proportions, and the co-occurrence tables ignore them. Samples below
    ``--pangenome-strain-min-core-depth`` (default 10x) are not deconvolved.
  - Proportions are compositional (they sum to 1), so negative correlations are
    partly built in. The Fisher test on presence is the primary co-occurrence
    statistic. Co-occurrence needs many samples: it has low power with few, and
    groups present in fewer than 3 samples are not tested.
  - On a species with 206 reference genomes, nearly all groups were single
    genomes and only 4 of 15 detected sample and species combinations gave an
    ``ok`` fit (``r_squared`` 0.42 to 0.67). The others were ``poor_fit``,
    because a mixture of single reference genomes cannot reproduce a sample that
    carries several divergent strains. Treat proportions on such species as
    exploratory, and prefer the per-sample module profiles.
  - Modules are built from the variable families, which at small genome numbers
    include families of the core class that are found in all but a few genomes.
    The biggest modules were typically private mobile-element islands (phage,
    conjugative transfer, restriction-modification and defence systems) carried
    by a single genome.

Annotating
^^^^^^^^^^

Annotates the MAGs it is given taxonomically and/or functionally. It neither
dereplicates them nor reads any sequencing reads: pass the dereplicated genomes
(for example ``profiling_genomes/drep/dereplicated_genomes``) to annotate a
catalogue, or every genome to annotate them all.
When taxonomy annotation is enabled, DRAKKAR also writes
``annotating/bacteria.tree`` and, when archaeal MAGs are present,
``annotating/archaea.tree`` by pruning GTDB-Tk classify trees down to the
input genomes only.

.. code-block:: console

   $ drakkar annotating -b /path/to/mags -o drakkar_output --annotation-type taxonomy,function

.. code-block:: console

   $ drakkar annotating -b /path/to/mags -o drakkar_output --annotation-type genes

The full NCBIfam library is selected explicitly:

.. code-block:: console

   $ drakkar annotating -b /path/to/mags -o drakkar_output --annotation-type kegg,pfam,ncbifam

To produce a complete, directly consumable input for gifter's multi-genome
evaluator, select the dedicated bundle:

.. code-block:: console

   $ drakkar annotating -b /path/to/mags -o drakkar_output --annotation-type gifter

This bundle runs only ``kegg,cazy,pfam,ncbifam,tigrfam`` and writes
``annotating/gifter_input.tsv.xz`` after the lossless gene table. It does not
contain gifter's marker list or any trait/route logic.

Options:

- ``-b/--bins_dir``: directory with MAG/bin FASTA files.
- ``-B/--bins_file``: file listing MAG/bin paths.
- ``-o/--output``: output directory.
- ``--annotation-type``: comma-separated annotation targets:

  - ``taxonomy``: run GTDB-Tk taxonomy.
  - ``function``: run the established default functional components below.
  - ``genes``: run only gene-level components
    (``kegg,cazy,pfam,virulence,amr,card,signalp``).
  - ``gifter``: run the generic evidence sources needed by gifter
    (``kegg,cazy,pfam,ncbifam,tigrfam``) and create the gene-resolved gifter
    input projection.
  - ``kegg``: KEGG ortholog HMM annotation.
  - ``cazy``: CAZy HMM annotation.
  - ``pfam``: PFAM HMM annotation.
  - ``ncbifam``: full NCBIfam/PGAP profile-HMM annotation using exact,
    versioned NCBI accessions. This large source is opt-in and is not added by
    either the ``function`` or ``genes`` bundle.
  - ``tigrfam``: legacy release 15.0 TIGRFAM profile-HMM annotation using exact
    unversioned accessions and native trusted cutoffs. This is distinct from
    NCBIfam's versioned TIGR accessions and is opt-in outside ``gifter``.
  - ``virulence`` (alias: ``vfdb``): VFDB-based virulence annotation.
  - ``amr``: AMRFinderPlus annotation of acquired resistance genes.
  - ``card`` (alias: ``rgi``): CARD/RGI annotation of resistance determinants.
  - ``signalp``: signal peptide prediction.
  - ``dbcan``: dbCAN/CGC annotation.
  - ``antismash``: biosynthetic cluster annotation.
  - ``defense``: DefenseFinder systems and genes.
  - ``mobile`` (alias: ``genomad``): geNomad mobile and viral regions.
  - ``network``: metabolic network reconstruction.

Structure annotation with Foldseek/ProstT5 remains work in progress. It is not
an available ``--annotation-type`` in Drakkar 2.0.0, and the experimental
database preparation command is not exposed by the CLI.

- ``--gtdb-version``: GTDB release number for taxonomy annotation. DRAKKAR uses
  ``GTDB_DB_<version>`` from ``config.yaml``; if omitted, it uses ``GTDB_DB``.
- ``--annotation-evalue``: maximum fallback e-value for applicable merged gene
  annotation hits (default: ``1e-10``); sources with native cutoffs retain
  those policies.
- ``--annotation-identity``: minimum percent identity for merged gene
  annotation hits with identity values, currently VFDB/MMseqs hits
  (default: ``50``).
- ``--annotation-query-coverage``: minimum VFDB/MMseqs query coverage as a
  fraction from 0 to 1 (default: ``0.5``).
- ``--annotation-target-coverage``: minimum VFDB/MMseqs target coverage as a
  fraction from 0 to 1 (default: ``0.5``).

These four options only affect sources that publish no curated cutoff of their
own, which in a supported run means VFDB and the small minority of KOs with no
KOfam threshold. KEGG, Pfam, NCBIfam, TIGRFAM, CAZy, AMRFinderPlus, CARD/RGI, SignalP and
DefenseFinder keep their native, model-specific acceptance rules. See :ref:`annotation-thresholds` for
each source's rule, the published evidence behind the defaults, and guidance on
when to tighten them.

- ``-e/--env_path``: shared Conda environment directory.
- ``-p/--profile``: Snakemake profile.
- ``--overwrite``: delete a locked output directory and rerun from scratch.
- ``--skip-benchmark`` / ``--memory-multiplier`` / ``--time-multiplier`` /
  ``--snakemake-*`` / ``--slurm-*``: see :ref:`snakemake-slurm-management`.

.. _annotation-staleness:

Reusing an output directory after an upgrade
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The Snakemake profiles use ``rerun-trigger: mtime``, so Snakemake reruns a job
only when an input file is newer than its output. It does not notice that the
requested annotation sources changed, or that the code producing a source
changed. Both would leave the per-MAG tables in ``annotating/final/`` in place,
and because those tables are what the merged ``.xz`` files are built from,
deleting only a source directory such as ``annotating/amr/`` changes nothing:
Snakemake reasons backwards from missing outputs, so it never discovers that
the source needs rebuilding.

Drakkar therefore compares ``annotating/annotation_manifest.yaml`` against the
run about to start and stops if the annotation sources or the Drakkar version
differ while tables built with the earlier setup are still present. The message
lists the affected tables. Either pass ``--rebuild-stale-annotations`` to
delete them (and their QC files) and rebuild them with the current setup, or
pass ``--allow-annotation-change`` to keep them as they are.

``--rebuild-stale-annotations`` is the recommended way to continue. It removes
only the files the check lists as stale, so nothing is deleted when the setup
did not change and the flag can safely be passed on every run:

- the per-MAG ``annotating/final/*_genes.tsv`` and ``*_clusters.tsv`` tables
  that the changed sources feed, and their ``.qc.json`` files;
- the merged ``gene_annotations.tsv.xz``, ``gifter_input.tsv.xz`` and
  ``cluster_annotations.tsv.xz`` tables, at the same level.

Per-source search results (``annotating/kegg/``, ``annotating/pfam/`` and so
on) are never removed, so only the sources that actually changed are recomputed.
A changed gene source invalidates only the gene tables, a changed cluster
source only the cluster tables, and a Drakkar version change both.

.. code-block:: console

   $ drakkar annotating -o drakkar_output --annotation-type kegg,cazy,pfam --rebuild-stale-annotations

If both ``--rebuild-stale-annotations`` and ``--allow-annotation-change`` are
given, ``--allow-annotation-change`` wins and nothing is deleted.

To do the same by hand, rebuilding gene annotations without discarding cluster
annotations or the per-source searches that have not changed:

.. code-block:: console

   $ rm -f drakkar_output/annotating/final/*_genes.tsv
   $ rm -f drakkar_output/annotating/final/*_genes.qc.json
   $ rm -f drakkar_output/annotating/gene_annotations.tsv.xz
   $ rm -f drakkar_output/annotating/gifter_input.tsv.xz

Existing KEGG, Pfam, CAZy, VFDB and SignalP outputs are reused, so only the
sources that actually changed are recomputed.

Output behavior for partial functional runs:

- ``annotating/gene_annotations.tsv.xz`` is generated when any gene-level
  source is selected
  (``kegg,cazy,pfam,ncbifam,tigrfam,virulence,amr,card,signalp,defense``).
- ``annotating/gifter_input.tsv.xz`` is generated only when the ``gifter``
  bundle is selected.
- ``annotating/cluster_annotations.tsv.xz`` is generated when any cluster-level
  source is selected (``dbcan,antismash,defense,mobile``).
- Merged tables are still generated from the available sources when only a
  subset of functional components is selected. Only explicitly enabled
  sources are read; leftover source files from an earlier partial run are
  ignored.
- Functional runs also write ``annotating/annotation_manifest.yaml`` and
  ``annotating/annotation_qc.tsv``.

``gene_annotations.tsv.xz`` is a long-form table with one row per retained
gene/source hit instead of one row per gene. A ``source=prodigal`` row keeps
every predicted gene in the table, while functional sources can contribute
several ranked rows. Use ``(mag, gene)`` as the gene key and
``(mag, gene, source, hit_rank)`` as the row key. ``is_primary`` marks rank 1
without discarding lower-ranked accepted evidence.

See :doc:`annotation_tables` for a before/after example, the exact ordered
schema and data types, source/method/evidence values, source-specific
``details`` fields, a complete 1.x-to-2.0 migration map, and pandas/R examples.

KOfam acceptance always requires the configured release's ``ko_list``. If the
cutoff table is missing or empty, Drakkar stops with a database-reinstallation
message rather than substituting a different scientific filter.

``cluster_annotations.tsv.xz`` contains one row per retained region or system.
Its stable columns are ``mag``, ``cluster_id``, ``contig``, ``start``, ``end``,
``source``, ``method``, ``evidence``, ``type``, ``gene_count``, ``substrate``,
``gene_functions``, ``pul_id``, and ``details``. Treat
``(mag, source, cluster_id)`` as the unique cluster key. ``details`` preserves
the complete native summary record, and source schema changes fail loudly
instead of producing blank columns.

The annotation sidecars provide run-level auditability:

- ``annotation_manifest.yaml`` records Drakkar's version, enabled sources,
  filters, configured tool modules and Conda dependencies, database paths and
  available installation checksums, plus checksums of the final annotation
  tables.
- ``annotation_qc.tsv`` reports per-MAG/source input records, retained records,
  rejected records when Drakkar performs the filtering, missing mappings or
  coordinates, unique genes/clusters, and whether filtering occurred upstream
  or during merging. A blank rejected count means the upstream tool emitted
  only accepted calls, so the rejected total is unavailable.

The 2.0 gene table is intentionally not append- or column-compatible with 1.x.
Regenerate the annotation outputs after upgrading; do not concatenate old and
new tables. The complete migration procedure, including the required VFDB
mapping rebuild, is documented under :ref:`migrating-gene-tables-2`.

.. _amr-workflow:

Assembly AMR and mobility context
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``drakkar amr`` is the assembly-level resistome workflow. It runs
AMRFinderPlus in combined nucleotide/protein/GFF mode, CARD's RGI in contig
mode, and geNomad for plasmid, virus, and provirus context. It is separate from
``drakkar annotating --annotation-type amr``: the latter retains the historical
NCBIfam-AMRFinder HMM gene annotation, while this command preserves two native
AMR callers and reconciles their coordinates for statistical analysis.

Both commands now run the same two callers. They differ in scope and in what
they produce. ``drakkar annotating --annotation-type amr,card`` works per MAG
and emits gene-level rows into ``gene_annotations.tsv.xz``, keeping each
caller's evidence as its own row. ``drakkar amr`` works per assembly, adds
AMRFinderPlus point-mutation detection through a curated ``organism``,
reconciles the two callers' coordinates into loci, and attaches geNomad
mobility context. Use the annotation targets for per-MAG functional profiling,
and this command when the resistome itself is the result. See
:ref:`annotation-thresholds` for each caller's acceptance rule.

Run it on a flat FASTA directory, one assembly folder per sample, or an
existing Drakkar output containing ``cataloging/megahit``:

.. code-block:: console

   $ drakkar amr -i assemblies/ -o amr_output
   $ drakkar amr -i existing_drakkar_output -o amr_output

Directory discovery accepts ``.fa``, ``.fna``, and ``.fasta`` files, including
``.gz`` forms. A nested folder is accepted when it contains an unambiguous
``<assembly>.fna``, ``final.contigs.fa``, or exactly one FASTA. Discovery only
examines the input directory and its immediate children; it does not silently
select a FASTA from a deeper, ambiguous tree.

For explicit metadata, pass a tab-, comma-, or semicolon-separated manifest:

.. code-block:: text

   assembly_id  assembly_path                  assembly_type  organism
   sample_1     assemblies/sample_1.fna        metagenome
   isolate_2    assemblies/isolate_2.fna.gz    isolate        Escherichia_coli

``assembly_id`` and ``assembly_path`` are required. Relative assembly paths are
resolved from the manifest's directory. ``assembly_type`` is either
``metagenome`` or ``isolate`` and controls Prodigal mode and RGI's
``--low_quality`` behavior; a missing value uses ``--assembly-type``
(``metagenome`` by default). ``organism`` is optional and, when provided, must
be an organism value accepted by the installed AMRFinderPlus database. IDs may
contain letters, numbers, dots, underscores, and hyphens. First-token FASTA
contig IDs must be unique within an assembly.

.. code-block:: console

   $ drakkar amr -f assemblies.tsv -o amr_output

Before launching, install the two managed AMR databases (or include them in a
full ``drakkar database update --yes``):

.. code-block:: console

   $ drakkar database update amrfinderplus card --yes

Then confirm these configured paths with ``drakkar config --view``:

- ``AMRFINDER_DB``: an installed AMRFinderPlus database directory.
- ``CARD_DB``: the parent directory in which ``rgi load --local`` created a
  populated ``localDB`` directory.
- ``GENOMAD_DB``: the installed geNomad database directory.

These resources are deliberately separate from ``AMR_DB``, which is the HMM
release used by the older annotation component. The managed AMRFinderPlus
installer downloads the database compatible with the bundled 4.2.x tool and
indexes it; the CARD installer verifies the archive version and creates the
release-local ``localDB`` with RGI. The preflight check stops on an unset or
incomplete AMR-workflow database.

Calling and reconciliation options include:

- ``--rgi-alignment-tool DIAMOND|BLAST`` (default: ``DIAMOND``).
- ``--rgi-include-loose`` to retain Loose calls; otherwise RGI's Perfect and
  Strict calls are used.
- ``--rgi-include-nudge`` to let RGI promote qualifying Loose calls to Strict.
- ``--genomad-preset default|conservative|relaxed``.
- ``--genomad-splits N`` (default: ``GENOMAD_SPLITS`` in ``config.yaml``).
- ``--locus-overlap FRACTION`` (default: ``0.8``).

AMRFinderPlus and RGI rows remain independent in ``amr_hits.tsv.xz``, including
their native record as JSON in ``raw_details``. Calls from different tools are
assigned to the same locus only when they are on the same contig, have
compatible strands, and their overlap covers at least ``--locus-overlap`` of
the shorter call. Gene and drug-class agreement are reported separately;
coordinate overlap is not treated as ontology equivalence.

The principal outputs are:

- ``amr/amr_hits.tsv.xz``: one row per retained caller hit, with ``locus_id``.
- ``amr/amr_loci.tsv.xz``: coordinate-reconciled loci and support status.
- ``amr/amr_drug_classes.tsv.xz``: one locus/hit/drug-class row without
  manufacturing class-to-subclass pairings.
- ``amr/mobility_regions.tsv.xz``: geNomad plasmid, virus, and provirus regions.
- ``amr/amr_mobility.tsv.xz``: locus-to-region overlaps.
- ``amr/assembly_summary.tsv`` and ``amr/amr_qc.tsv``: per-assembly counts,
  including assemblies with zero retained AMR calls.
- ``amr/assemblies/<assembly>/digest.tsv``: one analysis-ready digest per
  assembly.
- ``amr/manifest.yaml``: input checksums and sizes, parameters, software and
  database releases, plus final table checksums and row counts.

A locus with no geNomad overlap is labelled ``unclassified``. This means no
plasmid or viral context was detected; it must not be interpreted as confirmed
chromosomal context.

Expressing
^^^^^^^^^^

Maps metatranscriptomic reads to annotated genes to quantify expression.

.. code-block:: console

   $ drakkar expressing -b /path/to/mags -R transcriptome.tsv -o drakkar_output

Options:

- ``-b/--bins_dir``: directory with MAG/bin FASTA files.
- ``-B/--bins_file``: file listing MAG/bin paths.
- ``-r/--reads_dir``: directory with transcriptome reads.
- ``-R/--reads_file``: transcriptome sample table, using either
  ``rawreads1``/``rawreads2`` or an ENA/SRA ``accession``.
- ``--subsample``: subsample each sample's metatranscriptome reads before
  mapping and gene counting. The optional ``subsample`` table column
  overrides the CLI value; see :ref:`subsampling-reads`.
- ``-o/--output``: output directory.
- ``-e/--env_path``: shared Conda environment directory.
- ``-p/--profile``: Snakemake profile.
- ``--overwrite``: delete a locked output directory and rerun from scratch.
- ``--skip-benchmark`` / ``--memory-multiplier`` / ``--time-multiplier`` /
  ``--snakemake-*`` / ``--slurm-*``: see :ref:`snakemake-slurm-management`.

Dereplicating
^^^^^^^^^^^^^

Runs only the dereplication step and outputs dereplicated genomes to
``dereplicating/final``.

.. code-block:: console

   $ drakkar dereplicating -b /path/to/bins -o drakkar_output

Options:

- ``-b/--bins_dir``: directory with MAG/bin FASTA files.
- ``-B/--bins_file``: file listing MAG/bin paths.
- ``-o/--output``: output directory.
- ``-a/--ani``: dRep ANI threshold.
- ``-n/--ignore_quality``: pass ``--ignoreGenomeQuality`` to dRep.
- ``-q/--quality``: CSV/TSV with genome, completeness, and contamination; use
  this instead of CheckM2.
- ``-e/--env_path``: shared Conda environment directory.
- ``-p/--profile``: Snakemake profile.
- ``--overwrite``: delete a locked output directory and rerun from scratch.
- ``--skip-benchmark`` / ``--memory-multiplier`` / ``--time-multiplier`` /
  ``--snakemake-*`` / ``--slurm-*``: see :ref:`snakemake-slurm-management`.

Inspecting
^^^^^^^^^^

Runs microdiversity and mapping inspection workflows.

.. code-block:: console

   $ drakkar inspecting -b /path/to/mags -m /path/to/bams -c coverage.tsv -o drakkar_output

Options:

- ``-b/--bins_dir``: directory with MAG/bin FASTA files.
- ``-B/--bins_file``: file listing MAG/bin paths.
- ``-m/--mapping_dir``: directory with BAM files.
- ``-c/--cov_file``: coverage table per genome per sample.
- ``-o/--output``: output directory.
- ``-e/--env_path``: shared Conda environment directory.
- ``-p/--profile``: Snakemake profile.
- ``--overwrite``: delete a locked output directory and rerun from scratch.
- ``--skip-benchmark`` / ``--memory-multiplier`` / ``--time-multiplier`` /
  ``--snakemake-*`` / ``--slurm-*``: see :ref:`snakemake-slurm-management`.
