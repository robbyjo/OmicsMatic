# Verkko hybrid assembly and FASTA statistics

OmicsMatic runs the original Bioconda Verkko 1.3.1 or 2.0 hybrid assembly workflow on Linux. The Java FASTA statistics command also runs independently on Windows. The mouse study used Verkko 1.3.1 with parental k-mers, the wheat study used version 2.0 for hybrid assemblies, and the mucin study reused six primate assemblies generated with version 2.0. [Mouse](https://doi.org/10.1038/s41588-025-02367-z) · [Wheat](https://doi.org/10.1038/s41588-026-02678-9) · [Mucin](https://doi.org/10.1016/j.ajhg.2024.06.007)

## Install a matching edition

Use the release-specific explicit Linux x86-64 environment lock. Download access is required on first installation. The pinned packages include Verkko, Snakemake, GraphAligner and meryl. The host needs free disk space for the complete work directory, read correction and consensus stages. [Verkko upstream](https://github.com/marbl/verkko) · [1.3.1 package lock](literature/verkko/environment-1.3.1-linux-64.explicit) · [2.0 package lock](literature/verkko/environment-2.0-linux-64.explicit)

~~~sh
edition=2.0
prefix="$HOME/.local/opt/omicsmatic/verkko/$edition"
micromamba create -y -p "$prefix" -f "docs/literature/verkko/environment-$edition-linux-64.explicit"
PATH="$prefix/bin:$PATH" "$prefix/bin/verkko" --version
~~~

## Assemble HiFi and nanopore reads

~~~sh
java -jar omicsmatic.jar verkko --method assemble \
  --edition 2.0 --home "$prefix" --local-cpus 8 --local-memory 32 \
  --hifi hifi.fastq.gz --nano ultralong.fastq.gz \
  --work "$PWD/wheat-work" --out wheat-results
~~~

The work directory must be new for an initial run and its parent must exist. Choose a canonical Linux work path. The upstream shell workflow also requires simple paths for the installation and input files. For multiple libraries, use `--reads libraries.tsv` with the header `type<TAB>path` and one row per file. Set the type to `hifi` or `nano`. Relative library paths resolve against the sheet directory. At least one file of each type is required. CPU and memory arguments set the local scheduler limits in cores and GB. Supply a timeout in seconds with `--timeout` for assemblies that need longer than the default seven days.

For trio phasing, add `--hap1 maternal.meryl --hap2 paternal.meryl` and select the appropriate edition and environment. Supply distinct parental haplotype-specific databases calculated in homopolymer-compressed space. The result directory contains the primary consensus FASTA, assembly graph and upstream output files. A successful trio run also includes both phased FASTAs. The primary FASTA and each required haplotype FASTA have a separate statistics table. [Verkko trio documentation](https://github.com/marbl/verkko/tree/ceca3591a6d46c73d9d8c56f02de52d09aaae354)

## Compute assembly statistics

~~~sh
java -jar omicsmatic.jar verkko --method stats --fasta deposited.fna.gz --gap-min 10 --out mouse-stats
~~~

The two rows describe FASTA records (scaffolds) and sequences between qualifying runs of N (contigs). The default threshold is ten consecutive Ns. Shorter runs remain in the contig length. The threshold applies across wrapped lines and at both ends of records. All-gap records contribute to the scaffold population. N50 is the descending length at which the assembled bases reach half of the total for that row. L50 is the number of sequences needed. The gap, GC, N and other ambiguous base counts describe the complete input and repeat in both rows. Gene content, phasing accuracy and reference-relative completeness need separate measurements.

## Warnings and required actions

- **Exit 3.** The selected runtime is missing or its version probe failed. Read the output directory's WARNINGS.md, install the matching lockfile on an authorized Linux host and rerun. If installation is unavailable, skip hybrid assembly. The native statistics command remains available for existing FASTAs.
- **Exit 2.** An input, upstream stage or output check failed. Inspect WARNINGS.md, verkko.log and the stage logs under the work directory. After correcting an interrupted run, repeat the same request with `--resume true` and a fresh output directory. The adapter locks the work directory and checks its bound input hashes, paths, edition and resource settings. Changed inputs or resource settings require a new work directory.
- **Retain the work directory for recovery.** Once you have checked the published outputs, the upstream work directory can be retired. Verify that the assembly has finished and the output directory contains the intended results before removing it.
- **A disconnected graph can stop version 1.3.1.** The unmodified mouse control produced two segments and zero graph links. Direct Verkko stopped in step 3b of processONT. OmicsMatic reported exit 2 and withheld results. Inspect the graph topology and stage logs before retrying.

## Comparison results

Each release produced exactly the same consensus FASTA when called directly and through the packaged CLI. On the public test reads, 1.3.1 produced one FASTA record spanning 99.97% of MG1655 and 2.0 produced three records spanning 100%. Alignment identity was 99.98% for each release. These percentages use the union of aligned reference intervals for coverage and matching bases per aligned column for identity.

On the diploid control with two deliberately shared tracts, each phased consensus mapped exclusively to the intended parental template. The C57 consensus covered 950,049 of 953,280 bases, and the modified CAST consensus covered 951,645 of 954,382. Each alignment had 100% identity across the aligned region. The control used error-free synthetic reads. Separately, on both complete deposited mouse genomes, all nine Java statistics agreed with NCBI, including scaffold and contig counts, lengths, N50, L50 and the GC count. [Qualification results](literature/verkko/QUALIFICATION.json) · [Reproduce the comparisons](literature/verkko/reproduce.md)
