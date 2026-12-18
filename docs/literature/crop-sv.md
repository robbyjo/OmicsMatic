# Cucumber structural variants with cuteSV and SVIM

Run one caller on **one existing, coordinate-sorted minimap2 BAM per accession**. Alternatively, filter an original single-sample VCF in Java. Each run keeps an audit of every decision.

**Check the assembly first.** [P248 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447089/#Par52) reports minimap2 2.28-r1209 against CLv4.0 for these two callers. The [authors' examples](https://github.com/xiagjt/Cucumber.Pangenome/blob/6f3dab9c6c770d0a83ec4a6dbc82a39032ceb1aa/SV%20Calling%20and%20graph-Pangenome.md#L138-L192) name NearC.V1.fa. Use the actual reference corresponding to the supplied BAM. Matching contig names and lengths cannot establish sequence identity, mapping provenance or sample membership. Confirm that unlabelled alignments come from one accession. The separate pbsv step uses different alignments.

## Software and installation

Use Java 17+. For original calls use Linux with Python 3.12, system pip 22.3+ and a private, executable directory. The helper downloads checksum-pinned [cuteSV 2.1.1](https://pypi.org/project/cuteSV/2.1.1/) (MIT) and [SVIM 2.0.0](https://pypi.org/project/svim/2.0.0/) (GPLv3) releases, installs them in a new environment, checks versions and dependencies, and records launcher, interpreter and module hashes. Read the upstream terms. Keep the trusted environment in place, including its receipts. Checksums are consistency checks on a local installation.

```sh
python3.12 docs/literature/crop-sv/prepare.py --caller both --download --out crop-tools
```

Choose `--caller cutesv` or `--caller svim` to install just one. For an offline installation replace `--download` with `--wheelhouse DIR` containing the selected PyPI archive (`cuteSV-2.1.1.tar.gz` or `svim-2.0.0-py3-none-any.whl`), pip 24.3.1, setuptools 75.8.2, wheel 0.45.1 and compatible dependencies listed in [prepare.py](crop-sv/prepare.py), including their dependencies. The exact resolved set is written to `dependencies.txt`.

**If installation is unavailable or disallowed, skip calling.** Exit 3 (`SKIP3`) indicates a missing or unavailable prerequisite. Restore the named inputs or prepare the correct runtime where permitted. The Java filter needs no Python installation.

## Use an existing alignment

Supply an uncompressed FASTA with its .fai and BAM with .bam.bai or .bam.csi. Use `--bam-index FILE` or `--fai FILE` to override index locations. Use distinct new output directories on a filesystem that supports symbolic links. Keep inputs unchanged.

```sh
java -jar omicsmatic-0.4.1.jar crop-sv call --caller cutesv --runtime crop-tools \
  --reference assembly.fa --bam accession.bam --threads 1 --out cute --no-config
java -jar omicsmatic-0.4.1.jar crop-sv call --caller svim --runtime crop-tools \
  --reference assembly.fa --bam accession.bam --sample CG104 --out svim --no-config
```

The default timeout is 86,400 seconds per call. Use `--timeout SECONDS` to change it. The cuteSV example uses one worker by default instead of the guide's 80. Set `--threads` (1 to 128) within resource limits. SVIM alignment mode has no such argument. The cuteSV command uses the guide's INS and DEL clustering biases of 1,000 and merging ratios of 0.9 and 0.5 respectively. It preserves the original default minimum read support of 10 and leaves genotyping off. The later RE filter cannot recover events the caller omitted. The original default sample label is `NULL`. To explicitly name the sample, pass `--sample NAME`. SVIM requires this option. Use letters, digits, underscores, dots or hyphens, starting with a letter, digit or underscore.

## Filter an original VCF without calling

```sh
java -jar omicsmatic-0.4.1.jar crop-sv filter --caller cutesv --vcf cute/raw.vcf --out cute-check --no-config
java -jar omicsmatic-0.4.1.jar crop-sv filter --caller svim --vcf svim/raw.vcf --sample CG104 --out svim-check --no-config
```

Supply an uncompressed single-sample VCF 4.2 from the matching release with its original source, contigs, complete FORMAT columns and final newline. The sample label must match. This command also runs automatically after a successful call.

| Original caller | Required evidence | Length |
| --- | --- | --- |
| cuteSV 2.1.1 | INFO/RE ≥ 4 | absolute INFO/SVLEN |
| SVIM 2.0.0 | QUAL ≥ 10 and FORMAT/DP ≥ 4 | absolute END minus POS difference for inversions, absolute INFO/SVLEN otherwise |

Both require FILTER equal to PASS, exclude breakends and keep only measurable lengths strictly between 0 and 20,000 bases. Follow the [SVIM criteria](https://github.com/xiagjt/Cucumber.Pangenome/blob/6f3dab9c6c770d0a83ec4a6dbc82a39032ceb1aa/SV%20Calling%20and%20graph-Pangenome.md#L302-L352). The Java filter uses field names, accepts a final INFO value without a trailing semicolon, tests the actual SVTYPE and FILTER, and excludes missing evidence explicitly. These choices implement the stated criteria. The Perl snippets use whole-line matches and can coerce missing lengths to zero. Do not substitute INFO/SUPPORT for depth or treat cuteSV's missing genotype as a reference call.

## Interpret the output

**Read WARNINGS.md and analysis-status.json first.** Exit 2 (`FAIL2`) indicates an invalid setting, incompatible input or execution failure. Check the message, versions, file layout and caller.log if present. Retry in a new directory. Errors that prevent output creation appear on stderr. Exit 0 with `NO_RESULT` means no retained calls. Inspect raw counts and exclusions before interpretation.

- `raw.vcf` is the original output from call mode. `filtered.vcf` retains the original headers and passing records in order. Keep sample and read identifiers private.
- `decisions.tsv` reports the evidence, decision and reason for every record. `summary.tsv` reports total, retained, excluded and missing-evidence counts. `manifest.yaml` records provenance.
- The `survivor_p248` field reports an input check for the [separate merge](survivor.md). An incompatible result means skip that merge and inspect the record format, lengths or unsupported subtypes. No duplicate subtype or genotype is silently rewritten. A passed check does not establish that the other three inputs exist, are independent or use the same assembly.

## Verification

Run `python3 docs/literature/crop-sv/verify.py --help` for the packaged comparison. It uses separate reference installations, deterministic synthetic BAMs, samtools, bcftools and SURVIVOR 1.0.6. The integration test supplies the two real caller results and three explicitly empty VCFs to check file order and support. It does not reproduce the five-caller study analysis or the original cohort.
