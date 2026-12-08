# STAR-Fusion for human RNA sequencing

Use the original caller to screen RNA sequencing data for expressed fusion candidates. The Java commands estimate fragment support, normalize abundance and summarize assay evidence across carriers. Each command requires a new output directory. [STAR-Fusion 1.10.1](https://github.com/STAR-Fusion/STAR-Fusion/tree/bd4da24434697199c980e5736665dbb1ae525f01) · [Method evaluation](https://doi.org/10.1186/s13059-019-1842-9)

## Detect candidates

```sh
omicsmatic star-fusion original --genome-lib /references/ctat_genome_lib_build_dir \
  --left sample_1.fq.gz --right sample_2.fq.gz --out discovery
```

Use `--junctions` to supply a STAR `Chimeric.out.junction` file from the matching build and annotation. For FusionInspector validation, supply the matching reads and add `--inspector validate`. The run summary, original results and caller log identify which stages ran. The bundled FusionInspector version tested here is 2.6.0. Its inspect mode examines evidence reads, while validate uses the full supplied library. [Original runtime guide](ORIGINAL.md)

## Allocate ambiguous fragments

```sh
omicsmatic star-fusion assign --predictions sample.unabridged.tsv --out support
```

Use an unabridged table from one sample and one filtering stage. `JunctionReads` lists split reads crossing the breakpoint. `SpanningFrags` lists fragments whose mates flank it. Gene and breakpoint fields distinguish isoforms that share a gene-pair name. Java groups fragments by the candidates they support, then uses expectation maximization to allocate shared evidence. Mate suffixes `/1` and `/2` are removed from junction read names. A fragment appearing in both lists for one candidate contributes to junction support. A single `.` denotes an empty list.

The output `predictions.tsv` retains input order and reports separate two-decimal `est_J` and `est_S` estimates. Omitting candidates can change the allocation of shared fragments. The manifest records distinct fragments, compatibility classes, iterations and convergence status. [Original estimator](https://github.com/STAR-Fusion/STAR-Fusion/blob/bd4da24434697199c980e5736665dbb1ae525f01/PerlLib/FusionEM.pm) · [Source handling of read names and breakpoints](https://github.com/STAR-Fusion/STAR-Fusion/blob/bd4da24434697199c980e5736665dbb1ae525f01/util/STAR-Fusion.filter)

## Normalize and filter

```sh
omicsmatic star-fusion ffpm --predictions support/predictions.tsv \
  --junctions Chimeric.out.junction --out abundance
omicsmatic star-fusion filter-ffpm --predictions abundance/predictions.tsv \
  --min-ffpm 0.1 --out filtered
```

FFPM means fusion fragments per million sequenced fragments. Supply the original library size through the final `# Nreads` record in the matching junction file or through `--total-fragments N`. A paired-end read pair counts as one fragment. Version 1.10.1 separately scales estimated junction and spanning support to one million fragments, rounds each component to four decimals and adds them. Older tables with only raw support counts require their release-specific normalization. Recalculation replaces an existing FFPM column. The filter keeps equality at the threshold and defaults to 0.1. Both operations accept plain or gzip input. [Source normalization](https://github.com/STAR-Fusion/STAR-Fusion/blob/bd4da24434697199c980e5736665dbb1ae525f01/util/incorporate_FFPM_into_final_report.pl) · [Source threshold](https://github.com/STAR-Fusion/STAR-Fusion/blob/bd4da24434697199c980e5736665dbb1ae525f01/util/filter_by_min_FFPM.pl)

## Compare carrier evidence

```sh
omicsmatic star-fusion carriers --associations variant-gene-carriers.tsv \
  --assays assay-manifest.tsv --out carrier-evidence
```

Supply every carrier for each variant and focal gene. List completed discovery and validation files separately. A header-only call file records a completed assay with no calls. Mark an unassayed library `not_run` and leave its file field empty. The output distinguishes support in every carrier at an exact breakpoint from the paper notebooks' broader criteria for retaining rows. [Paper and carrier-matching details](PAPERS.md)

**If a run is skipped or fails**, read `WARNINGS.md`. Missing dependencies or data return exit 3. Invalid inputs and unsuccessful runs return exit 2. Correct the indicated item and retry in a fresh output directory.

## What the comparisons established

Java and the original Perl estimator agreed on both estimated counts for all 432 candidate rows across nine observed human tables. The tables included 1,505 instances of fragments shared between candidates, counted within each table. Re-estimating on the final reported subset changed one K562 and three SKBR3 rows from the original stored estimates. Java and Perl agreed on those changed values. Reproduce a pipeline estimate with the same candidate set used at its estimation stage. [Nine-table comparison](NATIVE-COMPARISON.json) · [Source and archive recovery](NATIVE-RETENTION.json)

In 60 human cell lines, all 2,326 deposited v1.9.1 FFPM values matched after using the actual library sizes for the four exceptional libraries. The package also matched the original abundance-filter decisions across 120 historical prediction files. In P227 the authors reported 12 gene pairs, including 10 supported by FusionInspector. The original participant RNA and genome data require controlled access. The paper counts were checked against its released notebooks, and the carrier operation was tested separately on public cell-line calls. [Independent benchmark](REVIEW.md) · [Paper-specific evidence and limits](PAPERS.md) · [Build record](BUILD.json)

On the 279 paired fragments in the released MCF7 example, direct and packaged STAR-Fusion found 16 candidates. Both FusionInspector modes retained 15. The validate run reproduced 512 consolidated alignments, 60 junction alignments and 354 spanning alignments, along with the HTML report. Use the pinned compatible report generator documented in the runtime guide. Optional Trinity reconstruction requires a working Trinity installation. [Original caller and separate validation results](ORIGINAL-COMPARISON.json) · [Runtime diagnostics](ORIGINAL-DIAGNOSTICS.json)
