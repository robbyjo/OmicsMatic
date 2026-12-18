# SURVIVOR call-set merges

Use `survivor merge` to merge structural variants already called against a common reference. Each profile selects an exact release and command. Choose the profile explicitly. The output retains the original program's records and a support table labelled by input file.

**Before running**, check input independence, reference build, contig spelling, caller quality filters and file order. One file contributes one support position. Repeated sample names can be legitimate for different callers on the same specimen. File identity checks cannot establish independence of copied call sets.

## Select a study step

The six arguments in order are the maximum distance, minimum support, type check, strand check, distance scaling flag and minimum size. Values are passed verbatim. These old releases use strict distance and size comparisons in the merge and output code. Do not replace negative arguments with guessed modern defaults.

| Profile | Tag | Six arguments | Required file labels in order |
| --- | --- | --- | --- |
| `p102-paper` | 1.0.3 | `10 1 1 1 0 50` | contig, pacbio |
| `p102-script` | 1.0.3 | `100 1 1 -1 -1 50` | contig, pacbio |
| `p102-contigs` | 1.0.3 | `100 -1 1 1 -1 -1` | At least two labelled genome-comparison call sets |
| `p102-reads` | 1.0.3 | `10 1 1 1 0 50` | At least two labelled long-read call sets of the same type |
| `p248` | 1.0.6 | `1000 2 1 1 0 20` | cuteSV, pbsv, Sniffles, SVIM, SyRI |

**Warning for p102-contigs.** Treat this as a reproducibility check only. The archived support argument is `-1`. In the [1.0.3 traversal](https://github.com/fritzsedlazeck/SURVIVOR/blob/91544846df0529b9742bac561de29f8841fb2bec/src/merge_vcf/IntervallTree.cpp#L336) an unsigned vector size is compared with the signed threshold. On the tested Linux build the negative threshold suppresses every record, even with nonempty inputs. A direct control changing only that argument to 1 recovered records. The command preserves the archived arguments and reports `NO_RESULT`. Do not use that empty output as evidence of biological absence or pass it into a final merge. Obtain a verified contig call set or clarify the original run settings with the authors.

**P102 has two different final commands.** The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549052/#Par39) reports the 10 bp setting with strand matching. The [authors' guide](https://github.com/zhiquanyang/BnaSV_NG2024/blob/69ebe18046928f82e5d179e00f770104ad3d708d/1.SV_identifying/README.md#L65-L88) uses that setting in the earlier long-read merge. Its final command uses 100 bp without strand matching. Report the choice. The final profiles require prepared call sets, including any study-specific conversion. The authors' placeholder genotypes cannot support population genotype inference. Sequence restoration, population genotyping and changes of representation between steps are outside this command.

For [P248](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447089/#Par52), use prefiltered variants shorter than 20 kb. Follow the [caller-specific rules](https://github.com/xiagjt/Cucumber.Pangenome/blob/6f3dab9c6c770d0a83ec4a6dbc82a39032ceb1aa/SV%20Calling%20and%20graph-Pangenome.md#L429-L497) before merging. Records at or above 20,000 bp fail this profile. The article and guide differ on inclusion of exactly 20 kb in the separate large-variant analysis. This command does not assign those records to that analysis.

## Install only where permitted

Use Linux, Java 17+, Python 3, GNU make, g++ and zlib development headers. Use a private directory you control. The helper checks archive and license hashes, builds the original release and records the executable digest. It accepts `--archive FILE` in place of `--download` for a local copy of the corresponding GitHub commit archive. Review [1.0.3](https://github.com/fritzsedlazeck/SURVIVOR/tree/91544846df0529b9742bac561de29f8841fb2bec) and [1.0.6](https://github.com/fritzsedlazeck/SURVIVOR/tree/05c3fe56e5d7779f59ef32801fe0763a42b81ccb). The older binary prints a blank version field. Keep its receipt with the executable. This checks consistency with a trusted local build and cannot authenticate arbitrary third-party directories.

```sh
python3 docs/literature/survivor/prepare.py --version 1.0.3 --download --out runtime103
python3 docs/literature/survivor/prepare.py --version 1.0.6 --download --out runtime106
```

## Run

Supply UTF-8 tab-separated labels and paths, relative to the list file or absolute. Use distinct paths, labels (letters, digits, dots, underscores or hyphens) and trusted VCFv4 inputs with final newlines. Plain and gzip inputs are staged with LF endings. Prefer single-sample, biallelic files with explicit structural variant type and unambiguous coordinates and lengths. Use contig declarations with ID followed by length. P102 also permits prior multi-sample SURVIVOR files. A file still contributes one position. P248 checks sites-only or single-sample files and rejects events whose length cannot be established. Unsupported formats fail before output publication. The parser checks cannot detect every incompatibility in legacy VCF readers.

```sh
printf 'label\tpath\ncontig\tcontig.vcf\npacbio\tpacbio.vcf.gz\n' > calls.tsv
java -jar omicsmatic-0.4.1.jar survivor merge --profile p102-paper \
  --runtime runtime103 --inputs calls.tsv --out merge-paper --no-config
```

**Read WARNINGS.md and analysis-status.json first.** Exit 3 (`SKIP3`) means the input or software was unavailable. If installation is disallowed, skip the analysis. Otherwise restore the files or prepare the right build. Exit 2 (`FAIL2`) means an error. Inspect the message, version.log and merge.log if present. Check the settings, format and runtime receipt. Retry with a new output directory. Argument and destination failures can appear on stderr alone. Exit 0 with `NO_RESULT` means the original merge emitted no records. Inspect thresholds before interpreting an empty result.

For successful runs, compare raw and parsed counts in `inputs.tsv`. It maps input labels and SHA-256 hashes to output sample columns in order, including repeated or renamed samples. Inspect `merged.vcf`, `summary.tsv` and `support.tsv`. The latter preserves AVGLEN (1.0.3) or signed SVLEN (1.0.6) and maps SUPP_VEC positions to input labels. Support is evidence across files, not allele frequency. Retain the original VCF for genotype fields.

## Verification

Run `python3 docs/literature/survivor/verify.py --help` for the packaged comparison. Supply separate direct builds of the pinned releases and the two prepared runtimes. The verification uses synthetic events and checks both the full VCF (excluding the run date) and support mapping. It does not establish that study cohorts or downstream findings have been reproduced.
