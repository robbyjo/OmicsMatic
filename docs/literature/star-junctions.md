# Prepare STAR junctions for a cohort-wide second pass

`star-tools --method junctions` reads first-pass STAR tables in Java. It requires no external aligner. Run alignment separately with the existing STAR 2.7.11b adapter. Use a separate sample list for each assembly and compatible annotation. Do not mix assemblies on the strength of shared chromosome names.

## Prepare the inputs

Save a UTF-8 tab-separated file named `samples.tsv`. Identify each sample once. Resolve relative paths from the directory containing the list. Paths may contain spaces. The program reads plain text and gzip files with extensions `.gz`, `.bgz` or `.bgzf`.

```text
sample_id	path
A	first_pass/A/rna.SJ.out.tab
B	first_pass/B/rna.SJ.out.tab.gz
```

Use the two-column, headerless `index/chrNameLength.txt` from the reference index. Each input must contain standard nine-column [STAR SJ.out.tab records](https://github.com/alexdobin/STAR/blob/2.7.11b/extras/doc-latex/STARmanual.tex) with one-based inclusive intron endpoints. Keep all nine fields, including unique and multimapping counts, annotation flag and maximum overhang. Use plain decimal fields as STAR writes them. Input order is unrestricted. Empty tables are allowed and reported.

## Select the rule for the experiment

**INTERVAL (P227).** The [article](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339615/) links a [cohort workflow](https://github.com/wtsi-hgi/nextflow-pipelines/blob/04760d1318da98db22bd5c0717ed61da56d08d1c/pipelines/rna_seq.nf). Its [junction filter](https://github.com/wtsi-hgi/nextflow-pipelines/blob/04760d1318da98db22bd5c0717ed61da56d08d1c/modules/rna_seq/star_2pass_merge_junctions.nf) requires a positive motif code, annotation flag zero and at least three unique reads **in one sample**. A junction observed twice in each of two samples fails. The second pass uses the union of qualifying sites.

```sh
java -jar omicsmatic-0.4.1.jar star-tools --method junctions --profile interval --samples samples.tsv --dictionary genome/index/chrNameLength.txt --out pooled --no-config
```

**MHC Hammer (P143).** The [study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525181/), [pipeline configuration](https://github.com/McGranahanLab/mhc-hammer/blob/16966708c46e87fd643a137bdb04125f64bf36be/nextflow.config) and [alignment module](https://github.com/McGranahanLab/mhc-hammer/blob/16966708c46e87fd643a137bdb04125f64bf36be/modules/local/alignment_modules.nf) give the same motif and annotation tests with a two-unique-read minimum per sample. The optional second filter retains contig names present in the target reference. Use a dictionary spanning the input tables and supply the patient's one-name-per-line `chrName.txt` when preparing patient-specific output. Membership only checks names. Independently confirm the reference sequences and coordinates before realignment.

```sh
java -jar omicsmatic-0.4.1.jar star-tools --method junctions --profile mhc-hammer --samples samples.tsv --dictionary cohort/chrNameLength.txt --target-contigs patient/index/chrName.txt --out patient-sites --no-config
```

**Custom support rule.** Use this mode only when its assumptions match the intended analysis. It requires an explicit count definition, scope and read threshold. For instance, require five unique reads across at least two samples, considering only observations reporting at least 15 bases of maximum overhang.

```sh
java -jar omicsmatic-0.4.1.jar star-tools --method junctions --profile custom --samples samples.tsv --dictionary genome/index/chrNameLength.txt --support unique --scope pooled --min-reads 5 --min-samples 2 --min-overhang 15 --out chosen --no-config
```

| Setting | Effect |
| --- | --- |
| `--support unique` or `total` | Column 7 alone or the sum of columns 7 and 8. Multimapping counts are used as supplied. |
| `--scope pooled` | Require the sum of eligible counts to reach `--min-reads` and at least `--min-samples` positive contributors. |
| `--scope per-sample` | At least `--min-samples` samples must each reach `--min-reads`. The default minimum sample count is one. |
| `--min-overhang` | A sample contributes its count only if column 9 reaches the specified minimum (default zero). A maximum overhang does not establish every read's overhang. |
| `--motif any/canonical/noncanonical` | Retain all motif codes, codes 1–6 or code 0, respectively. Default `any`. |
| `--annotation any/novel/annotated` | Retain all sites, annotation flag 0 or flag 1, respectively. Default `any`. |

## Inspect results and realign

- `inputs.tsv` identifies sample paths, input digests, counts and the number of rows meeting read and overhang thresholds before motif and annotation selection.
- `results.tsv` preserves **every distinct junction**, including excluded ones. The key is contig, start, end and strand. Read totals and maximum overhang describe all observations. Eligible reads and supporting sample counts apply the overhang rule. Qualifying samples individually reach the read threshold. Inspect `cohort_pass`, `selected` and `reason` for the final decision.
- `SJ.filtered.tab` for INTERVAL or `all_splice_sites.tab` for MHC Hammer contains the first six columns in bytewise C-locale order. For a target list, `target.splice.tab` contains the selected six-column subset. These files match the study filters on the tested valid inputs. They are separate from the four-column adapter input.
- **Use `junctions.tab` for alignment.** It contains the selected introns in dictionary order, then numeric start, end and strand order. Use the same assembly and the intended index. Confirm the list is nonempty and contains at most 20 million entries for the current adapter.

```sh
java -jar omicsmatic-0.4.1.jar star-tools --method align --star STAR --index genome --reads A.fastq.gz --sample A --two-pass none --sj-junctions pooled/junctions.tab --sjdb-overhang 99 --out second-A --no-config
```

This example assumes a 99-base overhang. For an annotated index retain its original overhang. For an unannotated index supply the intended value. Repeat with the correct FASTQs for each sample. STAR's Basic mode performs a separate within-sample procedure. [P007](https://pmc.ncbi.nlm.nih.gov/articles/PMC13668659/) also describes reuse of first-round sites, with separate species references. Keep those alignments separate and avoid borrowing the two named filters without evidence.

## Warnings and recovery

**Read WARNINGS.md when present.** For exit 3 restore the missing local inputs, or install an authorized STAR runtime if alignment was skipped. For exit 2 correct the indicated data or options. Duplicate samples, repeated files, repeated sites in a sample, incompatible motif or annotation at the same key, and out-of-range coordinates invalidate the cohort. The command withholds the output tables on failure. Use a fresh output directory after correcting the cause. Empty selections produce a warning and an empty file. Skip junction insertion until you have reviewed the sample coverage, assembly and thresholds.

The default sort buffer is 250,000 records. Lower `--max-records-in-ram` to reduce memory per sort, allowing free space alongside the output for compressed temporary runs. During the final merge the coordinate and text-order buffers can coexist. The run count is recorded in `manifest.yaml`.

## Independent checks

[Recorded inputs and comparisons](star-junctions/RESULTS.json) include source revisions and checksums. Use Python 3.11 or later with separate unused report filenames. Download the three files from their recorded revisions for the recipe check. The script verifies their hashes and runs fixed shell filters on synthetic tables. It never executes the downloaded files.

```sh
python tools/literature/star_junctions/check_recipes.py --java java --jar omicsmatic-0.4.1.jar --bash bash --interval-source star_2pass_merge_junctions.nf --hammer-source alignment_modules.nf --hammer-config nextflow.config --report recipes.json
python tools/literature/star_junctions/compare.py --java java --jar omicsmatic-0.4.1.jar --star STAR --report alignment.json
python tools/literature/star_junctions/check_support.py --java java --jar omicsmatic-0.4.1.jar --report support.json
```

The alignment check uses synthetic reads, three first-pass samples and a separately constructed second-pass list supplied directly to STAR. The Windows comparison uses the project's private 2.7.11b build with its documented initialization fix. The tested scope covers cohort selection and explicit reinsertion. Historical aligner versions, personalized reference construction, clinical interpretation and participant-level reproduction remain outside these checks.
