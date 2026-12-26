# SMRegions domain enrichment

Use `intogen smregions` to test whether a region contains more observed single-base substitutions than expected given the mutation count in its parent element. The native Java implementation needs no Python installation. Its compressed table can be passed directly to [IntOGen weight fitting](FIT.md).

**Scope and warnings.** [P042](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851938/) reports smRegions among seven IntOGen components. The [v2023 build recipe](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/build/containers/smregions/Singularity#L18) installed a floating source branch. We checked [SMRegions 0.1](https://github.com/bbglab/smregions/tree/c7f4a22cbab9b7584f43088a6b8c25c06995f783) on generated controls. The study's installed revision, random seed and complete analysis inputs remain unverified. Do not interpret the example as a study result.

## Run the analysis

Use a fresh output directory. Supply the same genome build, transcript definitions, sample set and filtering across all inputs. The [IntOGen settings](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/build/containers/smregions/smregions.conf) use hg38, a threshold of 3 mutations per element and 1,000 simulations. The command requires a seed between 0 and 4294967295. Record the seed with the results.

```sh
java -jar omicsmatic.jar intogen smregions --mutations variants.tsv --elements elements.tsv --regions regions.tsv --reference ref.fa --seed 17 --sampling 1000 --muts-min 3 --out domains
```

Read plain or gzip-compressed tab-separated tables with the following columns. Use one-based, inclusive coordinates.

| Option | Required input |
| --- | --- |
| `--mutations` | `CHROMOSOME POSITION REF ALT` with optional `SAMPLE`. Supply distinct uppercase A, C, G or T substitutions. Repeated observations count separately. |
| `--elements` | `CHROMOSOME START END ELEMENT_ID SYMBOL`. Supply one row per segment. Segment order sets the order of the sampling background. |
| `--regions` | Same columns as elements. Use a region ID such as a transcript and domain identifier. END must exceed START. Use a single interval per region ID within an element. |
| `--reference` | Plain FASTA with both flanks of observed sites. Human chromosome names may have a `chr` prefix. Avoid ambiguous duplicate aliases. A supplied `.fai` must agree with the FASTA. |
| `--signature` | Optional flat JSON object with nonnegative genomic substitution weights, for example `{"ACG>T": 0.4, "TCA>A": 0.6}`. An absent key has weight zero. Omit the entire option for uniform substitution sampling. |

Either interval file may use `ELEMENT` instead of `ELEMENT_ID`. Extra columns such as STRAND and SEGMENT are allowed. Alleles and signature keys must be on the genomic strand. Match the paper's build and reference yourself. The command does not lift coordinates, choose transcripts or construct Pfam annotations.

## Interpret the result

- `elements.tsv` records every element with mapped substitutions, its eligible seed, region count and sampling status. The number of simulatable bases counts positively weighted positions, including repeated positions in overlapping segments.
- `smregions.tsv.gz` contains REGION, HUGO_SYMBOL, TOTAL_MUTS_GENE, OBSERVED_REGION, MEAN_SIMULATED, U, P_VALUE and Q_VALUE. Regions without observed mutations and regions below their simulated mean are removed before correction. The test is the two-cell log-likelihood ratio with one degree of freedom. BH correction pools retained finite P values across the run. A gene can have multiple rows.
- **Inspect zero expectations.** A positive count against a zero simulated mean gives infinite U and P = 0. It can arise from sparse simulation or a boundary. If the region contains every observed and simulated substitution, the complementary cell is undefined. Those statistics remain blank. Check the background and sensitivity to the number of simulations before interpreting either case.
- **Check mapping and boundaries.** A region is assigned by its start alone. An observed variant at the end of a segment counts, but the [source triplet generator](https://github.com/bbglab/smregions/blob/c7f4a22cbab9b7584f43088a6b8c25c06995f783/smregions/reference.py) stops its simulation background one position earlier. Distinct overlapping segments may repeat a mutation. Exact duplicate segments contribute once when mapping and repeatedly when sampling. The command excludes chromosome M, non-SNVs, N-containing triplets, reference mismatches and unmapped rows. Unmapped rows are counted before reference lookup.
- **Read `WARNINGS.md` and `analysis-status.json`.** A header-only result contains no retained tests. Inspect the input and exclusion counts. SKIP3 means a required file is absent. Supply the file or skip the analysis. FAIL2 means the inputs or calculation failed. Resolve the reported problem and use a fresh destination. The original multi-partition loop does not consume the pending list. The Java command rejects the corresponding range of 200 million draws or more per eligible element. Reducing the simulation count changes the analysis.

## Verify the implementation

See the [comparison record](SMREGIONS.json) and [independent verifier](../../../tools/literature/intogen/verify_smregions.py). With the pinned repository on disk and its dependencies available on Python 3.12, run the following from the project root.

```sh
python -B tools/literature/intogen/verify_smregions.py --source /path/to/smregions --jar omicsmatic.jar --work check-smregions
```

Run on Linux for the unmodified upstream seed call. Windows NumPy defaults to a 32-bit C long. Add `--linux-seeds` on Windows to request 64-bit seed draws in the comparison harness. The controls supply a generated chromosome to bgreference. They exercise uniform and context-weighted sampling, an empty background, repeated observations, overlaps, thresholding, boundary cases and undefined values. The comparison ignores region iteration order while retaining repeated rows.
