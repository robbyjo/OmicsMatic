# Benchmarking approximate repeat-expansion loci

ExpansionHunter Denovo 0.9.0 identified intervals from anchored in-repeat reads in the CHM1/CHM13 synthetic diploid genome. The independent assembly-based STR truth set allowed us to check which intervals contained the correct motif near a known expansion. The original Broad comparison code, an independent interval implementation and the deposited WGS comparison tables agreed on all 388,235 published truth-locus decisions. The six input profiles comprise five WGS depths and one exome assay from the same genome. [SynDip benchmark preprint and methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10197592/) · [Upstream comparison script](https://github.com/broadinstitute/str-truth-set/blob/972275cc5eb30c897806b022c412ea880ec11ce2/tool_comparison/scripts/intersect_expansion_hunter_denovo_results_with_truth_set.py) · [Input releases](REVIEW-SOURCES.json)

| Assay | All original call intervals | Intervals eligible in the confidence regions | Eligible intervals matching truth | Truth expansions with a matching call, of 77,647 | Pure expansions ≥150 bp detected, of 361 |
|---|---:|---:|---:|---:|---:|
| 40× WGS | 64,100 | 57,230 | 1,001 | 1,054 | 329 |
| 30× WGS | 50,578 | 45,071 | 913 | 950 | 321 |
| 20× WGS | 36,428 | 32,357 | 781 | 805 | 301 |
| 10× WGS | 21,031 | 18,621 | 585 | 589 | 269 |
| 5× WGS | 12,027 | 10,668 | 422 | 414 | 216 |
| Exome | 7,669 | 5,683 | 106 | 112 | 45 |

At 30×, the caller detected 321/361 (88.9%) pure truth expansions at least 150 bases long, the study's read length. Of the 45,071 eligible EHdn intervals, 44,158 (98.0%) lacked a matching high-confidence assembly expansion. These reproduce the investigators’ reported counts. Of those 44,158 intervals, 5,253 had a nearby same-motif repeat in the reference genome. The comparison concerns a specific assembly, motif and distance rule. Evaluation of another cohort, or confirmation of any proposed disease association, requires independent evidence. [All strata and exclusions](REVIEW-BENCHMARK.json) · [Direct comparison](REVIEW-DIRECT.json)

## Matching and interpretation

Supply the original one-sample `*.locus.tsv`, a BED file with the truth motif in column four, and optionally a confidence BED in the same assembly. A unique fifth-column truth ID lets the two directions of the comparison retain their original identifiers. The reference catalog used for the optional original-script analysis has 4,826,547 pure-repeat intervals. [Native command and interval conventions](NATIVE.md) · [Reference restoration](REVIEW-REFERENCES.json)

- The Broad truth set contains insertions and mixed insertion/deletion genotypes. Its evaluation retains 77,647 records with an insertion and motif size at most 50 bp, including 322 zero-length reference intervals. Compare the longer truth allele with the read length when reproducing the paper's sensitivity result.
- Eligibility uses overlap of the expanded call interval with any SynDip confidence region and excludes chrY, chrM and the source's unplaced, random and alternative contigs. Call and truth intervals must share a chromosome and a motif modulo rotation and reverse complement. The native command reports each pair, so multiple calls can match the same truth locus and conversely.
- With the original 600 bp window, the 40× data contain 1,093 matching pairs representing 1,054 truth loci. At 0, 300 and 1,000 bp the truth-locus counts are 488, 967 and 1,068. Use the underlying calls and assembly confidence regions when interpreting a change in the count. The published window is suited to approximate anchors of short paired-end reads. [Sensitivity results](REVIEW-BENCHMARK.json)

The packaged Java matcher reproduced all 448,233 submitted call rows, 776,470 submitted truth rows and 7,799 distinct matching pairs across the six primary profiles and four sensitivity runs. Every matched coordinate, motif, distance and input-row status was checked. [Packaged results](REVIEW-PACKAGE.json)

## Reproduction

Use the scripts under `tools/literature/expansionhunter-denovo/` on a new working directory. `review_acquire.py` downloads 28 generation-pinned sources and checks the original MD5, byte count and version. `review_benchmark.py` prepares BED inputs and independently enumerates truth-to-call and call-to-truth pairs for six assay profiles plus four sensitivity conditions. `review_direct.py reference` scans the complete reference catalog for the longest matching repeats near calls lacking matched truth.

Run the unmodified Broad `intersect.py` once with the restored confidence BED, truth table, repeat BED, `--window-size 600` and all six raw `direct/{label}.locus.tsv` files. Create these six paths from their original assay files. The comparator was run with pandas 2.2.3, intervaltree 3.1.0, tqdm 4.67.1, ijson 3.4.0.post0 and the pinned Broad canonical motif module. `review_direct.py validate` checks both complete original tables per assay. `review_package.py` takes the working directory, packaged JAR and its exact SHA-256, then rechecks every native source field, count, interval, motif and match distance. [Original source measurements](REVIEW-DIRECT.json) · [Packaged measurements](REVIEW-PACKAGE.json)

The human study data, full benchmark tables and exact file inventory are retained privately with full checksums. The two general GRCh38 reference BEDs have immutable GCS generations and full readback records. [Private custody](REVIEW-RETENTION.json) · [Reference recovery](REVIEW-REFERENCES.json) · [P179 ataxia study](PAPERS.md)
