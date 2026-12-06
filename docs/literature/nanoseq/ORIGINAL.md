# NanoSeq original-software controls

NanoSeq 3.5.5 supplies a public human chromosome 1 alignment example, its matched normal, SNP and noise masks, a 1,005,060-base reference fragment, and expected output from four programs. The release commit is `fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7`. Its Python driver reports 3.5.4. The runtime receipt identifies the executable hashes and dependency versions used for these comparisons. [Archived release](https://github.com/cancerit/NanoSeq/tree/fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7) · [Runtime and four official tests](ORIGINAL-RUNTIME.json) · [Immutable reference generations](ORIGINAL-REFERENCES.json)

| Input and scope | Observed substitutions | Distinct substitution sites | Passing indel records | Unmasked observations |
|---|---:|---:|---:|---:|
| Public original, released example interval | 0 | 0 | 0 | 2,281 |
| Computationally modified public BAM, same interval | 7 | 1 | 7 | 2,267 |
| Public original, complete reference contig | 0 | 0 | 0 | 2,333 |
| Computationally modified public BAM, complete contig | 7 | 1 | 7 | 2,319 |

The positive control changes read bases and CIGAR strings in a copy of the public BAM to represent one substitution and one single-base deletion. Seven retained read bundles independently support each constructed allele. The zero-call case verifies empty VCFs, queryable indexes, coverage, mask counts, undefined corrected confidence limits, and user-visible warnings. [Constructor](../../../tools/literature/nanoseq/original_positive.py) · [Complete standalone comparisons](ORIGINAL-COMPARISON.json)

The standalone comparison checks all 45 columns of the regional site table, every substitution-caller and coverage row, three indel stages, all seven upstream CSVs, and each numerical cell in the source R burden tables. It compares complete SAM alignments and headers for both original read-bundle utilities, with the same `@PG` exception as the original release tests. Indel comparisons check all VCF columns, per-bundle evidence and multiplicity. Perl hash order can change the order of records at the same position. The verifier also queries the filtered index and checks the complete returned rows. In the whole-sample efficiency check, 372 input reads and 109 deduplicated reads give a duplicate fraction of 0.706989 and an efficiency of 0.0833333. The panel check retained 230 sequenced reads and 60 unique reads on or near the panel. The original efficiency program also emits randomized GC estimates and a PDF. [Original comparison code](../../../tools/literature/nanoseq/original_compare.py)

The complete `runNanoSeq.py` control runs coverage, partitioning, site tabulation, substitution calling, indel calling and postprocessing from the original BAMs. It selects the release's complete chromosome 1 reference, one thread, and one partition. Unmasked counts therefore differ from the standalone interval. The whole-contig positive control has an observed burden of 7/2,319 and an opportunity-corrected burden of 0.00158903. The official fixture is a software benchmark. These results are independent of the patient cohorts in the literature catalog. [Whole-workflow verifier](../../../tools/literature/nanoseq/original_workflow.py)

**Original summary warning.** With zero substitutions, `variantcaller.R` omits the empty count from its metrics vector and R recycles the remaining values across six labels in `summary.txt`. The original zero-call whole-contig output labels 2,333 as “unique variants.” With repeated mutation observations, its full-row `unique()` can retain several read bundles at one genomic substitution. Use `variants.csv`, `burdens.csv`, the VCF and the detailed R burden tables to count observations. Count distinct chromosome, coordinate and substitution identities for the number of sites. [Upstream R summary code](https://github.com/cancerit/NanoSeq/blob/fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7/R/variantcaller.R)

**Partition-dependent correction.** With the same positive control, one and two jobs give identical counts for all 32 named unmasked contexts, 7 observations, one distinct substitution site and an observed burden of 7/2,319. The corrected burden changes from 0.00158903 to 0.00201624. The original R code groups contexts in first-occurrence order and divides those counts positionally by fixed-order genomic frequencies. Partitioning changes that first-occurrence order. Retain the original partition count when comparing corrected estimates. The branch receipt also covers independent substitution-only and indel-only calls on the genuine human contig. [Caller branches and two-partition outputs](ORIGINAL-BRANCHES.json) · [Whole-library results and figure comparisons](ORIGINAL-WORKFLOW.json)

The custom background check reverses all 32 labeled absolute human-genome counts from the release (2,861,326,455 in total), supplies them explicitly, and recovers all four default R tables byte-for-byte. Native results agree for every numeric field. [Custom-background control](ORIGINAL-CONTEXTS.json)

## Restore and rerun

The 10,188,800-byte source and fixture archive contains the ten checksummed public inputs, including the 19 files in the official test directory. Install on a compatible x86-64 Linux host with GCC/G++, make, zlib/HTS build dependencies, R development headers, bcftools, samtools, and the system R packages listed in the runtime receipt. The comparison needs Python 3.12 with PyYAML, pysam in the explicitly selected Python for the positive control, and Poppler's `pdftoppm` for the whole-run figure check. The recovery script installs four additional R packages, two Perl modules and the original HTSlib 1.14 executables into the named private prefix. The released gzstream download returned 404 during validation. The lock supplies the checksum-verified Ubuntu static gzstream library and header. [Installer](../../../tools/literature/nanoseq/original_runtime.py)

From the repository root, choose new destinations on an authorized Linux host.

```sh
T=tools/literature/nanoseq
mkdir -p "$PWD/nanoseq-restore/refs"
D="$PWD/nanoseq-restore"
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/nanoseq/3.5.5/source-and-official-test.tar#1796562767132511' "$D/reference.tar"
echo "676158cc3638d682a68a348581b19f0fca99c32d133d48bddcc907bdf52d944e  $D/reference.tar" | sha256sum -c -
tar -xf "$D/reference.tar" -C "$D/refs"
python3 "$T/original_runtime.py" --refs "$D/refs" --prefix "$D/runtime" --work "$D/install" --install --out "$D/runtime.json"
export PATH="$D/runtime/bin:$PATH"
TEST="$D/install/official-tests/NanoSeq-fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7/test"
python3 "$T/original_control.py" original --test "$TEST" --runtime "$D/runtime/bin" --work "$D/original" --pysam-python "$PYSAM_PYTHON"
python3 "$T/original_control.py" packaged --test "$TEST" --runtime "$D/runtime/bin" --work "$D/original" --jar "$JAR" --qualified "$D/packaged"
python3 "$T/original_compare.py" --test "$TEST" --work "$D/original" --qualified "$D/packaged" --jar "$JAR" --out "$D/standalone-comparison.json"
python3 "$T/original_workflow.py" run --test "$TEST" --work "$D/original" --runtime "$D/runtime/bin" --jar "$JAR" --qualified "$D/whole"
python3 "$T/original_workflow.py" compare --test "$TEST" --work "$D/original" --runtime "$D/runtime/bin" --jar "$JAR" --qualified "$D/whole" --out "$D/whole-comparison.json"
```

Set `PYSAM_PYTHON` to the path of a working pysam interpreter and `JAR` to the built project package. If Poppler is outside PATH, give the whole comparison `--pdftoppm /absolute/path/to/pdftoppm`. Retain original sources and reference indexes through comparison. A failed prerequisite, malformed record or numerical mismatch stops the verifier before it writes a passing receipt. Each stage writes its own diagnostic log in the named output directory. [Open-source URLs and checksums](../../../tools/literature/nanoseq/original_references.py)
