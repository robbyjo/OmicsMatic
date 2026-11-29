# Native HiC-Pro restriction-fragment classifier

`org.jlinalg.omics.contact.HicProRestrictionClassifier` implements the post-mapping interaction classification in the original HiC-Pro **3.1.0** `mapped_2hic_fragments.py`, commit `de77ff9cc9dd927989e661f74454aeac24a61791`. Use this Java library component for complete, explicitly paired mapped-read streams and the corresponding restriction BED. It does not need an external HiC-Pro, Python or R runtime. Build the current source; no release or tag has been created.

**Warnings and required actions:** this is a library component; the full typed HiC-Pro FASTQ workflow remains pending. It does not align reads, choose mapped mates, remove duplicates, reproduce allele-specific summaries, write the original pair/BAM formats or normalize contact matrices. Those steps need their own qualified implementation or an acceptable upstream runtime. Unavailable or forbidden setup means **SKIP3: skip the dependent analysis** and explain which prerequisite to supply. Invalid input, integrity, process, numerical or capacity errors mean **FAIL2: no complete result**; preserve inputs and diagnostics and correct the cause. The library throws exceptions for its own invalid/unsupported input and capacity cases; calling workflows must surface them prominently and never admit partial results.

**Source behavior can be surprising.** The original `bx` interval equality compares fragment coordinates without chromosome/name identity. Equal coordinate intervals on two chromosomes can consequently be classified as a dangling end, self-circle or dump. Java preserves that behavior and sets `sourceEqualFragmentCoordinatesAcrossChromosomes()`. Inspect this diagnostic; a source-compatible category is not a biological validity certificate. Do not silently change the category. Original source libraries and results remain retained.

The index preserves literal chromosome and fragment names. It assigns reads using the zero-based midpoint of their reference span and half-open BED intervals. That span includes CIGAR deletions and reference skips. Five-prime coordinates determine source read ordering; an exact tie puts the second mate first. Adjacent restriction fragments are religations regardless of strand orientation. Fragment/insert-size filters can overwrite earlier invalid-product or single-end categories; minimum cis distance filters only interactions still classified as valid.

```java
import java.io.Reader;
import org.jlinalg.omics.contact.HicProRestrictionClassifier;
import org.jlinalg.omics.contact.HicProRestrictionClassifier.*;

// Declare capacities for the entire restriction file; do not shorten it to fit.
Index index = Index.readBed(bedReader, 10_000_000, 1_000_000, 1_000_000_000L);
// Null retains the original unset option. Select actual experiment settings.
Settings settings = new Settings(null, null, null, null, null);
Outcome result = HicProRestrictionClassifier.classify(
    Read.fromSam(firstMate), Read.fromSam(secondMate), index, settings);
```

The caller supplies an open `Reader` as `bedReader` and HTSJDK `SAMRecord` mates from the entire declared BAM/SAM. Keep original mate order, IDs, reference dictionary and input bytes; do not sort, relabel, filter or deduplicate as an implicit repair. The method requires matching mate names. Unmapped records retaining coordinates are explicitly refused pending their separate source contract. The method classifies one pair; the caller owns complete-file iteration, provenance capture, cancellation, output admission and error reporting.

`Outcome.kind()` returns the original `VI`, `DE`, `RE`, `SC`, `SI`, `FILT` or `DUMP` category, with the source insert-size calculation, cis distance when computed and a valid-interaction orientation. Insert-size and fragment bounds are inclusive. `first()` and `second()` expose the number of overlapping fragments. More than one overlap yields no chosen fragment; missing and ambiguous assignments are never replaced by a nearby fragment. If both fragments are absent, the original dump branch precedes the single-end branch. Missing source values remain Java `null`; they do not become zero.

Inspect `Index.malformedBedLines()` and each overlap diagnostic. As in the source, BED rows with fewer than four tab-separated fields are recorded and skipped. Invalid coordinates fail. Source Python integer/name whitespace semantics are retained, including nonbreaking spaces in stripping. The declared line, physical-row and decoded UTF-16 character bounds cover the entire input, including malformed rows. Exceeding a bound throws without returning a partial index. The input reader remains owned by its caller.

The [qualification](literature/hicpro-restriction-classifier-validation/QUALIFICATION.json) records 32 passing tests: 19 for this classifier and 13 existing contact-audit tests. Actual unmodified upstream runs on the complete 345,136-pair BAM and 4,521-row restriction BED were compared under default and original-control filter settings. Both hosts independently checked every source CT tag, canonical read record, class table row and class/orientation statistic. A separate complete 32-pair generated fixture checks ties, reference-consuming CIGAR operations, ambiguous/missing fragments, single ends and four equal-coordinate trans-chromosome cases under each setting. The generated fixture is not the original SRA or author dataset; its basename is a harness convention only. This does not establish parity for every parameter combination or scientific calibration.

All 21,674 pre-existing packaged classes retain their original bytes; nine new class files implement this component. The catalog remains at 189 scoped families, with no new family or source-review credit. Four papers name HiC-Pro, including reported 3.1.0 uses; their complete source-use and execution-adapter admission remains separate work. Do not substitute the earlier nf-core/hic wrapper for an unmodified standalone HiC-Pro runtime.

Read [the source profile](literature/hicpro-restriction-classifier-validation/SOURCE-PROFILE.json) and [handover](literature/hicpro-restriction-classifier-validation/HANDOVER.md). Preserve the producing JAR, actual comparison-driver class, complete original input/result bytes, generated fixtures, original sources/runtime and all failed attempts. The first runtime probe's absent assumed image path and the first generated-fixture script's syntax failure remain retained; successful checks used new attempts. FINEMAP's separate additional license decision remains pending, Cell Ranger stays excluded and MaxQuant runtime stays skipped/pending.
