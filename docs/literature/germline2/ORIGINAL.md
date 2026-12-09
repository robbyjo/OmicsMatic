# Original GERMLINE2 v1.0

P078 identifies GERMLINE2 v1.0 in its Code Availability statement and separately identifies the first GERMLINE caller as version 1.5.3. The original adapter runs the Gusev lab’s tagged `g2` program. It records the caller digest in each output manifest. [P078](https://doi.org/10.1038/s41588-023-01582-w) · [Tagged source and MIT license](https://github.com/gusevlab/germline2/tree/502d2bde29a0f747ecee86d667cfa24c423043a1)

## Install and run

The pinned installer retrieves the upstream Linux x86-64 executables, verifies their SHA-256 hashes, checks their entry points, and installs the license alongside them in a fresh directory. A running Linux system with the standard C++ runtime is sufficient for these binaries. On other systems supply a compatible build of the tagged source and review its recorded digest. The upstream Makefile specifies C++11 and Boost 1.57.0.

```sh
python3 tools/literature/germline2/install_original.py "$HOME/germline2-v1.0"
omicsmatic germline2 original --g2 "$HOME/germline2-v1.0/g2" \
    --haps chr1.haps --sample cohort.sample --map chr1.map \
    --min-cm 0.9 --gaps 1 --out chr1-original
```

Supply phased 0/1 haplotypes from one chromosome and a compatible coordinate build. The sample file has two header lines and two identifier columns. Each haplotype row has five leading Oxford fields and two allele calls per sample. The tagged implementation reads one character for each of its two allele labels. The map contains at least two ordered coordinates. The first and third map fields give base-pair and centimorgan positions. Coordinates between map points are linearly interpolated, and positions outside the map take its endpoint cM value. The adapter accepts plain inputs and decompresses gzip inputs for the original caller. [Source parser](https://github.com/gusevlab/germline2/blob/502d2bde29a0f747ecee86d667cfa24c423043a1/g2.cpp)

`--min-cm` sets the minimum segment length. `--gaps` sets the permitted seed-word gaps. `--maf` excludes low-frequency markers before word construction. `--skip` controls the low-complexity word cutoff, and `--dynamic` controls refinement of common seed buckets. `--haploid true` separates phased chromosomes and preserves the program’s .0/.1 sample-ID suffixes. The original program hashes 64-marker words.

## Outputs and warnings

In text mode `segments.match` retains seven upstream fields in their emitted order. They contain two sample IDs, the physical endpoints, length in cM, number of words, and reported gaps. `segments.tsv` adds column names. Treat zero calls as an observed outcome and inspect marker density, phasing, map coverage, chromosome, genetic thresholds and the contents of `WARNINGS.md`.

For compact output, also supply `--binary true --parser "$HOME/germline2-v1.0/parse_bmatch"`. The three upstream files are `segments.bmatch`, `segments.bsid` and `segments.bmid`. The adapter validates all four sample and marker indices per 16-byte record before invoking the original decoder. Its raw stdout in `segments.match` embeds both family and sample fields. In `segments.tsv`, each ID column contains the sample ID and cM is the decoder’s two-decimal value. Binary output omits the word and gap counts, represented as NA in the normalized table. Use text mode when these values are needed. [Original decoder](https://github.com/gusevlab/germline2/blob/502d2bde29a0f747ecee86d667cfa24c423043a1/parse_bmatch.cpp)

**An unavailable executable produces SKIP3.** Install the checked release on a compatible Linux host and rerun in a fresh output directory. **Malformed haplotypes or unresolvable binary indices produce FAIL2.** Check the sample count, marker ordering and map format. For a binary endpoint outside its marker sidecar, rerun in text mode. The original 32-bit pair key can wrap above 65,536 effective units, corresponding to 65,536 persons in diploid mode or 32,768 persons in haploid mode. The adapter rejects this condition before calling the original program. Select a caller with validated wider sample-pair keys for a larger cohort.

## Source comparison

The tagged release includes an ARGON-simulated human chromosome 1 benchmark, its SHAPEIT2-phased genotypes and truth segments. It contains 1,000 people, 3,747 typed markers and a 248,796-row human genetic map. The original `-m 0.9` call reproduced all 72,699 records of the archived expected file byte-for-byte. At the same threshold the haploid call produced 65,638 records. Independent verification reconstructs every direct text and binary run and checks the source evaluator at each integer threshold from 1 through 10 cM. [Official example](https://github.com/gusevlab/germline2/tree/502d2bde29a0f747ecee86d667cfa24c423043a1/example) · [Measured results](ORIGINAL-COMPARISON.json)

Across eight profiles, the packaged original adapter produced byte-identical raw outputs to direct invocation, including the two binary runs. The six text profiles yielded 297,940 calls in aggregate. The native Java caller matched the ordered sample pair, both endpoints, length in cM, word count and gap count on every record, including duplicates. The 1,000 cM profile returned zero calls in both engines. The binary decoder preserved the pairs and endpoints of 138,337 calls across diploid and haploid profiles. [Per-profile counts and hashes](ORIGINAL-COMPARISON.json)

The source evaluator summarizes physical interval overlap within sample pairs. Its mean uncovered fraction among inferred segments longer than 1 cM was 0.193876 across 63,238 inferred segments. Its mean covered fraction among true segments longer than 1 cM was 0.538213 across 97,196 truth segments. At 10 cM the respective reported means were 0.0419879 and 0.979274. The independent implementation sums the intersecting physical lengths for the same pair and divides by the length of the segment being evaluated. These measurements describe the release example. [P078 study-specific checks](PAPERS.md)

Restore all five public reference files by generation and rerun the comparison in a new working directory with Java, Python 3, a C++ compiler and standard Linux utilities.

```sh
scripts=tools/literature/germline2
python3 "$scripts/original_references.py" restore inputs docs/literature/germline2/ORIGINAL-REFERENCES.json
python3 -B "$scripts/qualify_original.py" --runtime "$HOME/germline2-v1.0" \
    --reference inputs --jar omicsmatic-0.4.1.jar --work comparisons --out comparison.json
```
