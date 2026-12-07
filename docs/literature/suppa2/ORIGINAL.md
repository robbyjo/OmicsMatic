# Original SUPPA2 workflows

The P201 scripts name SUPPA 2.3 in a Python 3.10 installation. They request strict event generation for SE, SS, MX, RI and FL, then compute event inclusion from transcript expression. The exact study installation is unavailable. OmicsMatic defaults to the original 2.3 tag and also supports 2.4. Each run verifies the hashes of 15 source modules. The 2.3 tag has no version switch. The 2.4 tag prints `SUPPA 2.3`. [Release 2.3](https://github.com/comprna/SUPPA/tree/24a095cd339bbb708f6ea255afe4b902a6a79712) · [Release 2.4](https://github.com/comprna/SUPPA/tree/cda335d4a028c1af3ade440b856df61753f18a99) · [Verified runtime](ORIGINAL-RUNTIME.json)

## Running the paper’s operations

```sh
java -jar omicsmatic.jar suppa2 original-events \
  --release 2.3 --gtf annotation.gtf.gz --format ioe \
  --events SE,SS,MX,RI,FL --boundary S --out human-events

java -jar omicsmatic.jar suppa2 original-psi \
  --release 2.3 --ioe human-events/original/events_SE_strict.ioe \
  --expression transcript-tpm.tsv.gz --save-tpm true --out skipped-exon-psi
```

The expression header contains sample names. Each following row starts with the transcript ID and then gives a numeric TPM for every sample in header order. Exact transcript ID matching includes version suffixes. The source calculates inclusion as the sum of alternative-transcript expression divided by the sum for all transcripts defining the event. A missing transcript gives `NA`. A zero denominator or an expression sum below `--total-filter` gives `nan`. The original PSI and optional total TPM matrix retain these distinctions.

Each event family produces an IOE membership table and a GTF browser track. SS yields A3 and A5, and FL yields AF and AL. To generate an isoform membership file, use `--format ioi`. The other original operations are `original-isoform` for within-gene transcript inclusion, `original-diff` for empirical or classical differential splicing, and `original-cluster` for DBSCAN or OPTICS. Run `suppa2 --help` for arguments. Differential tests take ordered, comma-separated PSI and TPM file paths, one of each per condition. Clustering takes original DPSI and PSIVEC products and a one-based set of consecutive groups such as `1-3,4-6`. Use a new output directory for every run. Each successful run keeps original scientific products and the upstream process log in `original/`.

## Installation and warnings

The upstream software has an MIT license. To use a local source checkout, supply `--release 2.3` or `--release 2.4`, `--suppa /path/to/suppa.py` and `--python /path/to/python`. The runtime also accepts `SUPPA_SCRIPT` and `SUPPA_PYTHON`. Its default installation root is `~/.local/opt/omicsmatic/suppa2/<release>/`, with the interpreter at `bin/python`. The tested environment used Python 3.10.6, NumPy 1.23.3, SciPy 1.9.1, pandas 1.5.0, statsmodels 0.13.2 and scikit-learn 1.1.2. The original entrypoint imports all these dependencies even for event generation. [Original installation and fingerprint utility](../../../tools/literature/suppa2/original_runtime.py)

**SKIP3** means the required input, exact tagged source or Python environment is unavailable. Restore the named input or select the matching interpreter and release, then use a fresh output directory. **FAIL2** means the original process or output validation failed. Open `WARNINGS.md` and `diagnostics/external.log` to find the source error. Unmodified v2.3 has a reproducible `nan_th` error in its classical differential test. Use v2.4 for that test when scientifically appropriate, and record the release change. The v2.3 empirical test was successful.

## Human validation

Both tags were tested with the authors’ Ensembl GRCh37.75 annotation and the six deposited human GSE59335 RNA-seq transcript quantifications. For chromosome 11, both tags regenerated all **11,059** deposited strict event IDs with exactly the same gene, chromosome, inclusion transcripts and total transcripts. These cover 5,342 positive-strand and 5,717 negative-strand events. A 10-nucleotide variable boundary produced 14,733 events. The original pooled IOI, filtered/unfiltered PSI, isoform PSI, empirical and classical differential workflows were also exercised. The clustering comparison uses the authors’ published human neuronal differentiation results with four groups of three samples. Their supplied SE input files start with an event row. Original clustering unconditionally skips the first input line and retains its behavior when replayed here. [Deposited data](https://github.com/comprna/SUPPA_supplementary_data/tree/877f885c915f521385c321760239cbaae932a0f9) · [Membership comparison](ORIGINAL-MEMBERSHIPS.json) · [Direct source runs](ORIGINAL-DIRECT.json)

Eight public source and tutorial objects totalling 37,364,236 bytes were recovered from exact GCS generations and checked by SHA-256. Each object’s original URL, size, checksum and restore command are recorded. A restored `refs/` directory supports the entire independent source benchmark. [Reference generation receipts](ORIGINAL-REFERENCES.json) · [Direct replay script](../../../tools/literature/suppa2/original_direct.py) · [Original tutorial](https://github.com/comprna/SUPPA/wiki/SUPPA2-tutorial)

The release-paired packaged comparison covered 20 analyses across all five original commands. Nineteen returned reportable results, including both clustering algorithms. All 82 scientific products from those runs, totalling 76,387,130 bytes, matched the independently launched source byte for byte. The remaining v2.3 classical run produced the same underlying source error and a packaged failure diagnostic. [Comparison by product](ORIGINAL-COMPARISON.json) · [Reproduction script](../../../tools/literature/suppa2/original_package.py)

In a separate genome-wide empirical run, v2.3 processed all 163,473 events in the public IOE across six samples. Every event was present in the authors’ deposited differential table. That table contains another 15,635 events. All 89,532 finite ΔPSI estimates agreed to within 1.12 × 10⁻¹⁶, and all 73,941 missing ΔPSI calls agreed. Using the available empirical reference distribution, 79,933 of 163,473 p-values agreed within 10⁻⁸. The median absolute p-value difference was 0.000500 and the largest was 0.0674. For the tutorial’s CHEK1 event, all six PSI measurements agreed with the printed values to within 2.97 × 10⁻¹¹. Its ΔPSI was 0.329619 and both runs returned an empirical p-value of zero. [Genome-wide comparison](ORIGINAL-TUTORIAL.json) · [Original analysis script](../../../tools/literature/suppa2/original_tutorial.py)

The original measured matrices, memberships, differential and clustering results are preserved privately with complete content verification. The public diagnostic controls separately verify that missing-transcript PSI remains `NA`, zero-expression PSI remains `nan`, and skipped/failed runs expose the required action. [Scientific restoration receipt](ORIGINAL-SCIENCE.json) · [Diagnostics](ORIGINAL-DIAGNOSTICS.json)
