# Original DeStruct caller

## What ran

The human Mondrian breakpoint quick-start supplies two aligned BAMs, their indexes and three previously deposited DeStruct outputs. The input files contain 99,995 mapped tumour reads and 19,995 mapped normal reads. All mapped reads are on chromosome 20. Both BAM sequence dictionaries contain chromosomes 20, 21 and 22, with lengths matching the authors' GRCh37-lite reference exactly. The cell and sample identifiers in the input metadata refer to this software fixture. The analysis below qualifies the external control. The P011 sources and results are recorded separately in [the study input inventory](STUDY-INPUTS.json) and [study results](STUDY-RESULTS.json). [Authors' public fixture](https://github.com/mondrian-scwgs/mondrian/blob/9f028c789c460e6b79c74765acee050629832d7a/docs/quickstart/breakpoint_calling_destruct.md) · [Public input and expected-output archive](https://mondriantestdata.s3.amazonaws.com/breakpoint_calling_testdata.tar.gz)

The authors' Mondrian breakpoint image `quay.io/mondrianscwgs/breakpoint_calling` at digest `sha256:7af3525a764e25b36e6378cffd940b398f7f8b3286271b2437feb5a3f96f7cff` reports DeStruct `0.4.22+3.gfb57c62` and Pypeliner `0.5.18`. Its `destruct run` command processes both libraries jointly. It emits a breakpoint table, per-library support table and headerless supporting-read table. The public comparison uses `tumour` and `normal` in that order. The separate `extract_somatic` command applies a control-library filter downstream. [DeStruct source revision](https://github.com/amcpherson/destruct/tree/fb57c62ba572af744f4f464581d20e85b3075907) · [Original Mondrian task](https://github.com/mondrian-scwgs/mondrian_tasks/blob/fd483ac603a1a001cca8bf8be4d66ac2e9e2c962/mondrian_tasks/breakpoint_calling/destruct.wdl)

The original parser accepts `destruct run --help`. Obtain the installed version with `python -c 'import destruct; print(destruct.__version__)'` in its environment. An institution can supply its original installation or use the author image. The author’s Conda metadata lists MIT for DeStruct. The separately bundled Blossom V library permits evaluation and noncommercial research, restricts public code redistribution and requests a citation to Vladimir Kolmogorov’s 2009 paper in resulting publications. OmicsMatic calls an externally supplied executable. The reference archive contains human reference data and indexes. [DeStruct license declaration](https://github.com/amcpherson/destruct/blob/ea3ef5f204de48161e262ec441f941ada790b20c/conda/destruct/meta.yaml) · [Blossom V terms](https://github.com/amcpherson/blossomv/blob/v2.04_r4/LICENSE) · [Blossom V publication](https://doi.org/10.1007/s12532-009-0002-8)

## Result on the public fixture

The original caller completed 60 workflow jobs. It recovered every one of the 313 deposited oriented breakend pairs, including 52 deletions, 44 duplications, 100 inversions and 117 translocations. Prediction IDs, gene annotations, read counts, split-read counts and inserted sequences matched on every breakpoint. The 314 library records were byte-identical. Three floating-point score columns differed by at most 5.33 × 10⁻¹⁵ in absolute value. All 8,152 supporting-read IDs, sequences, qualities and exclusion flags matched in order. The image appended `:CB_SA123` to the comment on each of the 8,120 tumour reads. These two differences account for all of the full-row discrepancies. [All three source comparisons](ORIGINAL-RUN.json)

Two private launch methods used the same unmodified Python modules and C++ executables from the author's image. One ran them inside its filesystem with PRoot. The faster one ran the same extracted binaries using their original interpreter, libraries and editable dependency paths. The complete normal library statistics, score calibration table and both decompressed normal calibration FASTQs matched byte for byte between the two modes. An additional 4,194,304-byte tumour score prefix matched. The first 1,000 normal seed records independently produced 2,098,423 identical scoring bytes. The native execution then finished the full joint analysis. [Launcher and binary checks](ORIGINAL-RUN.json)

## Reproduce the control

Restore the eleven human reference members from the generation and checksum in [ORIGINAL-REFERENCES.json](ORIGINAL-REFERENCES.json). They include the FASTA, FAI, six Bowtie indexes, gene annotations, DGV annotations and satellite repeat intervals. The receipt verifies all eleven original members and the complete GCS object. The authors also host the original reference archive. The fallback command below verifies its original size and SHA-256 and restores only the human DeStruct files into a new directory. [Authors' reference instructions](https://github.com/mondrian-scwgs/mondrian/blob/9f028c789c460e6b79c74765acee050629832d7a/docs/quickstart/README.md)

```sh
python3 tools/literature/destruct/original_reference.py \
  docs/literature/destruct/ORIGINAL-REFERENCES.json reference
```

Prepare a configuration file using absolute paths visible to DeStruct. The upstream WDL sets the first three variables. The additional chromosome setting selects the exact dictionary of this public fixture and reduces its 277 default partition tasks to seven. The seventh partition handles endpoints outside the enumerated chromosome pairs.

```python
genome_fasta = "/path/to/reference/GRCh37-lite.fa"
genome_fai = "/path/to/reference/GRCh37-lite.fa.fai"
gtf_filename = "/path/to/reference/GRCh37-lite.gtf"
chromosomes = ["20", "21", "22"]
```

Restore the public BAM archive using [NATIVE-REFERENCES.json](NATIVE-REFERENCES.json) and extract its `breakpoint_testdata` directory. In the caller environment, use a fresh output directory and an absolute path to the configuration file.

```sh
mkdir direct
destruct run /path/to/reference direct/breakpoints.tsv direct/libraries.tsv direct/reads.tsv \
  --bam_files breakpoint_testdata/medium.bam breakpoint_testdata/normal.bam \
  --lib_ids tumour normal --config /path/to/fixture.config.py \
  --tmpdir direct/tmp --pipelinedir direct/pipeline --submit local --maxjobs 1
python3 tools/literature/destruct/original_compare.py \
  --direct direct --published breakpoint_testdata --output direct-comparison.json
```

The comparator checks ordered six-field breakend pairs, the full source rows, support by prediction and library, and all eight fields of each supporting-read row with multiplicity. The published controls contain 313 unique breakpoints, 314 per-library records and 8,152 read records. A missing executable, incompatible reference or failed worker requires correction and a fresh validated run before reporting new breakpoints.
