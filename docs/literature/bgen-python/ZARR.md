# DeepRVAT Zarr scores to BGEN

`bgen-writer deeprvat-original` runs the authors’ `make_regenie_input_` function on their native files. It authenticates the complete `associate.py` before loading the conversion function and uses the original Python BGEN writer. It writes `pseudovariants.bgen`, `pseudovariants.sample`, the index produced by that writer, and `conversion.json` with the source edition, dimensions, dependencies and input/output hashes. [Paper](https://doi.org/10.1038/s41588-024-01919-z) · [July code deposit](https://doi.org/10.5281/zenodo.12742874) · [September tagged source](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/deeprvat/deeprvat/associate.py)

## Set up the conversion runtime

Use an isolated Python environment. One tested combination uses Python 3.8.20, NumPy 1.21.6, pandas 1.5.3, PyArrow 11.0.0, PyRanges 0.0.129, Zarr 2.13.6, numcodecs 0.11.0, tqdm 4.59.0 and setuptools 67.8.0. The paper reports `bgen==1.6.1`. The tagged release environment pins `bgen==1.6.3`. Preserve the edition when comparing bytes. The commands below use the September release. [CPU environment](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/deeprvat_env_no_gpu.yml) · [GCS restore records](ORIGINAL-REFERENCES.json)

```sh
python3.8 -m venv bgen-study-env
bgen-study-env/bin/python -m pip install 'numpy==1.21.6' 'pandas==1.5.3' \
  'pyarrow==11.0.0' 'pyranges==0.0.129' 'zarr==2.13.6' 'numcodecs==0.11.0' \
  'tqdm==4.59.0' 'setuptools==67.8.0' 'bgen==1.6.3'
curl -fL -o associate.py https://raw.githubusercontent.com/PMBio/deeprvat/f0a2e2535e32128b67c97b48b48082e6f344a173/deeprvat/deeprvat/associate.py
echo 'ffc2efb78aa7be0ad3c9ac171ec02af8be672e95e2e2c1b52d205a4abe8e31b4  associate.py' | sha256sum -c -
```

## Convert a release-format score panel

```sh
java -jar omicsmatic-0.4.1.jar bgen-writer deeprvat-original \
  --python "$PWD/bgen-study-env/bin/python" --source "$PWD/associate.py" \
  --burdens scores/burdens.zarr --genes scores/genes.npy \
  --samples scores/sample_ids.zarr --xy phenotypes/xy \
  --metadata gene_ids.parquet --gtf genes.gtf.gz --repeat mean --out bgen-result
```

The burden array is sample × gene × repeat. The NPY vector contains the ordered gene IDs. The Parquet `id` and `gene` columns link them to the exact versioned `gene_id` in the protein-coding GTF records. PyRanges converts the GTF to half-open intervals. The stored pseudovariant position is the gene interval’s **length**, `End − Start`. Source gene order may therefore be non-genomic. The Oxford sample file uses each burden sample ID for both family and individual. [Study workflow](PAPERS.md)

- The **July deposit** takes all five files from one directory. Point `--xy` to that directory and use its `burdens.zarr`, `genes.npy` and `sample_ids.zarr` as the matching arguments. Keep the rows of `x.zarr` and `y.zarr` aligned to the same IDs. Specify `--repeat mean` or a nonnegative index. The July source SHA-256 is `b5e6e4f2812317fe9736233af6e6d279d1a98aec1574fb05043e6ff789aa818c`.
- The **September release** reads phenotype `sample_ids.zarr`, `x.zarr` and `y.zarr` from `--xy`. It obtains BGEN sample order from the separately supplied burden sample IDs. `--repeat -1` selects the final repeat. `--repeat mean` takes the arithmetic mean across repeats before quantization. This operation writes the genotype and sample outputs. The original conversion materializes the selected repeat or repeat mean in memory, so size memory for the full sample × gene matrix.

## Warnings and required actions

**The allele coding affects the sign of association results.** P154 uses the probability triple `(score, 0, 1-score)` for `AA, AC, CC`. The diploid dosage for **A** is twice the impairment score. The code’s `--ref-first` option in REGENIE makes **C** the effect allele. A score-increasing coefficient has the opposite sign when reported for C. These arbitrary letters identify score directions. The 16-bit BGEN grid introduces a maximum A-dosage rounding error of one unit in 65,535 for the original source encoding. [Published association workflow](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/pipelines/association_testing/regress_eval_regenie.snakefile)

**Explicit imputation INFO filtering can remove every pseudovariant.** On the eight-gene, 3,202-person measured control, REGENIE 3.4.1 reported all eight tests with its default INFO handling. Adding `--minINFO 0` left zero reported tests. Inspect the accepted marker count and the original analysis settings before interpreting an empty result. The published step-2 workflow uses `--ref-first`. Its effect allele C produced the opposite beta to A, with identical significance in all eight quantitative controls. These phenotypes were generated to test the file conversion and allele direction.

PLINK 2 needs contiguous chromosomes for dosage export. The input gene order may interleave chromosomes. Run `--make-pgen --sort-vars` on a derived copy, match columns by pseudovariant ID and select the requested allele with `--export-allele`. On the measured panel all 25,616 dosages per allele agreed on the 1/16,384 PLINK integer grid. [Reproducible downstream check](../../../tools/literature/bgen_python/downstream.py)

**SKIP3** identifies missing files, array components, an unavailable Python environment or incompatible dependencies. Restore the indicated prerequisite and rerun in a new output directory. **FAIL2** identifies an unrecognized source digest, an invalid repeat, misaligned inputs or an upstream conversion error. Check `WARNINGS.md` and the release layout. Raw UK Biobank impairment scores require approved access. [Native Java commands](NATIVE.md) · [Paper and study controls](PAPERS.md)
