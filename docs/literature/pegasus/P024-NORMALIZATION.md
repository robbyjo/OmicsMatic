# Normalization in the cross-disorder brain atlas

The atlas Methods report Pegasus 1.7.0 and Scanpy 1.9.1 and describe standard Pegasus normalization. The released QC script calls Scanpy `normalize_total(target_sum=None, inplace=False)` followed by `log1p`. The scaling target matters when comparing normalized expression. [Atlas Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600946/#Sec19) · [Released script, lines 176–184](https://github.com/DiseaseNeuroGenomics/PsychADxD/blob/168c2435f9ed026b2fd38ad34681bca41853d884/2_taxonomy/PsychAD_pegasus_end2end_1_qc.py#L176-L184) · [Pegasus 1.7.0 normalization](https://pegasus.readthedocs.io/en/1.7.0/api/pegasus.log_norm.html)

## Original measurements and observed differences

The public RADC cohort contains 693,682 nuclei. We selected every nucleus sharing the donor identifier in its first deposited row and retained source order and all 34,176 input features. The panel had 959 nuclei, 3,021,218 stored entries and 8,128,308 total counts. [CELLxGENE collection](https://cellxgene.cziscience.com/collections/84ce6837-548d-4a1f-919f-0bc0d9a3952f) · [Versioned RADC H5AD](https://datasets.cellxgene.cziscience.com/ece85f2f-a73a-439a-8d83-f07cb763ea54.h5ad)

| Operation | Result on this donor panel |
| --- | --- |
| Original Pegasus with its default 0.05% robust-gene cutoff | 31,138 genes had a stored count and all passed the cutoff. Pegasus used a per-cell target of 100,000. |
| Packaged `normalize-original` | All 3,021,218 normalized float32 values matched original Pegasus exactly. The saved raw counts, cell and feature order, robust flags and scales also matched in both packages. |
| Native Java `log-norm` | Cell scales, gene flags and sparse coordinates matched upstream. Of 3,021,218 values, 2,874,824 matched bit-for-bit. The maximum difference was one float32 rounding step (absolute difference at most 9.54 × 10⁻⁷). |
| Stricter 5% cutoff, tested separately | 12,946 genes set the scale. All 31,138 expressed genes remained in the output. Every Java value stayed within one float32 rounding step of upstream, including genes outside the denominator. |
| Released Scanpy calls | The median positive library size was 5,927. All 3,021,218 stored values differed from default Pegasus. The median absolute difference after log transformation was 2.196. |

These measurements cover one published donor. The exact normalization used for each downstream figure remains unresolved.

## Repeat the comparison

Run from the repository root with a fresh directory for each output. The extractor uses `h5py`, `fsspec[http]`, NumPy, SciPy and threadpoolctl. It reads byte ranges from the versioned H5AD and reports hashes of the decompressed count and axis files. Use separate interpreters for the original packages. [Panel extractor](../../../tools/literature/pegasus_p024_inputs.py) · [Upstream comparator](../../../tools/literature/pegasus_p024_normalization.py)

```sh
python tools/literature/pegasus_p024_inputs.py --out p024-counts
/path/to/pegasus-1.7.0/bin/python tools/literature/pegasus_p024_normalization.py pegasus --source p024-counts --out pg-result
/path/to/scanpy-1.9.1/bin/python tools/literature/pegasus_p024_normalization.py scanpy --source p024-counts --out scanpy.npz
java -jar omicsmatic.jar pegasus log-norm --matrix p024-counts/matrix.mtx.gz --features p024-counts/features.tsv.gz --barcodes p024-counts/barcodes.tsv.gz --out java-result
python tools/literature/pegasus_p024_normalization.py compare --source p024-counts --native java-result --original pg-result --scanpy scanpy.npz --result comparison.json
```

For the sensitivity comparison, pass `--percent-cells 5` to Pegasus and Java and select new output paths. The native Java command runs without Python. A cell with zero robust-gene depth fails with exit 2. [Commands, prerequisites and warnings](../../pegasus.md)
