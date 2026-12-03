# Repeat the MAJIQ PSI comparison

Restore `public-vignette.zip` using its generation-pinned command in `REFERENCE-GCS.json`, then verify the SHA-256. Extract its `bam/` and `gff3/` directories under `vignette/`. The public tutorial contains 19 human RNA-seq BAM subsets and an Ensembl release 94 GRCh38 annotation. Use the registered academic installation described in the [command guide](../../majiq.md).

Create `samples.tsv` for OmicsMatic and `experiments.tsv` for direct MAJIQ. All samples belong to a single technical group for this qualification.

```python
from pathlib import Path

bams = sorted(Path("vignette/bam").glob("*.bam"))
assert len(bams) == 19
with open("samples.tsv", "w") as samples, open("experiments.tsv", "w") as experiments:
    samples.write("sample\tgroup\tbam\n")
    experiments.write("group\tpath\n")
    for bam in bams:
        samples.write(f"{bam.stem}\tSRSF4\t{bam.resolve()}\n")
        experiments.write(f"SRSF4\t{bam.resolve()}\n")
```

Run the packaged workflow with `--threads 2 --batch-size 10 --min-experiments 0.01` and the extracted GFF3. For the direct comparison, run `majiq build --all-introns --min-experiments 0.01 --nthreads 2 ANNOTATION experiments.tsv BUILD`. Run `majiq psi-coverage --nthreads 1 --prefixes SAMPLE_NAMES -- BUILD/splicegraph.zarr BATCH.psicov.zarr SJ_FILES` once for the first ten samples and once for the remaining nine. Use the same sample order, names and corresponding `BUILD/NAME.sj` paths as the sheet. Finally, run `majiq psi --splicegraph BUILD/splicegraph.zarr --output-tsv direct.tsv --quantiles 0.025 0.5 0.975 --nthreads 1 -- BATCH_1.psicov.zarr BATCH_2.psicov.zarr`.

Compare the ordered data rows and column headers of the two PSI tables, excluding leading MAJIQ metadata comments. For the native extraction, run the study's `extract_ir_psi.py --input direct.tsv --output reference.tsv` and compare all values and missing cells with the packaged retained-intron table. The qualification also tested a single batch of 19, repeated the comparison on independent builds, and checked six additional SRSF4 inputs from the licensed academic distribution. [LaDDR reference extractor](https://github.com/daniel-munro/laddr-cluster/blob/262444ecbeeddef1cf4a43ebbfe9727e720a9be9/majiq/scripts/extract_ir_psi.py) · [Qualification](QUALIFICATION.json)
