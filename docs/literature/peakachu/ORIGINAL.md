# Original Peakachu 2.3 for human chromatin contacts

`peakachu` exposes four original Peakachu operations on local Cooler files. The adapter calls the installed upstream command under the selected Python interpreter. A `.cool` path or a multi-resolution `.mcool::/resolutions/10000` URI is accepted. [Peakachu software](https://github.com/tariks/peakachu/tree/07de9a15a40b3b78bc496d01ed389ac7f6749552) · [Original release](https://pypi.org/project/peakachu/2.3/)

| Command | Original entry point | Outputs |
|---|---|---|
| `depth-original` | `depth` | Intra-chromosomal reads, coverage scaled to a human genome, suggested upstream depth class. |
| `train-original` | `train` | One original joblib forest per held-out chromosome and a table of file digests. |
| `score-original` | `score_chromosome` | Eight-column BEDPE of chromosome contact pixels passing the forest probability cutoff. |
| `pool-original` | `pool` | Eight-column BEDPE of selected loop summits passing the pooling cutoff. |

## Study use

P003 trained high-confidence models on GM12878 Hi-C at 2, 5 and 10 kb and applied those models to human H1 and HFFc6 Hi-C and Micro-C. Its combined calls include HiCCUPS. For ChIA-PET, the study trained 23 chromosome-held-out models from ChiaSig positives at 2 and 5 kb and targeted 90% recovery of the ChiaSig calls. For PLAC-seq, the study combined 10-kb MAPS calls with a 5-kb ChiaSig–Peakachu pipeline using the same training and filtering design. The paper reports manual inspection when choosing Hi-C and Micro-C probability cutoffs. The authors' public release includes component loops and scripts for combining them. The supplied loop files do not identify the original forest bytes or pre-pooling probability scores. A new score from public upstream pretrained forests is a transfer benchmark. [Study methods](https://doi.org/10.1038/s41586-025-09890-3) · [Released analysis code](https://doi.org/10.5281/zenodo.17456776) · [Released loop coordinates](https://doi.org/10.5281/zenodo.17451616)

## Installation

Use Python 3.10 on an existing compatible host. Use a new private directory for the computation environment. The installer verifies the original PyPI wheel and pins the main numerical dependencies, including scikit-learn 1.1.2, the serialization version embedded in the authenticated human forests.

```text
python tools/literature/peakachu/install_original.py --python /path/to/python3.10 --directory /private/peakachu-2.3
```

Use `--wheel FILE` for an existing verified upstream wheel and `--wheelhouse DIR` when dependencies are already available offline. The original wheel SHA-256 is `e1e1957dce2ba22aa29341428a1198d1316fdaf1bcea27080ac013bd8c0e69fa`. The source distribution SHA-256 is `07c838d6d51d78febd12171de1b8a2a92f61aff0123a471b30f6fbdfcf10ec38`. The LICENSE included in the source and wheel is MIT; the PyPI metadata also contains a GPLv3+ classifier. Refer to the original distribution when reviewing terms. The benchmark uses the unmodified installed package and reports its runtime versions. [Source release](https://pypi.org/project/peakachu/2.3/#files) · [Package license](https://github.com/tariks/peakachu/blob/07de9a15a40b3b78bc496d01ed389ac7f6749552/LICENSE)

## Run original commands

```text
java -jar omicsmatic.jar peakachu depth-original --map human.10000.cool --min-distance 50000 --python /private/peakachu-2.3/bin/python --out new-depth
java -jar omicsmatic.jar peakachu train-original --map human.10000.cool --positives human-loops.bedpe --resolution 10000 --weight weight --width 5 --seed 4703 --nproc 1 --python /private/peakachu-2.3/bin/python --out new-training
java -jar omicsmatic.jar peakachu score-original --map human.mcool::/resolutions/10000 --resolution 10000 --chromosome chr21 --weight weight --model high-confidence.2billion.10kb.w6.pkl --minimum-prob 0.85 --python /private/peakachu-2.3/bin/python --out new-pixels
java -jar omicsmatic.jar peakachu pool-original --scores new-pixels/scores.bedpe --resolution 10000 --threshold 0.95 --python /private/peakachu-2.3/bin/python --out new-loops
```

The score command accepts the two exact upstream models listed below. Supply a separately authenticated custom or locally trained forest with `--trusted-model-sha256 HEX`. The adapter copies the model into its private working directory, verifies those exact bytes and only then passes the private copy to joblib. A file hash supplied by the same untrusted party as a pickle cannot authenticate its source. A user can score a locally generated forest using the SHA-256 in that run's `models.tsv`.

| Authenticated upstream model | Input | SHA-256 |
|---|---|---|
| GM12878 high-confidence, 2 billion intra reads, 10 kb, w6 | ICE-balanced Hi-C or Micro-C | `e4872336b6be101bf736c0f7f8ca5f074ed86e8eeae15a49af3059dfdd17e3d7` |
| GM12878 H3K4me3 PLAC, 125 million intra reads, 5 kb | Raw PLAC contact counts | `534b02c39d4853620853aa6ecb6cb2bd0be86fc2156efebc3924f840c4413238` |

To retrieve these source models, use the links in the versioned upstream README, with HTTPS on the Northwestern model host. The original HFFc6 assay depth informed the PLAC comparison. A genome-equivalent depth calculated from a single chromosome can differ from the true whole-map read depth. [Upstream model catalog](https://github.com/tariks/peakachu/blob/07de9a15a40b3b78bc496d01ed389ac7f6749552/README.md)

## Inputs, outputs and diagnostic recovery

Training requires real cis BEDPE positive labels and at least two chromosomes. It uses all supplied positives for the genomic-distance density estimate before collecting chromosome-specific training examples. For a completely held-out target chromosome, remove its positive labels before training. The held-out forest excludes the target chromosome's feature vectors. Set `--seed` and `--nproc 1` for reproducible seeded comparisons. Training on the three complete reference chromosomes reproduces the held-out feature-vector design and uses the full provided label set for the distance prior. The project seed sets both NumPy and Python random generators before invoking the upstream console script. Upstream training defaults include 100-tree forests, a five-fold Matthews correlation coefficient grid search and width five.

`score-original` validates the Cooler resolution, chromosome and weight-column name. Its distance bounds are in bins. Upstream clamps the lower bound to at least the forest window half-width plus one. It writes pixels with probability strictly **greater than** `--minimum-prob`. Pooling includes pixels whose scores are **greater than or equal to** `--threshold`. Both original BEDPE files contain chromosome, start and end for each anchor, followed by forest probability and contact signal. In release 2.3 that last column is the balanced matrix signal when a weight is selected or the raw count with `--weight raw`. Output contains no header. The score and pool receipts give row counts even when zero.

**SKIP3** means a requested file, compatible Python, Peakachu 2.3 or a required dependency is unavailable. Restore the input or dependency, select the correct interpreter with `--python` or `PEAKACHU_PYTHON`, and retry in a new directory. **FAIL2** records malformed data, an unknown or mismatched model digest, an invalid Cooler selection, an upstream failure or a timeout. Read `WARNINGS.md`, then inspect `original.log` and `command.log` when retained. A successful zero-row result is marked separately. Use `--timeout-seconds` for larger runs. The depth command uses a dense matrix for each chromosome and can require substantial RAM at fine resolution.

The GM12878 control uses the original Rao 10-kb Cooler and Mumbach H3K27ac HiChIP label set linked in Peakachu's own example. The three-chromosome projection preserves every intra-chromosomal count and original balancing weight on chr19, chr21 and chr22. It contains 399 positive labels (217, 73 and 109), 13,258,280 stored cis pixels and 95,756,653 raw contacts. Run `tools/literature/peakachu/original_reference.py` to produce the bounded files, then `original_qualification.py` to compare original and packaged runs, including model trust and empty-call behavior.

Full GCS readback verified all nine archived reference objects. The reference list gives original URLs, exact GCS generations, byte counts, checksums and the recovery command. The 175-million-read PLAC model was inspected as a depth alternative; the published-data run used 125 million. [Verified references](ORIGINAL-REFERENCES.json)

## Measured package comparison

On GM12878 chromosome 21, the official 10-kb forest produced 4,178 balanced and 5,232 raw contact scores above 0.85. At pooling cutoffs 0.85, 0.90 and 0.95 it retained 486, 362 and 235 balanced summits, and 1,053, 710 and 395 raw summits. Each score and pool output was byte-identical to a direct original invocation. For the three-chromosome projection, the 50-kb minimum-distance depth call reported 69,073,991 reads.

Three newly trained forests were byte-identical to the independently seeded direct training run. The chr21 holdout forest produced 1,456 identical scored pixels above 0.85. The five-fold model selection MCCs are within-training diagnostics. A separate real multi-resolution Cooler control reproduced 473 rows over the 9–14-bin distance interval. The packaged tests also confirmed an empty result at a strict scoring threshold of 1, rejection of an untrusted or altered model and a mismatched resolution, and a missing-runtime skip. [Per-operation outputs and scientific receipt](ORIGINAL-QUALIFICATION.json)
