# Peakachu in the human 4D Nucleome study

P003 is the one paper in the fixed 250-paper corpus that names Peakachu. It uses the program to predict chromatin loops in H1 embryonic stem cells and HFFc6 fibroblasts. The study reports the assay, training labels, genomic resolutions and how it chose probability cutoffs. The authors deposited component calls and the final unions. The study-specific fitted forests, pixel probabilities and numerical cutoffs for the contact maps could not be recovered. [Study Methods](https://doi.org/10.1038/s41586-025-09890-3) · [Frozen paper census](STUDY-ROLES.json) · [Original Peakachu methods](https://doi.org/10.1038/s41467-020-17239-9)

| Study assay | Reported Peakachu use | Companion caller |
| --- | --- | --- |
| Hi-C and Micro-C | Train on GM12878 Hi-C using loops supported by at least two of eight platforms. Predict in H1 and HFFc6 at 2, 5 and 10 kb. Select cutoffs by visual inspection. | cooltools dots 0.5.1 at 5 and 10 kb |
| CTCF and Pol II ChIA-PET | Train on ChiaSig calls at 2 and 5 kb, leaving out one chromosome at a time. Choose a cutoff covering 90% of ChiaSig interactions. | ChiaSig consensus from runs with differing parameter settings |
| H3K4me3 PLAC-seq | Use the analogous ChiaSig–Peakachu approach at 5 kb. | MAPS at 10 kb |

The complete 125,924,104-byte Zenodo code archive contains 38 component BEDPEs and the union script. All 39 match the previously verified source files byte for byte. The independent Zenodo release, the code deposit and the uncompressed 4DN portal downloads also agree byte for byte on both final files, with **141,365 H1 and 146,140 HFFc6 union rows**. These rows carry assay support aggregated across callers and resolutions. [Deposited components and scripts](https://doi.org/10.5281/zenodo.17456776) · [Final loop calls](https://doi.org/10.5281/zenodo.17451616) · [Archive comparisons](STUDY-DEPOSIT.json) · [Published union reproduction](../maps/PAPERS.md)

## Five measured chromosome 21 maps

We read all cis pixels on chromosome 21 from each of the two lines’ Hi-C and Micro-C maps at 10 kb and from HFFc6 H3K4me3 PLAC-seq at 5 kb. The five inputs contain **8,647,895 nonzero pixels**. Each projection was checked against the source chromosome coordinates, counts and available genome-wide weights. The PLAC source supplies raw counts. Its 1,328,383 chr21 contacts also agree with the independently reconstructed 4DN pairs count. The reference archive includes these five maps and the HFFc6 PLAC chr20 and chr22 training inputs. [Exact generations and accession links](STUDY-REFERENCES.json) · [Independent pairs check](../maps/PAPERS.md)

For Hi-C and Micro-C we used the upstream GM12878 high-confidence 2-billion-read model, whose training-positive definition names the same eight platforms as P003, with the genome-wide Cooler weights. For PLAC we used the upstream 125-million-read H3K4me3 model and raw counts. The 4DN QC reports 113,063,855 short and long cis PLAC reads in total. Each transferred forest has 100 trees and uses a 13 × 13 contact window. We set a 6–300-bin scoring interval. With a six-bin window radius the upstream scorer starts at seven bins. It retained pixels with probability strictly above 0.5 and pooled them at 0.80, 0.90 and 0.95. These cutoffs are transfer benchmarks. The deposited paper does not specify the actual maps' numerical cutoffs or provide their model identities. [Upstream model descriptions](https://github.com/tariks/peakachu/blob/07de9a15a40b3b78bc496d01ed389ac7f6749552/README.md) · [Direct original results](STUDY-DIRECT.json)

| Assay | Pixels above 0.5 | Fresh loops at 0.90 | Released 10-kb Feng or 5-kb PLAC component | Exact anchor pairs | Released pairs with a nearby fresh call |
| --- | ---: | ---: | ---: | ---: | ---: |
| H1 Hi-C | 24,262 | 657 | 129 | 52 | 88 |
| H1 Micro-C | 18,688 | 582 | 112 | 54 | 81 |
| HFFc6 Hi-C | 26,112 | 670 | 91 | 43 | 67 |
| HFFc6 Micro-C | 20,096 | 583 | 82 | 40 | 54 |
| HFFc6 PLAC | 15,783 | 257 | 316 | 81 | 141 |

The nearby-call column uses the article’s strict two-anchor tolerance. For each released pair the discrepancy at both anchors must be below the smaller of 15 kb and one fifth of its separation. Identical bin widths make start and midpoint differences equivalent here. The four Hi-C and Micro-C source files carry the authors' `Feng` label. The separate `Job` files carry 4DN dot-call accessions and are scored separately in the result table. A file name alone cannot establish an undocumented model or cutoff. At the 0.90 cutoff, 124 of the 257 fresh PLAC calls match at least one released PLAC pair within tolerance, and 141 of 316 released pairs match at least one fresh call. One-to-many matches explain the different directional counts. [All cutoffs, source components and exact matches](STUDY-CALLS.tsv)

The packaged native and original routes scored and pooled all five matrices. Across 40 comparisons, all **227,800 row comparisons** matched unmodified Peakachu 2.3 in genomic coordinates, row order, probability, and raw or balanced center signal. This count includes the same direct reference checked with both engines. [Packaged comparison](STUDY-PACKAGE.json)

## Chromosome-held-out PLAC training

The P003 paper trained a PLAC classifier for each chromosome on labels derived from the other chromosomes. We independently trained the unmodified program using the 305 chr20 and 357 chr22 pairs in the authors’ released peak-anchored HFFc6 component. The entire chr21 label set was excluded from both the training labels and the upstream empirical distance prior. The chr21 forest trained on 422 positive and 422 sampled negative windows and scored all measured chr21 cis contacts. It retained 22,074 scored pixels and produced 595 loops at a 0.90 pooling cutoff. These inputs specify a two-training-chromosome benchmark. The original 22-chromosome training sets and the underlying ChiaSig runs are unavailable. [Holding out chr21](STUDY-HOLDOUT.json)

The packaged training command produced byte-identical forests for all three holdouts. Both scoring and pooling implementations reproduced the direct held-out model predictions, including all 48,432 ordered row comparisons over both engines and three pooling thresholds. [Packaged holdout training and predictions](STUDY-HOLDOUT-PACKAGE.json)

Of 161 chr21 peak-anchored source rows, 56 lay outside the tested genomic distance bounds. The remainder mapped to 103 distinct eligible centers after choosing the highest-contact pixel in each original anchor rectangle. The new forest scored 76 centers above 0.5 and 37 at or above 0.90. The transferred PLAC model scored 75 and 33, respectively. In 83 strata containing 386 unlabelled controls matched by distance and read count, the mean probability ordering concordance was 0.591 for the new forest and 0.612 for the transfer model. Each positive contributes equal weight. Scores censored below the reporting threshold are tied. This comparison measures recovery of the deposited labels; unlabelled contacts can also be real loops. [Held-out labels, control selection and counts](STUDY-HELDOUT-LABELS.json)

## Reproduce the study runs

Use the GCS archive and the `restore` and `unpack` commands in the reference manifest. Set `WORK` to its unpacked directory, `ORIGINAL` to the Peakachu 2.3 environment, `MODELS` to the verified upstream pickle directory, `FORESTS` to the directory with the exported `hic-10kb.tsv.gz` and `plac-5kb.tsv.gz`, and `COMPONENTS` to the previously verified 38 study BEDPEs. The preparation interpreter `PY` needs cooler, h5py, NumPy, pandas, SciPy and requests. Each run writes to a new output directory. [Study drivers](../../../tools/literature/peakachu) · [Map references](STUDY-REFERENCES.json) · [Component references](../maps/STUDY-REFERENCES.json) · [Original runtime](ORIGINAL.md)

```bash
set -eu
: "${WORK:?}" "${ORIGINAL:?}" "${MODELS:?}" "${FORESTS:?}" "${COMPONENTS:?}" "${PY:?}" "${JAR:?}"
# Restore each authenticated forest under the filename used by the study driver.
mkdir -p "$FORESTS"
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/peakachu/portable-forests/high-confidence.2billion.10kb.w6.forest.tsv.gz#1796874151576156' "$FORESTS/hic-10kb.tsv.gz"
test "$(sha256sum "$FORESTS/hic-10kb.tsv.gz" | cut -d ' ' -f 1)" = ff9e1bfad315adadd193831d2076ed4c5f0aa0f530ca4fe405d6e9c441b214f6
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/peakachu/portable-forests/H3K4me3-PLAC-peakachu-pretrained.125million.5kb.forest.tsv.gz#1796874264593816' "$FORESTS/plac-5kb.tsv.gz"
test "$(sha256sum "$FORESTS/plac-5kb.tsv.gz" | cut -d ' ' -f 1)" = 1936095c1c43e2c30c4a7911f2e16d8c413083df379a3d971cfa52ed27d56663
src="$PWD/tools/literature/peakachu"
"$PY" "$src/study_direct.py" --peakachu "$ORIGINAL/bin/peakachu" --models "$MODELS" --maps "$WORK/maps" --out "$WORK/direct"
"$PY" "$src/study_calls.py" --maps "$WORK/maps" --source "$COMPONENTS" --direct "$WORK/direct" --out "$WORK/call-comparison.tsv"
"$PY" "$src/study_holdout.py" --maps "$WORK/maps" --training-maps "$WORK/plac-train-input" --labels "$COMPONENTS/HFFc6.PLAC-H3K4me3.peakachu.clustered.peak_based.bedpe" --out "$WORK/holdout" --python "$ORIGINAL/bin/python" --peakachu "$ORIGINAL/bin/peakachu"
"$PY" "$src/study_heldout_labels.py" --map "$WORK/maps/HFF-PLAC/chr.cool" --peak-labels "$COMPONENTS/HFFc6.PLAC-H3K4me3.peakachu.clustered.peak_based.bedpe" --binned-labels "$COMPONENTS/HFFc6.PLAC-H3K4me3.peakachu.clustered.5kb.bedpe" --transfer "$WORK/direct/HFF-PLAC" --holdout "$WORK/holdout" --out "$WORK/heldout-labels.json"
common=(--jar "$JAR" --python "$ORIGINAL/bin/python" --map-root "$WORK/maps" --models "$MODELS" --forests "$FORESTS" --direct "$WORK/direct")
"$PY" "$src/study_package.py" "${common[@]}" --out "$WORK/packaged"
"$PY" "$src/study_package.py" "${common[@]}" --holdout "$WORK/holdout" --exporter "$src/export_forest.py" --out "$WORK/packaged-holdout"
```
