# ilastik pixel classification and mask colocalization

Use `ilastik` to apply a trained pixel classifier, refit the classifier from its saved annotations, or count the overlap between two registered masks. Prediction and training use the original ilastik 1.4.0 Linux CPU distribution. Mask colocalization runs in Java.

## Classify an image

```sh
python3 tools/literature/ilastik/install.py --allow-install \
  --home "$HOME/.local/opt/omicsmatic/ilastik/1.4.0" --report install-report
java -jar omicsmatic.jar ilastik --method predict \
  --home "$HOME/.local/opt/omicsmatic/ilastik/1.4.0" --project IMCWorkflow.ilp \
  --image prepared.h5 --dataset image --export probabilities --out prediction
```

Use Python 3.12 or newer for the installer. Supply a trusted ilastik **Pixel Classification** project with the image channels in the order used for training. Use `--dataset` for HDF5 inputs. For TIFF, supply the image path alone. The output HDF5 dataset is `results/prediction.h5/exported_data`. The accompanying `prediction.json` records the axes, dimensions, class names and storage type.

| Export | Stored values |
| --- | --- |
| `probabilities` | One floating-point probability channel per class, in project order |
| `probabilities-u16` | The same class channels scaled by original ilastik to 0–65,535 |
| `labels` | One integer channel with classes numbered from 1 |

Use `--method retrain` with the same arguments to fit the saved pixel annotations and export both a prediction and `results/trained.ilp`. The command works on a copy of the source project. Annotations and training-image availability determine which models can be refitted. Use ilastik's GUI to draw or change annotations.

External training-image paths are resolved relative to the original project. If an image moved, supply a tab-separated `--training-map` with the header `lane`, `image`, `dataset`. Use the saved lane name, for example `lane0000`. Relative image paths are resolved from the map's directory. Leave the dataset cell empty for a TIFF. Keep the restored training images available when reopening the new model.

## Calculate conditional colocalization

```sh
java -jar omicsmatic.jar ilastik --method colocalization \
  --given-mask JAG1.tif --given-value 1 --target-mask NOTCH1.tif --target-value 1 \
  --out overlap
```

`colocalization.tsv` reports total pixels, both individual positive counts, the shared count and the probability of target positivity among pixels positive in the conditioning mask. Supply integer single-band PNGs or TIFFs. Multipage TIFFs are paired in page order. Register the masks on the same physical grid before counting. A zero denominator produces `NA` and a warning.

## Study comparisons

The lymph-node study trained a nucleus, cytoplasm and background classifier on patient image crops. Its two released CellProfiler projects each reference 367 image entries and document the steps around pixel classification. The **reference pipeline** it cites provides a trained ilastik model, 14 annotated crop images and exported example probability maps. These permit a comparison with preserved predictions and a separate retraining test. The authors' patient-specific ilastik model was not located in the checked deposits. [Study](https://doi.org/10.1038/s41586-026-10954-1) · [Reference model and results](https://doi.org/10.5281/zenodo.7997296)

The human limb atlas reported 26.3 million dual-positive pixels among 35.1 million JAG1-positive pixels. Their ratio rounds to the reported 0.75. These rounded totals verify the denominator convention. The checked repositories and Figure 5 source workbook did not supply the original paired masks. On two registered frames of public microscopy data, Java and NumPy both counted 32,999 shared pixels among 37,744 positive pixels in the conditioning frame. [Study](https://doi.org/10.1038/s41586-023-06806-x) · [Project and deposit audit](literature/ilastik/STUDY-SOURCES.json)

## Warnings and recovery

- **Exit 3** means the required runtime is unavailable. Use the specified original distribution on an authorized Linux x86_64 host. If installation is unavailable, skip prediction or retraining. The Java mask calculation remains available.
- **Exit 2** means the operation failed. Read `WARNINGS.md` and `runtime.log`, correct the reported input, model or axis issue, then use a new output directory. Original ilastik 1.4.0 rejects the upstream MitoCheck 0.6 example project while loading its saved label regions. Use the author's compatible release to inspect or re-export such a project.
- For completed runs, inspect any `WARNINGS.md` alongside the output axes and class order. Upstream tracking-solver messages concern tracking. This command uses the pixel-classification workflow. The installer records an absolute build-machine solver link omitted from the private installation.

For the 1,200 × 1,200 × 3 IMC test, the packaged 16-bit values matched a direct ilastik run. Against the reference pipeline’s deposited TIFF, 30 of 4,320,000 values differed. The largest difference was 656 on the 0–65,535 scale. One of the 1,440,000 pixels changed its winning class. In the separate floating-point comparison, 13 values differed from direct execution, with a maximum difference of 5.96 × 10⁻⁸. After refitting, independent application of the saved forest reproduced all 1,440,000 class labels.

Moving all 14 training-image references with the lane map reproduced all 250,000 class labels on one original crop.

The [qualification record](literature/ilastik/QUALIFICATION.json) contains the numerical comparisons. The [reference manifest](literature/ilastik/REFERENCE-GCS.json) contains generation-pinned recovery commands. To repeat the comparison, restore the reference files to one directory, run `tools/literature/ilastik/prepare.py` from it, then run `tools/literature/ilastik/compare.py JAR RUNTIME_HOME REFERENCE_DIR NEW_OUTPUT_DIR`. Run `check_paths.py` with the same first three arguments and a second new output directory for the relocation and missing-input checks. The comparison uses Python with NumPy, h5py, Pillow and the system libtiff.
