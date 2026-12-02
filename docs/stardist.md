# StarDist nuclei segmentation

The `stardist` command calls the original StarDist 0.9.1 CPU runtime. Three profiles accept prepared two-dimensional images. Two more profiles fit and apply a three-dimensional model. The command writes a sparse label matrix for a plane or a labelled TIFF for a volume, together with an object-size table. Label 0 is background. The four catalogued papers omit the underlying Python StarDist version. [Paper roles](literature/stardist/SOURCE-ROLES.json) · [Study sources](literature/stardist/STUDY-SOURCES.json)

## Warnings and required actions

- **Missing dependency, model or installation permission.** Skip the analysis. Exit 3 records the missing runtime or weights. Inspect `WARNINGS.md` and `analysis-status.json` in the output directory. Installation runs only when explicitly enabled. Use a new directory for each run.
- **Failed analysis.** Exit 2 records the reason in `WARNINGS.md` and details in `runtime.log` when execution started. Check scale, channel, thresholds and tile dimensions. Only completed runs publish `results/`. A completed run with zero detections carries its own warning.
- **Image preparation changes the result.** Supply a stain image or an expression-derived image prepared in the coordinate system used for bin assignment. Confirm resolution from the slide metadata. The 2-µm width of an HD bin differs from the pixels used for segmentation. Cropping changes the coordinate origin. Record the crop and scale before assigning a bin to a nucleus.
- **Custom study models.** P010 requires its training material, prepared 3D composites or fitted model to repeat the published field-of-view predictions. P158 requires its in-house classifier and layer labels. Its cited Zenodo deposit returned HTTP 410. The separate P051 ImageJ DAPI analysis also remains open. [Study-specific sources and limits](literature/stardist/STUDY-SOURCES.json)

For the fluorescence profile, inspect the intensity range after decoding. The upstream wrapper reads 8-bit grayscale through OpenCV. Its default conversion turned a 16-bit microscopy control with values 0–235 into all zeros. Storing those same intensities as an 8-bit PNG preserved every value and provided an informative test. Choose and document a suitable conversion for the actual image.

## Profiles and inputs

| Profile | Required input | Operation and defaults |
| --- | --- | --- |
| `adrenal-he` | H&E at 0.5 µm/pixel | bin2cell 0.3.0, `2D_versatile_he`, probability 0.01, model NMS 0.3. The archived adrenal notebook applies these settings to both slides. |
| `lung-he` | H&E at 0.38 µm/pixel | bin2cell 0.3.2, `2D_versatile_he`, probability and NMS both 0.1. |
| `lung-gex` | Prepared expression image at 0.38 µm/pixel | bin2cell 0.3.2, `2D_versatile_fluo`, probability and NMS both 0.1. The authors smoothed their expression image with sigma 5 before segmentation. Supply the already-smoothed image. |
| `volume` | Single-channel ZYX TIFF and `--model-dir DIR`, or explicit demo selection with `--models DIR` | Normalizes intensity using percentiles 1 and 99.8 and applies the model. The custom directory must contain a compatible config and HDF5 weights. Named demo weights come from the upstream model collection. |
| `train-volume` | `--pairs TSV --training-config JSON` | Trains upstream StarDist3D using integer instance masks and an explicit train/validation split. Retains configuration, fitted weights, loss history and pair checksums. |

The plane profiles use the original wrapper's channel conversion, precision, percentile normalization and tiled prediction. Their default block size is 4096, overlap 128 and context 128. For small crops, set a network-grid-aligned block no larger than the shorter side and greater than overlap plus twice the context. The object table counts pixels or voxels. Deriving physical area or volume requires calibrated pixel or voxel dimensions.

## Installation and use

From the checkout root, install into a new user-owned directory on Linux x86_64 with CPython 3.12. The installer verifies hashes for the package wheels and the three upstream weight archives. A local `--archives DIR` can supply previously restored archives. The runtime stays outside the repository. [Package lock](../tools/literature/stardist/linux-cp312.lock) · [Reference sources and verified GCS generations](literature/stardist/REFERENCE-GCS.json)

```sh
python3.12 tools/literature/stardist/install.py --allow-install \
  --prefix "$PWD/stardist-env" --report "$PWD/stardist-install.json"
java -jar omicsmatic.jar stardist --profile adrenal-he \
  --python "$PWD/stardist-env/bin/python" --image adrenal-crop.png \
  --block-size 1024 --out adrenal-mask
java -jar omicsmatic.jar stardist --profile train-volume \
  --python "$PWD/stardist-env/bin/python" --pairs pairs.tsv \
  --training-config training.json --out fit
java -jar omicsmatic.jar stardist --profile volume \
  --python "$PWD/stardist-env/bin/python" --model-dir fit/results/model \
  --image composite.tif --out volume-mask
```

The TSV header is `split<TAB>image<TAB>labels`. Each row specifies `train` or `validation`. Relative image and mask paths resolve against the TSV directory. Use distinct, identically shaped image/mask pairs and nonnegative integer labels with foreground. Define rays, three-axis anisotropy, grid and patch size, epochs, steps per epoch, batch size and seed in JSON. The following short configuration exercises the training interface on small volumes. Choose appropriate geometry and training duration for a study.

```json
{"rays":24,"anisotropy":[1,1,1],"grid":[1,1,1],"patch_size":[16,16,16],
 "epochs":2,"steps_per_epoch":2,"batch_size":1,"seed":42,
 "unet_n_depth":1,"unet_n_filter_base":8,"validation_patches":1}
```

## Validation and recovery

Across four 2D controls and two 3D controls, all 3,623,446 pixel or voxel labels matched independent upstream calls. On the labelled 2D fluorescence control, instance F1 at IoU 0.5 was 0.971. The pretrained 3D demonstration model scored 0.741. The two-epoch custom control produced severely fragmented objects and scored 0.000. Its held-out probabilities and distances matched independent fitting exactly. Use the short fit to test installation and model loading, and separately qualify accuracy before using a custom model for biological measurements.

The two adrenal controls are 1024 × 1024 patches from the original male and female slides in GSE253852. The lung-profile controls use an adrenal H&E patch scaled to 0.38 µm/pixel and the upstream fluorescence fixture. The fluorescence control checks the segmentation stage after an expression image would have been prepared. The three-dimensional controls use an upstream labelled volume and two spatially disjoint training and validation regions. Short control training tests model fitting and reloading. Biological accuracy requires independent evaluation on the intended specimens. [Numerical comparisons](literature/stardist/QUALIFICATION.json) · [Control preparation](../tools/literature/stardist/prepare_controls.py)

Restore an object with `gcloud storage cp 'gs://bucket/path#GENERATION' DESTINATION`, substituting the exact URI and generation from the inventory. Verify its SHA-256 and byte size after transfer. Restore the available `references/` files, then run `prepare_controls.py references controls` in the private environment. The two comparison programs contain the direct upstream calls, crop block sizes, and 3D control settings. [Generation inventory](literature/stardist/REFERENCE-GCS.json) · [Segmentation comparisons](../tools/literature/stardist/compare.py) · [Independent training comparison](../tools/literature/stardist/compare_training.py)
