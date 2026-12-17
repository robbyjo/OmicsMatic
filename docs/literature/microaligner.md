# MicroAligner registration of prepared TIFF cycles

[R021, To and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/) reports registering cycles based on the DAPI signal with MicroAligner 1.0.0 and default parameters. The [study repository at the inspected revision](https://github.com/Teichlab/skeletal_dev_atlas/tree/b1d827db1cbafc193843b28b0b5e378f439bf1ef) contains no registration configuration. The adapter runs the [upstream software](https://github.com/VasylVaskivskyi/microaligner) on user-supplied, already projected 2-D grayscale channels. Validation uses synthetic geometry only.

## Before running

**SKIP3** means a file, the interpreter or a required runtime is unavailable or incompatible. Check stderr, `analysis-status.json` and `WARNINGS.md`. Restore the indicated input or install the [pinned requirements](microaligner/requirements.txt) in a trusted environment if allowed. Otherwise skip registration. The command does not install software.

**FAIL2** means invalid data, a computation failure, timeout or unsuccessful output check. Verify channel numbering, file order, axes, orientation, dimensions, image contrast, memory and available disk. Retry with a new output folder. Neither failure publishes partial registration products.

The tested runtime is Windows x86-64 with Python 3.11.8. Use a dedicated environment so that other packages providing `cv2` do not shadow the OpenCV contrib build.

```powershell
py -3.11 -m venv .microaligner
.microaligner\Scripts\python.exe -m pip install -r docs/literature/microaligner/requirements.txt
.microaligner\Scripts\python.exe -m pip check
```

## Input and command

Make a tab-separated file `cycles.tsv` with columns `cycle` and `file`. List distinct files in consecutive order starting with 1, the fixed cycle. Relative paths resolve against the table directory.

```tsv
cycle	file
1	fixed.tif
2	shifted.tif
3	third.tif
```

Each file must contain a single series of uncompressed, top-left oriented MINISBLACK grayscale pages. Use YX for one channel or CYX with one page per channel. All cycles must have the same shape, channel order and unsigned 8-bit or 16-bit type. Both spatial dimensions must be at least 200 pixels for the feature pyramid. Select a nonconstant shared channel with a one-based index. A YX image has only channel 1.

```powershell
java -jar omicsmatic.jar microaligner register --cycles cycles.tsv --reference-channel 2 --mode both --python .microaligner\Scripts\python.exe --out registered
```

The default timeout is 3,600 seconds. Adjust it with `--timeout SECONDS`. Processing loads full cycle arrays in memory. Budget disk space for all transformed images and, in both-stage mode, a dense two-component field for every moving cycle.

## What is computed

1. The adapter rescales the selected channel to unsigned 8-bit for estimation. MicroAligner's `FeatureRegistrator` estimates a transform from each moving cycle to the first. `transform_img_with_tmat` applies it to every original channel at its original pixel type. Choose `--mode feature` to stop here.
2. The default `--mode both` then uses `OptFlowRegistrator` to estimate residual displacement against the preceding aligned guide. `Warper` applies the field to every feature-aligned channel. This makes cycle order important. The first cycle's pixels remain unchanged.

The adapter uses `config_with_all_info.yaml` in the [1.0.0 release wheel](https://files.pythonhosted.org/packages/8b/5e/03b6361c0af04bf586133bcb47b2b2cf0a628b4a5567e0789ca68b14b507/microaligner-1.0.0-py3-none-any.whl). Both stages request three pyramid levels, three iterations and 1,000-pixel tiles. The feature stage uses difference-of-Gaussians filtering and omits full resolution. Optical flow includes full resolution, omits that filter and uses 100-pixel overlap. The optical-flow class constructor alone requests four levels without full resolution. The chosen example settings, synchronous Dask execution, one OpenCV thread and OpenCV seed zero are explicit adapter choices. The exact study configuration is unconfirmed.

## Output checks

Review **alignment.tsv**, **runtime.log** and **WARNINGS.md** before using the result. Inspect overlays, especially if an identity feature transform remains or normalized mutual information does not improve. A higher similarity score alone cannot establish correct alignment.

- `aligned-N.tif` preserves channel order and pixel type. The adapter writes axes but omits original descriptive metadata and calibration.
- `alignment.tsv` gives dimensions, row-major 2 × 3 feature coefficients, before/after normalized mutual information against the fixed guide, maximum residual displacement in pixels and output hashes. The affine matrix alone cannot reproduce the second stage.
- `flow-N.npy` stores the upstream height × width × 2 residual field for each moving cycle in both-stage mode. Use `numpy.load(path, allow_pickle=False)` and MicroAligner's `Warper` convention.
- `versions.tsv` records runtime versions and the combined digest of the 22 Python sources. The adapter verifies image and flow readback and checks output hashes before publication.

## Source comparison

The [verifier](microaligner/verify.py) needs the original [1.0.0 wheel](https://files.pythonhosted.org/packages/8b/5e/03b6361c0af04bf586133bcb47b2b2cf0a628b4a5567e0789ca68b14b507/microaligner-1.0.0-py3-none-any.whl) in the `--source` folder. Save it as `microaligner-1.0.0-py3-none-any.whl`. The expected SHA-256 is `d86c34711f6bd9edaae2a29c0526d3ba06f0eb758ed5b58b740aaa0975b1c24a`. The verifier checks the installed Python files against that wheel.

```powershell
.microaligner\Scripts\python.exe -I -B docs/literature/microaligner/verify.py --java java --jar omicsmatic.jar --source source-folder --out comparison.json
```

The independent path calls the release's file-based `do_feature_reg`, `transform_and_save_zplanes`, `read_and_max_project_pages` and `warp_and_save_pages` helpers. It compares every coefficient, displacement and pixel against the packaged command on synthetic translated rectangles, circles and lines. Fixtures include three two-channel uint16 cycles with both stages and two single-channel uint8 cycles with feature registration. Both the guide and the second channel must improve after the known displacement. Missing inputs, invalid channel indices, constant guides, incompatible shapes and unexpected orientations are negative controls. These tests establish software agreement on prepared images only.
