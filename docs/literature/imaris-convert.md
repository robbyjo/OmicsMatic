# Converting an aligned TIFF stack to Imaris IMS

[R021, To et al., Nature (2024)](https://doi.org/10.1038/s41586-024-08189-z) describes exporting aligned 16-bit TIFF stacks to IMS before manual masking and visualization. The [reporting summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC11578895.1/41586_2024_8189_MOESM2_ESM.pdf) identifies ImarisFileConverter 10.1. This command covers the TIFF-to-IMS step. The [vendor's ImarisConvertBioformats plug-in](https://github.com/imaris/ImarisConvertBioformats/tree/b363fe927914dfdcf1c7fdbf721e50e8cce67cc3) lists [ImarisWriter](https://github.com/imaris/ImarisWriter) as its writing library. OmicsMatic calls that library through the [Apache-2.0 PyImarisWriter 0.7.0 distribution](https://pypi.org/project/PyImarisWriter/0.7.0/).

**Scope.** The validation used synthetic images. ImarisFileConverter 10.1 and the desktop application were not run. No claim is made about the authors' original voxels, alignment, display settings, masks or biological conclusions. [Existing Imaris commands](imaris/README.md) read IMS channels and work with exported spot measurements.

## Setup

Use 64-bit Windows Python with the Visual C++ runtime required by the wheel. The following PowerShell commands prepare an isolated environment. The Python packages are the tested versions. Only the verifier requires h5py.

```powershell
py -3.13 -m venv .ims-env
$python = (Resolve-Path .ims-env/Scripts/python.exe).Path
& $python -m pip install numpy==2.4.4 tifffile==2026.3.3 h5py==3.15.1
& $python -m pip download --no-deps --only-binary=:all: -d wheels PyImarisWriter==0.7.0
$writer = (Resolve-Path wheels/PyImarisWriter-0.7.0-py3-none-any.whl).Path
```

Use the [original Windows wheel](https://files.pythonhosted.org/packages/70/a5/bafa825568ad0fbafdc3dc90898200dbc48a31259c8d1148450834182143/PyImarisWriter-0.7.0-py3-none-any.whl). The converter checks SHA-256 `4ce951176b33007ab441478794e9ce2c2dcc61a0197887fb85b00cdafa6fe191` before extracting into the temporary output directory. The wrapper and native libraries run in a separate Python process and are removed before publication. The command works offline.

## Input and output

```powershell
java -jar omicsmatic.jar imaris convert --input aligned.tif --spacing-um 0.45,0.45,2.5 --channels 2 --order CZ --writer $writer --python $python --out converted
```

Replace the example spacing with the calibrated voxel width, height and depth in micrometres. The axes start at zero and each upper extent equals the voxel count times its spacing. Use a single classic multipage TIFF for one time point, with two or more Z planes per channel. Each page must be the same size and contain one top-left-oriented unsigned 8-bit or 16-bit BlackIsZero grayscale plane. Use lossless uncompressed input for maximum compatibility. Input must decode with both Java ImageIO and tifffile. Each process must have room for at least one full plane, with additional space for decoding or IMS chunks.

For a single channel omit `--channels` and `--order`. With multiple channels specify both. The first letter changes fastest. For example, two channels and three depths use these page sequences, shown as (channel, Z).

| Order | Page sequence |
| --- | --- |
| CZ | (0,0), (1,0), (0,1), (1,1), (0,2), (1,2) |
| ZC | (0,0), (0,1), (0,2), (1,0), (1,1), (1,2) |

**Check the supplied order and calibration before analysis.** They cannot be inferred or verified against acquisition intent. Split time series and separate images into individual stacks first. OME axes, microscope tags, the original origin, acquisition times and channel colors are not transferred. Preserve the source and acquisition metadata. A successful conversion warns about placeholder channel names, grayscale display and the fixed 1970-01-01 timestamp.

* `volume.ims` holds the upstream HDF5 image. The library handles block padding, histograms and multiresolution sampling.
* `planes.tsv` records zero-based page, channel and Z indexes and a SHA-256 of each row-major plane in little-endian unsigned samples. Java decodes every TIFF page independently, then checks the type, dimensions, physical bounds and every unpadded level-zero plane in the IMS before publication.
* `writer.log`, `manifest.yaml`, `analysis-status.json` and `WARNINGS.md` record the environment, provenance and outcome.

**SKIP3** means a required file or runtime is unavailable. Restore the indicated path or install the dependency in the selected Python environment, including imagecodecs if requested for compressed TIFF. If installation is prohibited, skip this analysis. **FAIL2** means an input, option, wheel checksum, conversion or validation failed. Check the diagnostic and correct the source or configuration. The default writer timeout is 3,600 seconds. Increase `--timeout SECONDS` for long runs. Always choose a new output directory. A failed or skipped conversion publishes no image.

## Reproduce the comparison

```powershell
& $python -I -B -X utf8 docs/literature/imaris-convert/verify.py --source wheels --java (Get-Command java.exe).Source --jar omicsmatic.jar --out comparison.json
```

The verifier creates three deterministic stacks. A separate call to the original writer takes each generated channel as a single 3D block, bypassing TIFF. The command under test writes one decoded TIFF plane per block. h5py reads both IMS volumes and checks the complete logical arrays at every resolution, all upstream histogram arrays and level-zero calibration. It also checks every plane digest against the source array. Binary container equality is unnecessary because creator metadata and physical layout may differ.

| Type | Channels × Z × Y × X | Order | Logical resolution levels |
| --- | --- | --- | --- |
| uint16 | 2 × 7 × 403 × 513 | CZ | 7 × 403 × 513 and 7 × 201 × 256 |
| uint8 | 3 × 5 × 31 × 63 | ZC | 5 × 31 × 63 |
| uint16 | 1 × 3 × 33 × 46 | ZC | 3 × 33 × 46 |

The standalone checks matched all 2,928,195 input voxels, both channels at the additional resolution and all nine histogram arrays. Missing wheel returned 3. Altered wheel and invalid TIFF each returned 2. The verifier writes a new JSON record with JAR and wheel hashes, runtime versions, stack hashes and comparison counts.
