# Spot Tracker bead trajectories

[R011, Huffman et al.](https://www.nature.com/articles/s41588-025-02372-2) used Spot Tracker in ImageJ to follow fluorescent microbeads on cantilevers. The authors analyzed motion separately in MATLAB. The article omits the plug-in release, tracking settings and code for that force calculation. This adapter uses the classic [EPFL SpotTracker2D](https://bigwww.epfl.ch/sage/soft/spottracker/) single-particle tracker on source intensities. It reports planar motion. It cannot infer force, stress or the study's velocity estimates from pixel positions alone.

## Requirements and terms

**Research use only for the EPFL plug-in.** Read [EPFL's conditions of use](https://bigwww.epfl.ch/sage/soft/spottracker/) before downloading. Keep the plug-in private. Do not transfer or redistribute it without consent. Cite [D. Sage, F. R. Neumann, F. Hediger, S. M. Gasser and M. Unser, IEEE Transactions on Image Processing 14, 1372–1383 (2005)](https://doi.org/10.1109/TIP.2005.852787) when presenting or publishing results based on this software.

For tracking, launch OmicsMatic with a full JDK 17 or newer. The adapter starts an isolated headless Java process with the original libraries. No ImageJ desktop is required. Supply the following private files if permitted.

| File | SHA-256 |
| --- | --- |
| [SpotTracker2D_.jar](https://bigwww.epfl.ch/sage/soft/spottracker/SpotTracker2D_.jar) | `1180032df012937647d0162140fd4cde9548db1ec3a8aca658e79edc1a078ccf` |
| [ij-1.54p.jar](https://repo.maven.apache.org/maven2/net/imagej/ij/1.54p/ij-1.54p.jar) | `2e1a09961dfb41cee66ddc821b2577a41a072566ce45a49bae69267099741e20` |

## Track one marker

Use a 2D time series in a single TIFF, one page per time point, unsigned 8-bit or 16-bit grayscale intensities, square pixels and a bright bead. Verify the orientation and time order. Separate channels and optical sections in advance. Use a cropped field around each marker when several could be selected. Tracking uses the original `Tracker.run` API with the handler's source volume. Filtering, alignment, nucleus tracking and manual editing are outside this profile.

```sh
java -jar omicsmatic.jar spot-tracker track --input movie.tif \
  --plugin /private/SpotTracker2D_.jar --imagej /private/ij-1.54p.jar \
  --seed 4,17,15 --delta 4 --cost 1,0.05,0.1,0 --refine yes \
  --reference-frame 4 --pixel-um 0.25 --out bead
```

These parameters are for a synthetic example. Choose them from the images and independently measured calibration.

* `--seed FRAME,X,Y` anchors the trajectory at integer pixel indices. Frames start at 1. Pixel indices start at 0 in the upper-left corner, with positive y down. `--seed auto` uses the plug-in's automatic source point. A bright stationary neighbor can attract this selection. Check `seed.tsv`.
* `--delta` is the positive integer search range in pixels. `--cost` passes four coefficients to the tracker in order of intensity, temporal variation, movement constraint and center constraint. Use a positive first coefficient and nonnegative remaining coefficients.
* `--refine yes` enables subpixel refinement. `--refine no` keeps the plug-in's integer results. The synthetic centered peak returned index + 0.5 on both axes with refinement. Compare positions only after checking the convention.
* `--reference-frame` sets the baseline for displacement independently of the seed. It defaults to 1. `--pixel-um` converts displacements to micrometers using a positive scale. Omit it for pixel units. `--timeout` limits the tracker process in seconds, with a default of 300.

Inspect `track.tsv` against the movie. It contains one `frame`, `x` and `y` per row. `displacement.tsv` keeps the coordinates in pixels and adds signed `dx` and `dy` relative to the baseline, Euclidean `distance` from that position and `step` from the preceding frame. The first step is `NA`. The `units` column applies to displacement and step fields.

## Recalculate displacement in Java

Use this command on an existing trajectory with consecutive frames starting at 1. It needs only the tab-separated coordinates and the normal OmicsMatic runtime.

```sh
java -jar omicsmatic.jar spot-tracker displacement --input bead/track.tsv \
  --reference-frame 4 --pixel-um 0.25 --out checked
```

**SKIP3** means a file or runtime is missing. Restore the named prerequisite if permitted or skip tracking. **FAIL2** indicates invalid data, unexpected checksums or tracker failure. Inspect the terminal message and `WARNINGS.md`. Check frame order, seed, contrast, calibration and search range. Flat fields require review. Retry in a new directory and use results only after exit 0.

## Check against the original tracker

```sh
python -I -B docs/literature/spot-tracker/verify.py --java /path/to/jdk/bin/java \
  --jar omicsmatic.jar --source /private --out check.json
```

The [verifier](spot-tracker/verify.py) uses Python 3.11 or later and the two JARs named above. It independently runs the original tracker on in-memory synthetic movies before writing the TIFFs for the adapter. Four cases cover a brighter stationary decoy, a moving anchored marker with and without refinement and a noisy oscillating 16-bit marker. It compares all 104 coordinates and 204 displacement values and checks the first-step convention, native recalculation, missing plug-in and invalid seed. The study videos and force calculation were unavailable for this comparison.
