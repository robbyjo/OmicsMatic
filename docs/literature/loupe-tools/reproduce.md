# Reproduce the classic Visium editor checks

Restore each object in [the reference manifest](REFERENCE-GCS.json) by its exact generation. Verify its size and SHA-256. Place the H&E (`he-*`) and fluorescence (`if-*`) files under a fresh `validation/fixtures` directory. From the P165 spatial tarball copy the capture area's headerless positions CSV, scale-factor JSON and hires PNG to `paper-positions.csv`, `paper-scale.json` and `paper-hires.png` in that directory. The IF parameter file connects the authors’ alignment and Space Ranger sample. [Cortex reference files](https://github.com/LieberInstitute/spatialDLPFC/tree/c9dfac534ad3c6b475716718485776ec3f5c86e8) · [Colorectal slide GSM9066294](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9066294)

Build the project with its supported JDK and Gradle wrapper. Install NumPy for the independent comparisons and Playwright for Node with a Chromium browser. Set `PLAYWRIGHT_MODULE` and `CHROMIUM_BINARY` when these are outside the default search paths.

```sh
./gradlew test --tests org.jlinalg.cli.LoupeToolsCliTest executableJar
python tools/literature/loupe_qualify.py validation build/cli/omicsmatic-0.4.1.jar \
  --test-report build/test-results/test/TEST-org.jlinalg.cli.LoupeToolsCliTest.xml
```

The browser opens all three real images, makes circle, polygon and single-spot edits, exercises undo and zoom, and exports the edits and barcodes. The two cortex slides also exercise fiducial selection. Java applies each exported edit. An independent angular-winding calculation checks every final region assignment. An independent least-squares fit checks all spot and fiducial centers and diameters. Nine saved fiducials from each slide supply an additional reconstruction control. Five invalid input combinations must produce exit 2, an actionable warning and withheld output. [Measured results and source hashes](QUALIFICATION.json)
