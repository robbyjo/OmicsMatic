# TrapHisto osteoclast morphometry

[Chai et al., R016, Histology and histomorphometry](https://pmc.ncbi.nlm.nih.gov/articles/PMC13364720/) describe TRAP-stained proximal humeri and a 750 × 750 µm square beginning 250 µm distal to the growth plate. The paper reports osteoclast number and surface per bone surface, OcN/BS and OcS/BS. An extended-data caption separately mentions proximal tibia. The `--r016` preset follows the humerus Methods geometry.

**Review `overlay.png` before interpreting results.** The native Java command uses the supervised procedure described by [van ’t Hof et al., section 3.2 and Fig. 2](https://livrepository.liverpool.ac.uk/3007269/1/histomorph%20paper%20accepted%20version.pdf#page=5). Connected stained objects are candidate osteoclasts. Touching cells, cracks, weak staining and orientation can change counts and apparent surface lengths. The cited [Liverpool program page](https://www.liverpool.ac.uk/ageing-and-chronic-disease/bone-hist/trap-hist/) returned a 404 page during validation. Neither an original TrapHisto executable nor study sections were tested.

## Calibrate and select the field

Use a single opaque RGB section with 8-bit channels and at most 16 million pixels. A lossless PNG is preferable. Supply the physical size of a square pixel in the exported section. Coordinates are zero-based, with y increasing down the image.

```sh
java -jar omicsmatic.jar trap-histo measure --image section.png \
  --um-per-pixel 1.25 --r016 100,50 --out first
```

Use exactly one region option.

- `--r016 LEFT,PLATE_Y` requires an aligned section with distal pointing down. Manually choose the left edge and the y coordinate of the proximal growth plate. The side and offset round separately to the nearest pixel, with half pixels rounded upward. In the example the square starts at (100,250) and spans 600 × 600 pixels. A field extending outside the image is rejected.
- `--roi X,Y,WIDTH,HEIGHT` selects a rectangle with the specified top-left pixel and dimensions.
- `--roi-mask region.png` selects white pixels in a full-frame black and white mask. Include only tissue in this region when using the tissue-normalized measures.

## Segment and review

The default colors assume blue bone and red or magenta TRAP staining. They are starting values chosen for this implementation. The published procedure relies on interactive adjustment.

| Option | Default | Meaning |
| --- | --- | --- |
| `--bone` | `180,260,20,100,10,100` | Inclusive hue range in degrees, then saturation and brightness ranges in percent |
| `--trap` | `325,25,35,100,10,100` | Same format. Descending hue wraps through red |
| `--bone-seed` | Lower bone saturation | Keep eligible bone components containing at least one pixel at or above this saturation percentage |
| `--close-bone` | 0 | Square closing radius in pixels for cracks |
| `--fill-holes` | 0 | At 1 fill nonbone regions disconnected from any field boundary by four-neighbor paths |
| `--erode-bone` | 0 | Erode by this radius and reconstruct original eight-connected components retaining a seed |
| `--gap-px` | 0 | Maximum intervening pixel layers for contact |
| `--merge` | 0 | Closing radius for proximal fragments before the area filter |
| `--min-pixels` | 1 | Minimum retained candidate area in pixels, inclusive |

Radii are integers from 0 to 64. Morphology repeats a square 3 × 3 neighborhood. Pixels outside the region are background. Closing preserves original foreground at the boundary. Initial masks must be disjoint. Bone cleanup takes precedence over newly covered TRAP pixels and reports the number removed.

Inspect `roi.png`, `bone.png`, `osteoclasts.png` and `overlay.png` together. The overlay dims the exterior, shows candidates in red, uncovered bone boundaries in cyan and covered boundaries in magenta. A boundary pixel is magenta if at least one of its faces is covered. Edit copies of both full-frame masks to separate touching objects, fix contours or add missing signal. Use opaque white for included pixels and opaque black for background without antialiasing. Replay with a fresh output directory.

```sh
java -jar omicsmatic.jar trap-histo measure --image section.png \
  --um-per-pixel 1.25 --roi-mask first/roi.png \
  --bone-mask reviewed-bone.png --trap-mask reviewed-trap.png --out reviewed
```

Mask input replaces HSB segmentation. Leave morphology off when scoring processed masks. Retain the intended gap and area settings. The saved osteoclast mask contains only retained candidates.

## Interpret measurements

`measurements.tsv` records the calibrated field, bone and candidate measurements. The surface estimator counts horizontal and vertical interfaces between bone and marrow inside the field. Edges against the exterior are excluded. Each interface contributes one calibrated pixel length. Grid lengths can overestimate oblique contours. Keep orientation and resolution consistent.

At zero gap each retained candidate must touch a bone face. Positive gap values expand the set of marrow pixels adjoining bone by the given number of square neighborhood steps within the region. Eight-connected TRAP fragments intersecting this set are retained in full. After merging and size filtering, each face is covered when the adjacent marrow pixel is within the same gap of any retained candidate. The geometric gap may bridge thin structures. Overlapping coverage counts once.

- `BS_mm` and `OcS_mm` are total and covered interface lengths. `OcN_per_BS_mm` gives candidate count per millimeter of surface. `OcS_per_BS_pct` gives 100 times covered length divided by total length.
- `bone_pct`, `OcN_per_bone_mm2` and `OcN_per_tissue_mm2` use 2-D areas. No 3-D volume is inferred.
- `objects.tsv` records pixel area, area in µm² and mean full-image pixel indices for each object. The manifest records calibration, settings and input hashes.

**Diagnostics.** Zero qualifying cells with a measurable bone surface yields zero events and a warning. Inspect the TRAP mask, proximity and area settings. Exit 3 (`SKIP3`) requires restoring missing inputs. Exit 2 (`FAIL2`) means invalid settings, a malformed image, overlapping masks, a field outside the image or no internal bone surface. Check the reported cause and rerun in a new directory. Failed and skipped analyses publish no partial measurements.

## Independent comparison

Place the [Europe PMC R016 XML](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13364720/fullTextXML) in `r016.xml`, the [2017 methods paper](https://livrepository.liverpool.ac.uk/3007269/1/histomorph%20paper%20accepted%20version.pdf) in `article.pdf` and [ImageJ 1.54p](https://repo.maven.apache.org/maven2/net/imagej/ij/1.54p/ij-1.54p.jar) in `ij-1.54p.jar`. The verifier pins all three SHA-256 digests, checks the reported field in the XML and uses ImageJ only for validation. Use standard Python 3 and a JDK with Java 17 source execution.

```sh
python docs/literature/trap-histo/verify.py --source /path/to/references \
  --java /path/to/jdk/bin/java --jar /path/to/omicsmatic.jar --out new-check.json
```

The synthetic comparison covers five masks (168,000 pixels), including HSB separation by ImageJ `ColorProcessor` and closing by `ByteProcessor`. ImageJ `ParticleAnalyzer` finds four merged objects occupying 162 pixels. A separate geometric check fills the crack and excludes a two-pixel speck. At 5 µm per pixel the 80 × 70 pixel rectangle has a 1.5 mm perimeter. Three objects cover 35 faces with a one-pixel gap allowance, giving 2 candidates/mm and 11.6667% surface coverage. Direct contact gives two objects and 24 faces. The verifier also checks mask replay, missing inputs, invalid thresholds and overlapping masks.
