# Display contrast for PretextMap 0.1.9

[P164, Assembly curation](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597820/#Par39)
reports producing and viewing a mouse contact map with PretextMap 0.1.9
and PretextView 0.2.5. The native Java command calculates the contrast of
one previously binned, symmetric count matrix. It returns the 8-bit levels
at the input to texture compression. The existing [PretextView command](pretext-view.md)
can render those levels directly.

This operation has no external runtime dependency. It does not load raw data,
generate multiple resolutions, encode a binary `.pretext` file, simulate
compression loss, or perform manual curation. The resulting static image
may differ from an interactive viewer screenshot.

## Run and review

```sh
java -jar omicsmatic-0.4.1.jar pretext-map contrast --input counts.tsv.gz --out display
```

**Check `display/analysis-status.json` and `display/WARNINGS.md` first.**
Only render a completed result. Use a fresh output directory for each run.

```sh
java -jar omicsmatic-0.4.1.jar pretext-view render --input display/levels.tsv --out image
```

Open `image/view.svg` for a labeled plot or `image/matrix.png` for the pixels.
The display levels describe contrast within the supplied matrix. Separate
runs fit their own scales. A brightness difference between two runs cannot
be interpreted as an absolute change in counts.

* **SKIP3** means input was unavailable. Restore the file and check access.
* **FAIL2** means an invalid option, table or output path. Check the diagnostic,
  correct the issue and use a new output path. Existing results are preserved.
* **NO_RESULT** exits with code 0 and omits `levels.tsv`. Check the normalized
  off-diagonal pairs. At least 43 positive unordered pairs are required for
  a nonzero histogram cutoff. Constant ranges and undefined unsigned
  conversions also yield no result. Never replace missing counts with zeros
  to obtain a plot.
* **WARNING** may signal an empty row, the normalization pass limit, or a
  diagonal value above 255. The upstream byte conversion can turn a bright
  diagonal dark. Review the original counts before interpreting those pixels.

## Input and algorithm

Use a complete UTF-8 tab-delimited matrix, unquoted, optionally gzipped
with a `.gz` suffix. The header starts with `bin` and 1–4,096 unique column
labels. Use 1–24 characters per label, starting with an ASCII letter, digit
or underscore. Later characters may include dots and hyphens. Reserve `NA`
and `bin`. Repeat labels as row IDs in the same order. Each cell contains
one to five decimal digits in the range 0–65,535. Supply both halves of
the symmetric matrix and all diagonal counts. The output keeps the labels,
order and shape.

This Python example creates a small test matrix with no study data.

```python
from pathlib import Path
import gzip

ids = [f"b{i}" for i in range(32)]
with gzip.open("counts.tsv.gz", "xt", encoding="utf-8") as stream:
    print("bin", *ids, sep="\t", file=stream)
    for i, name in enumerate(ids):
        row = [1600 if i == j else 0 if (i+j) % 7 == 0 else
               1 + (43*min(i,j) + 17*max(i,j)) % 200 for j in range(32)]
        print(name, *row, sep="\t", file=stream)
```

The example produces 40 distinct levels and a warning for 32 diagonal
conversions. The first four levels of row `b0` are 0, 93, 82 and 135.

The [source calculation](https://github.com/sanger-tol/PretextMap/blob/58b6007ecfc5efa3e5d04e1b06851f77dbc83a8b/PretextMap.cpp#L1473-L1690)
iteratively rescales both axes using row maxima and truncates the resulting
unsigned pixels at each pass. The target maximum is 32,768. The relative
tolerance is 0.0001, with up to 129 passes. Next each adjacent bit pair
collapses to one bit by logical OR. Positive off-diagonal values define
the first scale and clipped histogram. The final off-diagonal range includes
zeros. Java preserves the original single-precision arithmetic, clipping
search and [byte conversion](https://github.com/sanger-tol/PretextMap/blob/58b6007ecfc5efa3e5d04e1b06851f77dbc83a8b/PretextMap.cpp#L1798-L1800).
The manifest records the input digest, normalization and display diagnostics.

## Verify against the release

Use [verify.py](pretext-map/verify.py) with Python 3.10+ and GNU C++ on
Linux for the reference step. Put the unmodified
[PretextMap.cpp](https://raw.githubusercontent.com/sanger-tol/PretextMap/58b6007ecfc5efa3e5d04e1b06851f77dbc83a8b/PretextMap.cpp)
and [Header.h](https://raw.githubusercontent.com/sanger-tol/PretextMap/58b6007ecfc5efa3e5d04e1b06851f77dbc83a8b/Header.h)
in `source/`. The verifier checks both SHA-256 digests, extracts the
original function and bit helper, and compiles them with a small matrix
driver. Undefined conversion and division checks are enabled. Use the same
script for the package check. The JSON and script can travel between systems.

```sh
python3 docs/literature/pretext-map/verify.py --source source --out reference.json
python3 docs/literature/pretext-map/verify.py --baseline reference.json --jar omicsmatic-0.4.1.jar --out comparison.json
```

All 550,144 output levels on 19 deterministic synthetic matrices matched
the source function. Sizes range from 16 to 512, with dense, sparse,
constant-diagonal, zero-diagonal and wide-range cases. The comparison
covers this numerical step only. No historical study image was reconstructed.
