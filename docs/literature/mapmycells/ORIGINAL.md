# Allen whole-mouse-brain mapping control

The original Allen Institute mapper and the OmicsMatic adapter were compared on the complete official 10,000-cell example against the CCN20230722 whole-mouse-brain reference. See [the scientific comparison](ORIGINAL-COMPARISON.json), [runtime inventory](RUNTIME.json), [edge-case results](ORIGINAL-LIMITS.json) and [reference restoration record](REFERENCES.json).

## Inputs and options

The original release was cell_type_mapper 1.5.5, commit d79f2a5a0780170be392da3ba0e7d0eb86a36238. The private runtime contains 36 pinned Python packages. A second independently installed environment reproduced the complete inventory and matched the original source files. The Allen Institute Software License permits redistribution subject to its terms and requires written permission for commercial use and commercial redistribution. [Original source and licence](https://github.com/AllenInstitute/cell_type_mapper/tree/d79f2a5a0780170be392da3ba0e7d0eb86a36238)

The public query has 550 gene symbols and 10,000 cells. Its stored nonzero matrix values are fractional and agree with per-cell log2-transformed count spacings. We used the supplied values directly with the mapper's log2CPM option. The H5AD does not document their absolute normalization scale. The query's previous cluster-name strings match a name in the selected reference for only 108 cells. These names do not establish a truth-label benchmark for this release. [Official example H5AD](https://allen-brain-map-cms-802451596237-us-west-2.s3.amazonaws.com/MapMyCells/wholemousebrain_ccn20230722_example_10kcells_550genes.h5ad)

The 20240831 WMB-10X bundle contains 32,285 reference gene IDs and a hierarchy of 34 classes, 338 subclasses, 1,201 supertypes and 5,322 clusters. The control enabled mouse gene-symbol conversion and used four processors, seed 11235813, 100 bootstrap draws, factor 0.5, five runners-up, minimum ten markers and chunk size 10,000. The Allen reference workflow omits the supertype stage during direct matching. The returned cluster supplies an inferred supertype. Class, subclass and cluster have direct assignment records. [Allen reference and tutorials](https://github.com/AllenInstitute/cell_type_mapper/tree/d79f2a5a0780170be392da3ba0e7d0eb86a36238/examples)

## Reproduce

Restore the three immutable GCS generations from `REFERENCES.json` to a new directory. Its `files` entries include the upstream URLs, exact hash, size, object generation and GCS verification. Supply the pinned Allen release archive locally or allow the setup script to fetch it.

```sh
python3 tools/literature/mapmycells/setup_original.py \
  --expected docs/literature/mapmycells/RUNTIME.json --prefix "$PWD/private-allen" \
  --allow-download --allow-install --out installed.json
PYTHON="$PWD/private-allen/env/bin/python"
python3 tools/literature/mapmycells/original_run.py --python "$PYTHON" --refs refs --out direct
python3 tools/literature/mapmycells/original_run.py --python "$PYTHON" --refs refs --jar "$JAR" --out packaged
"$PYTHON" tools/literature/mapmycells/original_compare.py \
  --direct direct --packaged packaged --refs refs --jar "$JAR" --out compare
"$PYTHON" tools/literature/mapmycells/original_limits.py \
  --python "$PYTHON" --config direct/config.json --refs refs --jar "$JAR" --out limits
```

## Observed results

The direct invocation used `python -m cell_type_mapper.cli.from_specified_markers --input_json config.json`. Both routes mapped the same 10,000 cells. Every cell's four assignments, direct/inferred flags, counts of alternatives, confidence fields and ordered runner-up scores agreed. The original CSV files were byte-identical. Independent checks of 40,000 native assignment rows, 47,278 alternative records and 2,736 node summaries found the same values. The Allen mapper reported 52 unmapped query gene identifiers. Analyses with other references, sample preparation or normalization may produce different biological assignments.

An independent 24-cell control used an alternate gene-name column and a single bootstrap iteration. The original confidence column for this mode was the correlation coefficient. With no compatible marker identifiers the original mapper exited 1 and produced zero cell assignments. OmicsMatic returned FAIL2. Check the feature identifiers, selected marker file, taxonomy and runtime log before retrying in a fresh output directory.
