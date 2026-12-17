# P011 companion qualification

The [Nature study](https://doi.org/10.1038/s41586-026-11048-8) supplied [author code, joint calls and figures](https://doi.org/10.5281/zenodo.21725678). The existing [figure adapter](../../../tools/literature/destruct/run_study_figures.py) runs the released figure script in its specified Python environment. This qualification covers two calls in that script. It adds no second implementation, new paper or independent full-package benchmark.

| Component | Released script | Evidence and limits |
| --- | --- | --- |
| PyRanges 0.0.129 | Lines 36, 79–85, 94, 100–117, 208–216, 568 and 571 | The authors convert intervals to PyRanges, intersect same-chromosome predictions with hg19 TA repeats and sum overlapping bases per prediction. Their separate fragile-region loop on lines 276–295 uses different intervals. The completed author replay exercised the TA intersection. No saved per-prediction PyRanges output is available for equality testing. |
| statannotations 0.7.2 | Lines 40, 354–358, 482–486, 522–526 and 544–548 | The four annotation blocks configure Mann–Whitney tests for deletion overlap and variant lengths. The three deletion-overlap comparisons have independent numerical support in [the recorded statistics](STUDY-STATISTICS.json). Their labels in the deposited and replayed SVG are `ns`, `****` and `***`. The other panels have count checks only. |

**Interpretation warning.** The original code uses two-sided tests. The Figure 5 caption describes one-sided tests. Preserve the code's two-sided interpretation when using the recorded probabilities. The adapter starts at deposited joint calls. It skips the original four-BAM DeStruct run.

## Evidence and repeatable checks

[Adapter validation](FIGURE-ADAPTER-VALIDATION.json) and [author replay](STUDY-AUTHOR-REPLAY.json) record successful runs in Python 3.9.19. The current verifier reuses those runs. It checks exact SHA-256 matches for the adapter, replay verifier and counts reader, then checks five author input files and ten versioned [source spans](COMPANION-TOOLS.json) across the two components. It checks all seven deposited product hashes and remeasures six SVGs against both records. The duplication PDF has file identity checks only. Independently rendered figures need not have identical bytes.

An additional standard-library calculation integrates repeat depth over each canonical same-chromosome interval, preserving multiplicity across BED rows. The deposit has 192,013 canonical predictions, including 139,560 same-chromosome predictions. Among those, 6,420 have positive overlap, summing to 377,653,325 bases with multiplicity across predictions and repeats. These values are an independent reference. The historical PyRanges row results remain unverified.

Restore the original `mmej-ecdna.tar.gz` using [the pinned reference](STUDY-REFERENCES.json). Run from the repository root with Python 3.9 or later.

```sh
python -B docs/literature/destruct/verify_rolling.py --archive /path/to/mmej-ecdna.tar.gz \
  --work NEW --receipt NEW.json
```

This audit runs without a new author environment. Fresh adapter probes require **SKIP3** for a missing archive and **FAIL2** for corrupt bytes, each with an actionable `WARNINGS.md` and no scientific output. Restore the exact archive and choose a fresh output directory before retrying. For a fresh full replay, follow the [existing study guide](PAPERS.md) and install the exact recorded package versions. Missing prerequisites cause the adapter to skip analysis.
