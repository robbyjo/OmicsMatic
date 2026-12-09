# Original MatchIt nearest-neighbour matching

The `matchit original` command runs the selected R package release on a table of focal and control units. It estimates treatment propensities with logistic regression, performs greedy nearest-neighbour ATT matching without replacement, and exports the original match matrix, subclasses and matching weights. The default release is 4.7.2, published in May 2025. Versions 4.5.5 and 4.6.0 provide comparisons with releases available when the MosCoverY authors archived their November 2024 matching object. The article and object leave the historical MatchIt version unspecified. [Original package](https://cran.r-project.org/package=MatchIt) · [Release chronology](https://cran.r-project.org/src/contrib/Archive/MatchIt/) · [MosCoverY code](https://github.com/ValeraKus/mLOY_Exomes/blob/9244f6760b0a3200ad45389a65798217a05a49dc/scripts/2_match_autosomal_exons.R)

## Install and run

Use an existing compatible R library or install a release into a new private library. On Linux the installer requires R, a C++ compiler, GNU make, `sha256sum` and network access to CRAN. It checks the release archive's SHA-256 and retrieves required R dependencies missing from the configured libraries. Use a distinct directory for each release.

```sh
Rscript --vanilla tools/literature/matchit/install_original.R "$HOME/R/matchit-4.7.2" 4.7.2
omicsmatic matchit original --data exons.tsv --id id --treatment chrY \
  --covariates GC,length --ratio 100 --discard control --calipers GC=0.01,length=5 \
  --library "$HOME/R/matchit-4.7.2" --release 4.7.2 --out matched-exons
```

Supply a tab-delimited table with unique IDs, treatment coded as 0 or 1, and complete finite numeric covariates. For P216, focal units are Y exons. The authors rounded exon GC fractions to two decimal places before matching. The study call uses standardized covariate calipers. Both widths are multipliers of their respective covariates’ standard deviations. With `--std-caliper false`, widths are in input units. The `--order` option supports `largest` (default), `smallest` and `data`. The `--discard control` option removes controls outside the observed focal propensity range. The fitted model uses the full input. [Matching options](https://kosukeimai.github.io/MatchIt/reference/matchit.html)

**Check the 4.6.0 subclass warning before using matching weights.** For the 46,169 study exons, version 4.6.0 reproduces all 18,114 archived pair selections and rounds. Yet 17,831 selected controls have an exported subclass different from their matched Y exon. Its 18,113 materially inconsistent unit weights differ from those implied by the match matrix by up to 97.46. The adapter checks these relationships on every run and retains the original values. If it reports a conflict, inspect `pairs.tsv`, rerun with a corrected release such as 4.7.2 in a fresh directory, and check `runtime.tsv` before weighted analysis. MatchIt 4.7.0's release notes document the subclass correction. [Upstream issue](https://github.com/kosukeimai/MatchIt/issues/207) · [Changelog](https://kosukeimai.github.io/MatchIt/news/index.html#matchit-470) · [Study comparison](PAPERS.md)

`units.tsv` includes all IDs, treatment, probability, discard flag, subclass and weight. `pairs.tsv` identifies each focal ID, control ID, round and focal subclass. Unmatched units can have zero weight even when they passed common-support restriction. `runtime.tsv` reports the software versions, matching counts and pair/subclass and matrix/weight conflicts. `WARNINGS.md` preserves upstream warnings. SKIP3 identifies a missing table, executable, library or selected release. Restore the reported prerequisite and rerun in a fresh directory. FAIL2 identifies invalid input, an upstream error or timeout.

## Direct R comparison

The reference contains the 614 observations in the MatchIt LaLonde example (185 focal and 429 controls). The comparison uses age, education and two baseline earnings measurements. Three configurations exercise all three ordering choices, different calipers, common-support policies, and 1:1 or 2:1 ratios. A separate R script calls `MatchIt::matchit()` with a literal formula. It compares all propensities and weights, every matched and unmatched matrix slot, discarded flags and subclasses. P216 provides the separate study-data check. [Reference dataset](https://kosukeimai.github.io/MatchIt/reference/lalonde.html) · [Reference recovery](ORIGINAL-REFERENCES.json) · [Version-specific results](ORIGINAL-COMPARISON.json)

From the repository root, restore the pinned reference, verify its SHA-256 and run both procedures. For another release, change the library and release number.

```sh
python3 tools/literature/matchit/qualify_original.py --jar "$OMICS_JAR" \
  --release 4.7.2 --library "$HOME/R/matchit-4.7.2" \
  --references docs/literature/matchit/ORIGINAL-REFERENCES.json --out validation-4.7.2
```
