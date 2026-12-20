# Finding software releases in the December 20 catalog

The release review adds version information to **149 existing observations** across 88 papers and 91 tool labels. There are 143 distinct paper–tool pairs among those observations. Several rows can describe separate analyses with the same package. The review leaves all 250 paper identifiers, 4,283 use descriptions, tool statuses and licensing decisions intact.

## Search for a release

```sh
java -jar omicsmatic-0.4.1.jar omics-catalog search --paper P086 --id limma --release 3.50.3 --out limma-reference
java -jar omicsmatic-0.4.1.jar omics-catalog search --paper P144 --id maxquant --release 1.6.14.0 --out maxquant-tmt
java -jar omicsmatic-0.4.1.jar omics-catalog search --paper R037 --id review-impute5 --release 1.1.5 --out impute-code
```

Use a new output directory for each search. Read the full fields in `observations.tsv`, including the scope in parentheses. Consult `tools.tsv` and any `WARNINGS.md` before starting an analysis. A successful search can return no observations or identify a tool whose execution must be skipped. Exit 2 indicates invalid options, data or output paths. Correct the named error and retry in a new directory.

| Search | Meaning |
| --- | --- |
| `--release 3.50.3` | Finds one complete release token, including in a list, in either version field. |
| `--edition "3.58.1 (differential CpGs), 3.50.3 (deconvolution)"` | Matches the entire version field, including scope. |
| `--snapshot 20261215` | Selects the unmodified previous edition. Omit this option to use the December 20 review. |

Use one version filter at a time. The release filter ignores case and parenthetical notes. It recognizes lists separated by commas, semicolons or the word "and". A token starts with a digit, optionally preceded by a literal v or v. prefix. Internal dots, underscores, plus signs and hyphens are significant. For example, `2.00` does not match `2.00a6LM`. Keep any v prefix and leading zeroes. For free-form version descriptions use the literal field with `--edition` or investigate the text with `--search`.

## Interpreting a match

- [P014](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851940/) reports MaxQuant 2.5.1.0 and [P144](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597822/) reports 1.6.14.0. **Skip licensed MaxQuant searches.** Their bundled Andromeda and MaxDIA modules have no independent release assignment from these statements.
- [P086](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807868/) uses different limma releases for the differential CpG analysis and deconvolution reference. Either token returns the one reviewed observation with both scopes.
- A software list identifies the versions a study reports. Exact assignment of a version to a particular invocation may remain unresolved. [P147](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597826/) lists two PLINK releases. [P082](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631769/) prints AUCell 1.2.2.0. Preserve that spelling when locating the report. Check a runnable distribution separately.
- [P216](https://github.com/ValeraKus/mLOY_Exomes/blob/9244f6760b0a3200ad45389a65798217a05a49dc/README.md#L6) declares a mosdepth dependency and [R037](https://github.com/TPMI-Taiwan/tpmi/blob/4095899922ba9a49e1bf6727b55b6558a6ebac51/2.2-Imputation/Imputation.sh#L9) names the IMPUTE5 binary in a script. [R041](https://pmc-oa-opendata.s3.amazonaws.com/PMC13083251.1/41586_2025_10087_MOESM2_ESM.pdf#page=1) supplies PEACOK in a reporting form. These are additional citations. Their primary fields remain blank.
- The [P107 additive model](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649558/) identifies metafor 4.6.0. Its released code and its article each have an observation. The 4.6-0 spelling in the interpretation of the code describes the comparison runtime. Searching for the published edition retrieves two observations and one pair. The sensitivity analysis has no new version assignment.

**Coverage limits.** Version evidence does not establish an installed executable or reproduce a study. Inspect the original method when the version belongs to another stage, is absent or differs across documents. For example, a heading for a distinct assay, a DOI prefix, a score cutoff and a parent program's release do not establish the version used by the queried operation. P164's conflicting BCFtools attribution and P192's bulk RNA-seq STAR entry remain unresolved.

## Rebuilding and auditing

The [reviewed declarations](release-review.tsv) contain 157 source anchors. Eight observations have two scoped releases each. Of the 149 affected observations, 145 gained primary version fields and four gained secondary citations. The [use table](tool-uses.tsv) now has 2,008 nonempty primary fields, including descriptive or uncertain entries. The [additional evidence table](version-evidence.tsv) contains 157 citations. Of these, 69 supplement a blank primary field, 81 agree and seven differ as written. This gives 2,077 observations with at least one populated field. These counts include literal descriptions that may lack an installable release.

Each observation key combines its one-based row in this edition, paper, tool and SHA-256 of the original eight unquoted tab-separated field values without a trailing newline. The review manifest pins the full declaration table. Article locations count all JATS `p` elements in document order, starting at one. Normalize whitespace and remove bibliographic cross-reference text while preserving following text. Code locations are one-based line numbers in commit-pinned files. The PDF location is the physical page. The reviewer inspected the software section visually. The automated PDF check verifies the file hash only.

Run from the repository root with Python 3.11+ and the current executable. The first command compares generated tables with the checked-in edition. The independent package verifier checks both editions and exercises searches on the bundled and external tables.

```sh
python tools/literature/roll_catalog.py --edition 20261220
python tools/literature/test_catalog_publication.py
python docs/literature/omics-catalog/verify.py --java java --jar build/cli/omicsmatic-0.4.1.jar --out new-check.json
```

For an independent source check, restore each distinct `source_url` from the declaration table to its `source_file` in a separate folder. Ignore any URL fragment when downloading. Require the recorded SHA-256 before using a file. Then run the following command.

```sh
python tools/literature/roll_catalog.py --edition 20261220 --release-sources restored-files
```

This is separate from `--sources`, which verifies the new study and appended use files. When retrieval is unavailable, skip the affected source check and state that limitation. Preserve the prior evidence and investigate a hash or location mismatch before accepting a replacement.
