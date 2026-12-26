# Peptide and spectrum-match error estimates from MaxQuant exports

**Use this as a sensitivity check on retained rows.** The licensed search was skipped. For a new search, supply your own licensed MaxQuant installation and original search inputs. This Java calculation uses tab-separated exports. It cannot reconstruct rejected candidates, competition, identification cutoffs, site error rates or [protein group FDR](protein-group-fdr.md).

## Run

Use a new output path and exports from the same search. Omit `--msms` for a peptide-only check. The defaults are `--contaminants include` and `--fdr 0.01`.

```sh
java -Xmx2g -jar omicsmatic-0.4.1.jar protein-groups peptide-fdr --input DATA/peptides.txt --msms DATA/msms.txt --contaminants include --fdr 0.01 --out RESULTS --no-config --no-log
```

* In `peptides.txt`, supply unique `id` values and one row per distinct uppercase unmodified `Sequence`, plus `PEP`, `Reverse` and `Potential contaminant`. Flags are blank or `+`. Probabilities and the cutoff are decimals in [0,1], at most 96 characters with decimal scale between −1000 and 1000.
* With spectra, also supply `MS/MS IDs` separated by semicolons, `MS/MS Count` and `Best MS/MS`. Use blank links and best ID for zero matches. Use canonical nonnegative 32-bit integer IDs.
* In `msms.txt`, supply `id`, `Peptide ID`, `Sequence`, `PEP`, `Reverse`, `Raw file` and `Scan number`. Every listed match must appear exactly once with the same peptide ID, sequence and reverse flag. Matches inherit peptide contaminant status.

**Read WARNINGS.md before interpreting the estimates.** Restore missing inputs and rerun after a skip (exit 3). For invalid data (exit 2), correct the reported field or restore complete paired exports. Use a fresh destination for the retry.

## Read the tables

1. Check `links.tsv` when using spectra. `AGREE` means the supplied peptide posterior error probability (PEP) equals that of the designated best match and the minimum linked PEP. Inspect `REVIEW` rows for discrepancies. `NO_LINKED_PSM` peptides retain their supplied PEP in the peptide analysis. No spectrum is imputed.
2. Inspect `curves.tsv` separately for peptides and peptide-spectrum matches (PSMs). The command pools files, retaining repeated scans with a warning. Verify competition, comparable scoring across files and calibration of PEPs for each unit. A best-match PEP alone does not establish peptide-level calibration.
3. At each distinct PEP in ascending order, include all ties. For cumulative forward and reverse counts T and D, compare mean forward PEP with D/T and (D+1)/T. The decoy ratios assume equal target and decoy search spaces. For each ratio, take the minimum over the current and all larger PEP thresholds, capped at one, to obtain a q-value. Leave estimates blank where T is zero. A level with no forward rows fails. Without decoys, decoy estimates and decisions are blank. The three pass rules use inclusive cutoffs on exact values before rounding to 17 significant digits.
4. `peptides.tsv` and `psms.tsv` retain input order and report decisions only for forward non-contaminants. `summary.tsv` counts original rows and contaminants, then curve counts and reportable totals. With `exclude`, contaminants leave the curves as well. The Java scan multiplicities cover the entire input in both modes. Preserve reported zeros and check source precision.

## Public check for P144

The [study Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597822/#Par46) report 1% at peptide, protein and site levels. In the [PXD057390](https://www.ebi.ac.uk/pride/archive/projects/PXD057390) MaxQuant 1.6.14.0 files, the 0.01 setting named `PSM FDR` in `parameters.txt` corresponds to `peptideFdr` in `mqpar.xml`. Keep the labels distinct.

Use the two matching exports from `MQ_txt.zip` and verify their [SHA-256 values](maxquant-tmt/sources.json). After the Java command, run these optional checks with R, Python 3.11 or newer, NumPy and Pyteomics 4.7.5. Repeat all three commands with `exclude` and a new result directory.

```sh
Rscript --vanilla tools/literature/protein-fdr/peptide_reference.R DATA/peptides.txt DATA/msms.txt RESULTS include 0.01
python tools/literature/protein-fdr/check_peptide_fdr.py --inputs DATA --results RESULTS --contaminants include
```

The R reference checks the tie blocks and counts scans within the curve population. The Python check compares assignments and the [Pyteomics estimates](https://pyteomics.readthedocs.io/en/latest/_modules/pyteomics/auxiliary/target_decoy.html) using forward PEPs and target-decoy formula 1 with corrections 0 and 1. See [validation results](peptide-fdr-validation.json) for settings, source hashes and numerical errors.

Of 99,225 peptides, 99,172 agreed with the best and minimum match PEP. The other 53 had no linked spectrum. All 335,307 matches had distinct raw-file and scan pairs. In both contaminant modes all 97,759 eligible peptides and 328,051 eligible matches passed all three checks at 1%. These results describe already selected rows. They cannot independently validate the original search FDR.
