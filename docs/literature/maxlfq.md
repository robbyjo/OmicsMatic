# MaxLFQ from peptide measurements

For measured features with missing identities, [align runs and transfer direct identifications](match-between-runs.md) first. Inspect conflicts and the absence of match FDR control. Feed the resulting `measurements.tsv` to `maxlfq quantify`.

Use `maxlfq` for label-free protein abundance profiles when you already have identified peptide species and **linear intensities**. It runs in Java without a MaxQuant installation. For normalized log₂ matrices and the P168 workflow, use the separate [iq implementation](IQ_MAXLFQ_WORKFLOWS.md).

**Licensed MaxQuant execution remains skipped.** This calculation does not identify spectra, control FDR, match features between runs, select allowed modifications, infer groups or assign shared peptides. Check those choices upstream. Keep each output directory new and private.

## Start with a small example

Save these tab-separated columns as `measurements.tsv`. Each feature ID must distinguish peptide sequence, modifications and charge within a protein group. Use a distinct sample for each replicate. Multiple runs under one sample are treated as fractions.

```tsv
protein	feature	run	sample	intensity	msms
P1	f1	r1	A	20	1
P1	f2	r1	A	40	1
P1	f1	r2	B	10	1
P1	f2	r2	B	20	0
```

```sh
java -jar omicsmatic-0.4.1.jar maxlfq quantify --input measurements.tsv --normalization none --out example
```

Expect 60 for A and 30 for B in `profiles.tsv`. This tiny example disables normalization because all features move together. For larger designs with mostly stable features, the default estimates run factors across proteins. Each run must belong to one sample. Supply finite nonnegative values, with zero for absence. Mark direct tandem evidence with 1 and other observations with 0.

## Import two matching MaxQuant exports

```sh
java -jar omicsmatic-0.4.1.jar maxlfq evidence --input evidence.txt --peptides peptides.txt --out results
```

Both tab-separated files require `id`, `Protein group IDs`, `Reverse` and `Potential contaminant`. Exclusion flags use + or a blank. The peptide table also needs `Unique (Groups)` (yes or no). Evidence rows require `Peptide ID`, `Modified sequence`, `Charge`, `Raw file`, `Experiment`, `MS/MS Count` and `Intensity`. The importer checks the peptide ID against the peptide table and requires matching group IDs. It drops reverse hits, contaminants and nonunique assignments. A feature is a modified sequence and charge within a group. Raw file identifies the run, experiment identifies the sample, blank or zero intensity means absent, and a positive MS/MS count indicates direct evidence.

| Setting | Interpretation |
| --- | --- |
| `--duplicates reject` or `sum` | Repeated positive signals for the same group, feature and run fail in quantify by default. Evidence mode sums them and retains any direct evidence by default. Check the count before accepting sums. |
| `--normalization delayed` or `none` | Estimate run factors before summing fractions, or use one for every factor. |
| `--min-ratios 2` | Minimum number of shared species per sample pair. Reducing it to one changes coverage substantially. |
| `--msms optional` or `required` | Required mode counts a shared species only with direct evidence on at least one side of the pair. |
| `--stabilize no` or `yes` | Optionally move poorly overlapping ratios toward the ratio of summed adjusted intensities. |

## Read the results and warnings

**Read `WARNINGS.md` and `analysis-status.json` first.** SKIP3 means an input is unavailable. Restore the permitted files and rerun. For FAIL2 check IDs, headers, intensities, design, fit diagnostics and the output path. For NO_RESULT check overlap and ratio support. A zero with component 0 means no supported estimate. Never use it as evidence of protein absence. Compare samples only within the same positive component for that protein.

* `normalization.tsv` lists each run's sample and factor. Check the objective and ratio count in the status file for delayed fits.
* `edges.tsv` records the left and right samples, overlap, median log₂ ratio, stabilization weight and final ratio on the log₂ scale.
* `profiles.tsv` reports each group's sample, component, raw sum and fitted LFQ intensity.
* `proteins.tsv` reports feature, edge, component and isolated sample counts and the root mean square log₂ residual.

## Calculation and limits

The implementation follows [Cox et al. (2014), equations 1–3 and 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC4159666/). Delayed normalization minimizes the sum of squared natural log ratios over observed species and sample pairs. Each intensity in that ratio is the sum over fractions after multiplying by positive run factors. The factors have geometric mean one. One run per sample gives a linear system in log space. Multiple fractions use a local damped least-squares fit in log space. An unidentifiable fit or failed convergence stops the analysis. The method uses dense arrays and all sample pairs. It does not implement FastLFQ.

For each supported pair take the median log₂ left/right ratio, averaging the two central logs for even counts. For stabilization let x be the greater of the two observed species counts divided by the eligible overlap. The weight on the log₂ ratio of sums is (x − 2.5) / 2.5 clipped to [0, 1]. Fit log₂ sample differences with equal edge weights within each connected component. Scale its positive estimates to preserve the sum of raw intensities in those supported samples. Duplicate handling, factor scale, even medians and separate component scaling are explicit implementation choices. Missing signals are never imputed.

## Public comparison

Use the [PXD002370](https://www.ebi.ac.uk/pride/archive/projects/PXD002370) [Ratio2 archive](https://ftp.pride.ebi.ac.uk/pride/data/archive/2015/11/PXD002370/Ratio2_txt.zip) with the [verification script](maxlfq/verify.py) and [independent checks](maxlfq/benchmark.py). Use Python 3.11 or later and a Java runtime for the JAR. The verifier checks SHA-256, runs five settings plus fraction and error controls, and writes aggregate results. To use extracted files, replace the archive option with `--tables path/to/txt` containing evidence, peptides, proteinGroups, summary and parameters in their original .txt files.

```sh
python -B docs/literature/maxlfq/verify.py --jar omicsmatic-0.4.1.jar --archive Ratio2_txt.zip --out comparison.json
```

The released MaxQuant 1.5.1.2 tables report unique peptides, matching between runs and a minimum ratio count of two. They do not resolve every internal LFQ choice. The default run used 82,458 positive observations from 94,317 evidence rows. Summing 5,097 additional observations yielded 15,275 species across 2,360 groups. The normalization objective fell from 15,981.49 to 14,862.63 across 174,392 ratios. The independent checks covered 23,157 edges and 14,160 sample estimates including 4,161 unsupported zeros. Six groups split into multiple components.

**The released values differ.** After excluding reverse, contaminant and site-only reference rows, 2,357 groups remained. Both outputs were positive for 9,344 cells and zero for 3,646. Java alone was positive for 655 and the released table alone for 497. Only the shared positives enter the correlation and median absolute log₂ error.

| Change from defaults | Shared positives | Java only | Release only | Pearson r on log₂ values | Median absolute log₂ error |
| --- | ---: | ---: | ---: | ---: | ---: |
| None | 9,344 | 655 | 497 | 0.99928 | 0.05844 |
| Require direct evidence | 9,318 | 566 | 523 | 0.99937 | 0.05839 |
| Stabilize | 9,344 | 655 | 497 | 0.99928 | 0.05844 |
| Disable normalization | 9,344 | 655 | 497 | 0.99875 | 0.08200 |
| Allow one ratio | 9,797 | 3,162 | 44 | 0.99817 | 0.06033 |

For the default comparison, require all six values positive in both profiles and a single Java component. Subtract the mean log₂ intensity of three E measurements from that of three D measurements. The median contrast among 33 UPS groups was 0.9694 in Java and 0.9772 in the release (10 versus 5 fmol, expected 1). Among 1,294 background groups the medians were −0.0154 and −0.0139 (expected 0). This checks an independent public benchmark. It does not establish exact MaxQuant equivalence or reproduce a catalog paper.

## Catalog interpretation

The four MaxQuant entries P014, P032, P144 and P230 do not establish this specific calculation. Keep the licensed searches pending. P168 explicitly uses iq. The historical SAINTq row for P029 says “maxLFQ”, while the [article text](https://pmc.ncbi.nlm.nih.gov/articles/PMC7618714/) spells it “maxLGQ”. Treat the intended algorithm there as uncertain. The frozen catalog retains its original wording for traceability.
