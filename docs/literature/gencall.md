# GenCall from normalized array intensities

[P186, FinnGen genotyping and quality control](https://pmc.ncbi.nlm.nih.gov/articles/PMC11639076/) reports batch-wise GenCall and zCall on Illumina arrays. Run this Java command once per compatible batch. It calls diploid A/B genotypes from normalized intensities and a matching fitted model. It implements the public [idat2gtc numerical algorithm](https://github.com/freeseek/gtc2vcf/blob/cc4898976c11dda6c7bfb3473d13afea11c48a1c/idat2gtc.c#L2947-L3395) and fits between [GenTrain](../../src/main/java/org/jlinalg/cli/GentrainCli.java) and [zCall](../zcall.md).

**Inputs start after array normalization.** Do not supply raw IDAT intensities, log ratios or allele frequencies as X and Y. Keep platform, manifest, model, batch and allele coding aligned. The program cannot infer these from marker names. It does not train clusters or convert A/B codes to genomic alleles.

## Run a batch

Use a tab-separated UTF-8 file, one row per marker. The header starts with `Name`, `Chr`, `Position`, `intensity_only`, then pairs named `sample.X` and `sample.Y` in the same order for every marker. Require unique names, nonnegative positions, flag 0 for a genotype assay or 1 for an intensity-only probe, and finite nonnegative normalized intensities. Keep intensity-only rows separate from genotype analyses. The caller counts them as exclusions and omits them from every genotype output.

```text
Name	Chr	Position	intensity_only	P01.X	P01.Y	P02.X	P02.Y
p1	1	1000	0	1.0	0.0	0.5	0.5
p2	1	2000	0	0.0	1.0	0.0	0.0
```

Supply **one** model. Either pass the original EGT file or use the table from `gentrain clusters`. Marker names are matched exactly regardless of row order. An unused model marker is allowed. A missing or repeated genotype assay fails the batch.

```sh
java -jar omicsmatic-0.4.1.jar gencall call --input normalized.tsv --egt array.egt --cutoff 0.15 --out first
java -jar omicsmatic-0.4.1.jar gentrain clusters --egt array.egt --out model
java -jar omicsmatic-0.4.1.jar gencall call --input normalized.tsv --clusters model/clusters.tsv --out from_table
```

The cluster table needs `marker`, `gentrain_score`, `intensity_threshold` and five fields for each of `aa`, `ab` and `bb`. Append `_n`, `_theta_mean`, `_theta_dev`, `_r_mean` and `_r_dev` to each prefix. Use fitted values on the original polar scale. The program stores these as single-precision numbers to match the public reference.

## Interpret and pass on calls

The polar angle is 2 atan2(Y, X) / π and R is X + Y. The public caller adjusts cluster widths and evaluates one-sided likelihoods for nearby clusters. It combines posterior odds, angular and radial fit, training score and the number of observed training clusters. `--cutoff` is in (0, 1]. The default 0.15 follows the public implementation. FinnGen did not report its exact score setting. A score equal to the cutoff passes.

- `calls.tsv` includes the final genotype, GC score, polar coordinates (`theta` and `r`), candidate before score filtering and the decision reason. NC means no call. At zero signal both polar fields are unavailable. The caller reports unusable training evidence or a missing training score as NC.
- `samples.tsv` reports call rates before rescue. The flag uses the study's strict missingness > 2% boundary. Exactly 98% called passes this single check. Recalculate sample QC after rescue. The flag alone cannot establish full cohort eligibility.
- `assay.txt` and `roster.txt` provide the denominators for GenTrain review. The marker-major `zcall.tsv` carries AA/AB/BB/NC and normalized X and Y.

```sh
java -jar omicsmatic-0.4.1.jar gentrain call-rates --calls first/calls.tsv --assay-markers first/assay.txt --sample-roster first/roster.txt --min-call-rate 0.98 --out qc
java -jar omicsmatic-0.4.1.jar zcall call --report first/zcall.tsv --thresholds thresholds.tsv --out rescued
```

Use independently calibrated thresholds for the matching batch. Chromosome and position are in `zcall.tsv`. Supply a threshold row for each reported marker with columns `SNP`, `Tx` and `Ty`. Enter `NA` for an unavailable cutoff. The GenTrain `--rule gencall` option implements a separate strict score comparison. To count this command's final assignments, use the default `called` rule as above.

**SKIP3** means the input or model file is missing. Restore that file and retry in a fresh directory. **FAIL2** means invalid data or options, inconsistent marker identity or another calculation error. Check the diagnostic and any `WARNINGS.md`. Review untrained and zero-signal records before attempting rescue. No partial genotype table is admitted on failure.

## Reproduce the comparison

The [verifier](gencall/verify.py) uses Python 3, a C compiler and the [pinned MIT-licensed source](https://raw.githubusercontent.com/freeseek/gtc2vcf/cc4898976c11dda6c7bfb3473d13afea11c48a1c/idat2gtc.c). Place the file at `SOURCE/idat2gtc.c`. The verifier checks its SHA-256 before compiling the original numerical routines in a temporary directory. Use a compiler path such as GCC, Clang or Zig.

```sh
python docs/literature/gencall/verify.py --source SOURCE --cc CC_EXE --java JAVA_EXE --jar JAR_FILE --out NEW.json
```

On a synthetic 64-marker, 48-sample batch, all 3,072 genotype assignments and pre-cutoff candidates agreed. Maximum absolute score error was below 3 × 10⁻⁸. An additional intensity-only probe was excluded. Binary EGT and exported-table paths yielded identical results. GenTrain call rates agreed for all 48 samples. A controlled threshold test matched 1,508 zCall rescues. The varied intensities intentionally stress low-confidence and no-call behavior. These rates have no cohort interpretation. Neither proprietary AutoCall execution nor original FinnGen participants were used.
