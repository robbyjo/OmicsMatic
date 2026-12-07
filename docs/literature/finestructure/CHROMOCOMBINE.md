# ChromoCombine regional correction

The Australian and Armenian studies combined chromosome-level painting outputs before fineSTRUCTURE clustering. OmicsMatic can run the unmodified standalone ChromoCombine 0.0.4 program or calculate its regional correction factor directly in Java. The papers name ChromoCombine without identifying a standalone release number. [Australian study, Supplementary Note 4](https://doi.org/10.1038/s41586-023-06831-w) · [Armenian study, population genomic methods](https://doi.org/10.1016/j.ajhg.2024.10.022) · [Author’s original distribution](https://people.maths.bris.ac.uk/~madjl/finestructure-old/chromocombine.html)

## Run the two analyses

Create a text file `chromosomes.txt` containing one raw painting prefix per line. Use the part of each output name that precedes `.chunkcounts.out`. Each prefix may refer to a chromosome or a group of recipients processed in parallel. Keep the same donor columns across all paintings.

```sh
java -jar omicsmatic.jar finestructure combine-original --release chromocombine-0.0.4 \
    --runtime-dir /path/to/chromocombine/0.0.4/bin --paintings chromosomes.txt --out combined

java -jar omicsmatic.jar finestructure calibration-factor \
    --paintings chromosomes.txt --out calibration
```

The external command reads five original matrices per prefix, calculates the correction factor and writes combined counts, lengths, mutation sums and both regional tables. Obtain the original executable from an authorized installation, or build it unmodified in a private prefix under its academic-use terms. The restoration script checks the author's complete 97,459-byte source release and retains the notices and local binary identity. [Build and provenance script](../../../tools/literature/finestructure/original_build_combine.py) · [Adapter prerequisites](ADAPTER.md)

The Java command needs only the original regional count and squared-count tables. For each recipient and donor it pools the number of regions, total copying and squared regional copying. It uses the sample variance across regions and the expected binomial variance. The reported correction is twice the mean empirical-to-expected variance ratio over eligible cells. Matched square matrices use reciprocal recipient/donor variances in each ratio. `results.tsv` records the estimate and number of eligible cells. [Native usage](NATIVE.md)

## Checks on public Armenian study data

On chromosome 22, the source program and the Java adapter produced byte-identical results for all five tables from 36 recipients and 36 donors. All 1,296 chunk-count, 1,296 length and 1,296 mutation cells agreed with independently summed inputs at the original print precision. The source printed a correction of **0.394169633** from 1,260 eligible directional cells. The Java estimate was **0.3941696334402337**. The verifier also calculates the estimate directly from the raw moments at 50 decimal digits of working precision. These inputs comprise the 36 public Armenian genomes after per-recipient EM updates on chromosome 22. [Comparison results and hashes](COMBINE-COMPARISON.json) · [Reproducible independent check](../../../tools/literature/finestructure/standalone_combine_check.py)

## Four-chromosome sensitivity in 36 Armenian genomes

For chromosomes 1, 4, 15 and 22, the cohort-specific painting used the same fitted switching and emission parameters on all four chromosomes. Among the 1,260 eligible cells, the original combiner printed **0.436740221** and native Java gave **0.43674022149289987**. The absolute Java error against a separate high-precision calculation was below 4 × 10⁻¹⁶. Direct and packaged original outputs matched byte for byte for all five matrices. Every pooled count, length and mutation cell matched the independently summed inputs at the original print precision. The historical last-donor discrepancy affected 36 cells in each regional table. The paper analyzed 926 individuals across the autosomes, and this sensitivity uses the 36 available genomes on the four named chromosomes. [Numerical results and source hashes](COMBINE-FOUR-CHROMOSOMES.json)

## Check on a rectangular donor panel

The ChromoPainter authors' original chromosome 22 example contains 20 simulated recipients and 93 donor populations. All 1,860 directional cells entered the independent calculation. ChromoCombine printed **0.407938215** and Java gave **0.40793821468656816**. All five packaged outputs matched the direct source program byte for byte. The counts, lengths and mutation tables agreed with the corresponding raw sums in all 5,580 entries. Each historical regional table contained 20 last-donor discrepancies. A rectangular result cannot be passed directly to the all-against-all clustering command. [Published ChromoPainter example](https://github.com/hellenthal-group-UCL/ChromoPainterV2/tree/8431f656c9074459a6c5c51939b3b269887ace69) · [Numeric comparisons](COMBINE-COMPARISON.json)

The same original tutorial also estimates model parameters on nine of the simulated recipients using ten EM updates. For those 837 recipient–donor cells, ChromoCombine printed **0.352196057** and Java gave **0.3521960566866339**. The verifier checked all five matrices against direct execution and checked the exported values against the raw inputs. [Nine-recipient comparison](COMBINE-ORIGINAL-EM.json)

**Historical output warning.** In both regional summary outputs, release 0.0.4 writes the penultimate donor’s value again in the last donor column. All 36 last-column entries in each table differed from the independently summed raw values in this run. The original program estimates the correction from its in-memory regional moments before it writes either file. Use the original ChromoPainter regional tables for downstream analyses and use `combined.chunkcounts.out` for the original combined counts and its `#Cfactor` header. The adapter preserves the historical files and reports the issue in `WARNINGS.md`.

**If the analysis is skipped or fails**, exit 3 identifies a missing original installation or scientific input. Restore the named file, or use the Java command when only regional calibration is needed. Exit 2 can indicate insufficient regional information for a positive correction. Check the region counts and the painting's region-size settings before rerunning. [Diagnostic evidence](ADAPTER-DIAGNOSTICS.json)
