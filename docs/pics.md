# Fine-map a lead association with PICS

Use `pics finemap` to rank variants linked to a lead and estimate one approximate credible set per signal. The command runs in Java with either squared correlations or individual dosages. It assumes one causal variant per signal with equal prior weights. Resolve independent signals before using it.

## First run

Create two tab-separated files. For `signals.tsv`, supply a unique analysis name, the lead variant identifier and **−log10(P)** of its association. For example, P = 10⁻¹⁰ gives 10.

```text
signal	lead	neglog10p
example	lead1	10
```

For `ld.tsv`, use each variant's **r²** to that signal's lead. Include a self-match with r² = 1. Use complete local coverage and matching ancestry, genome build and allele-specific identifiers.

```text
signal	lead	variant	r2
example	lead1	lead1	1
example	lead1	proxy1	0.8
example	lead1	proxy2	0.35
```

```sh
java -jar omicsmatic-0.4.1.jar pics finemap \
  --signals signals.tsv --ld ld.tsv --out example-pics
```

The lead and proxy1 get posterior probabilities near 0.92883 and 0.07117. Both enter the 95% set. Proxy2 falls below the LD cutoff. With `--coverage 0.90` just the lead enters the set. Its probability stays at 0.92883.

## Use cohort genotypes and compare sets

To compute LD directly, replace `--ld` with `--dosages`. The TSV columns are `signal`, `variant`, `sample`, `dosage`. Give one contiguous block of rows per signal and variant with the lead block first in each signal. The command computes squared Pearson correlations of diploid dosages in [0, 2]. It aligns samples by exact ID. Each signal can have a different cohort. Within each signal use the same three or more unique samples per variant and complete, nonconstant dosages.

```sh
java -jar omicsmatic-0.4.1.jar pics finemap \
  --signals leads.tsv --dosages panel.tsv --compare other-sets.tsv \
  --coverage 0.95 --out comparison
```

The optional comparison TSV has columns `set` and `variant`, one row per member of a previously computed set. Every signal is compared with every external set by exact variant ID. External sets do not affect the probabilities.

## Read the output

- `results.tsv` reports the unnormalized likelihood, posterior, rank, cumulative probability and credible-set membership for every eligible variant.
- `signals.tsv` summarizes supplied, eligible and selected variant counts, retained posterior mass and sample counts where available. Check `excluded.tsv` for low LD.
- `overlap.tsv` and `shared.tsv` appear with `--compare`. Check how many external variants are in the panel before interpreting overlap. The shared posterior sums the signal's probabilities on the intersection of its credible set and the external set. Overlap alone cannot establish colocalization.

**Warnings** in `WARNINGS.md` flag lead-only panels, split ties, weights below numerical resolution and external entries absent from the panel. Review all tied variants before reporting a set. **SKIP3** means restore the missing input or leave the analysis skipped. **FAIL2** means correct the input, ID, cohort, LD or coverage error and repeat in a fresh output directory. A failed signal withholds all result tables from that run.

## Model and thresholds

The default `--rule farh` follows [Farh et al., Methods](https://doi.org/10.1038/nature13835) with r² > 0.5. The alternative `--rule gentropy` follows [Open Targets](https://github.com/opentargets/gentropy/blob/529e30f508ef2325f4756e942bdacb7b5f173c90/src/gentropy/method/fine_mapping/pics.py) with r² ≥ 0.5. For lead score L and squared correlation q, the expected proxy score is qL. The standard deviation is `sqrt(1 − q^3.2) × sqrt(L) / 2` because the original exponent 6.4 applies to the absolute correlation. The relative likelihood is the two-sided normal tail at the observed L. Perfect proxies and the lead have weight one.

Normalize once over the eligible panel. Sort by descending probability, then lead first, then variant ID. Retain the shortest prefix reaching the target mass (default 0.95, strictly between zero and one). The implemented model uses the LD approximation. It does not perform phenotype permutations, infer LD from P value ratios or fit multiple causal variants.

## R043 scope

The [IBDverse study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13441992/) analyzed RNF14 expression in enterocytes. Its [supplement, §1.1 and Note 3.2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13441992.1/41586_2026_10627_MOESM1_ESM.pdf) applied PICS to separate cis-eQTL signals in inflamed (58) and uninflamed (262) groups after filtering within 1 Mb of the transcription start site at MAF > 0.05. It used cohort LD and reported 64 and 68 variants in the two approximate sets. Their overlaps with the separate 53-variant Crohn’s disease SuSiE set were 52 and zero. To analyze such data, supply each group's lead association and aligned panel and use the disease set as `--compare`. Prepare the study filters and lead tests externally.

**Cohort replication remains unverified.** The [public clump table](https://www.ebi.ac.uk/biostudies/files/S-BSST2922/LD_clumped_eQTLs.txt) has 15 RNF14 variants across four clumps. The three columns identify genes, variants and clump indices. They supply neither individual r² values nor the complete group-specific panels. The table lacks the reported top disease variant `chr5:142146492:C:A`. The [authors’ compressed file](https://github.com/andersonlab/IBDVerse-sc-eQTL-code/blob/da2d09ca13e3c468807719877d899327518b0522/data/clumped_all.txt.gz) decompresses to the same SHA-256. The study identifies controlled genotype accession EGAD00001016069. The released methods leave the exact LD boundary and tie policy unspecified.

## Reproduce the comparison

Save the pinned [gentropy source](https://raw.githubusercontent.com/opentargets/gentropy/529e30f508ef2325f4756e942bdacb7b5f173c90/src/gentropy/method/fine_mapping/pics.py) as `gentropy_pics.py` without changing line endings. Use Java on PATH and Python with NumPy, pandas and SciPy. To repeat the separate clump audit, append `--clumps LD_clumped_eQTLs.txt`.

```sh
python -B docs/literature/pics/verify.py build/cli/omicsmatic-0.4.1.jar gentropy_pics.py
```

The [checker](literature/pics/verify.py) verifies the source hash and runs gentropy’s original pandas likelihood function. It independently calculates dosage LD, ranking, normalization, coverage and external overlap with NumPy and pandas. It checks 5,296 eligible rows across two LD threshold rules and two synthetic dosage cohorts. Only the group sizes mirror R043. The largest absolute posterior error was below 4.1 × 10⁻¹⁵. The comparisons cover the numerical kernel and Java command, without the Spark pipeline or protected participant data. [Aggregate results and versions](literature/pics/comparison.json)
