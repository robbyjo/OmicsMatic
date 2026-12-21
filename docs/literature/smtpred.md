# SMTpred for multi-trait polygenic scores

The [shaPRS study, R048](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179256/) used [SMTpred](https://github.com/uqrmaie1/smtpred/tree/563ba907aaf2bf13f817bf290a4c6ac86d62fa4f) to combine predictions from related traits. Start with per-trait GWAS summary files for parameter estimation and matching single-trait scores for the same target samples. The first trait is the default target. Reversing the files changes the target. The [simulation](https://github.com/mkelcb/shaprs-paper/blob/c6d0aa25a0a0261eed9b13392d8e553fdd69948b/revisions_ajhg/bash/shaPRS_revisionSim2_AJHG.sh#L800-L869) and [IBD analysis](https://github.com/mkelcb/shaprs-paper/blob/c6d0aa25a0a0261eed9b13392d8e553fdd69948b/revisions_ajhg/bash/IBD_reNewWave_pub_AJHG.sh#L982-L1030) both use default OLS weighting with individual scores.

**Review the estimates before combining traits.** The original [LD-score wrapper](https://github.com/uqrmaie1/smtpred/blob/563ba907aaf2bf13f817bf290a4c6ac86d62fa4f/ldsc_wrapper.py#L99-L216) includes self comparisons. It assigns every observed heritability line in a log to the first trait, even lines for other phenotypes. It sorts those values and selects the upper middle entry with its matching standard error. In the three-trait control this gives 0.2355 for trait A. The separately distributed example parameter file lists 0.1024. The Java wrapper preserves the source grouping. Check the original logs and your trait order. Use explicitly reviewed parameters when needed.

## Run from summary statistics

Use a fresh directory for each output. Replace `omicsmatic.jar` and `python2` with your local paths. Only the first operation needs external software. Use a private, isolated [LDSC 1.0.1 checkout](https://github.com/bulik/ldsc/tree/2fdeeb3b44379408794154993dbd6101b8946b7e) with compatible Python 2.7 dependencies. For the examples use the [European LD-score archive](https://zenodo.org/records/8182036) with its HapMap 3 allele list, 22 numbered .l2.ldscore.gz and .l2.M_5_50 files under eur/. Match build and ancestry to your study. Keep the upstream licenses with the local sources.

```sh
java -jar omicsmatic.jar smtpred ldsc --files traitA.txt,traitB.txt --python python2 --ldsc-dir ldsc --snplist eur/w_hm3.snplist --ref-ld-chr eur/ --w-ld-chr eur/ --out fit --no-config --no-log
java -jar omicsmatic.jar smtpred scores --files OLS/traitA.profile,OLS/traitB.profile --params fit --out scores --no-config --no-log
java -jar omicsmatic.jar smtpred scores --files OLS/traitB.profile,OLS/traitA.profile --params fit --out reverse --no-config --no-log
java -jar omicsmatic.jar smtpred extract --logs fit/traitA.log,fit/traitB.log --files traitA.txt,traitB.txt --out replay --no-config --no-log
java -jar omicsmatic.jar smtpred betas --files traitA.txt,traitB.txt --params replay --all-traits true --out effects --no-config --no-log
java -jar omicsmatic.jar smtpred weights --traits A,B,C --n 100000,100000,100000 --h2 0.5,0.5,0.5 --rg 0.5,0.5,0.5 --mode blup --meff 90000 --out model --no-config --no-log
```

* **ldsc** runs original munge_sumstats.py with the allele list, then ldsc.py for each trait against itself and all subsequent traits. The two-trait requests are A,A,B and B,B. Use raw aligned summary statistics with SNP, A1, A2, signed b or BETA, P and N. The scalar for weighting is the median N of the first 100 input rows before filtering. Choose `--all-n true` for all rows or `--n 15000,20000` to set explicit values. Original LDSC still uses per-SNP N if present. Consult each munge and regression log. The default timeout of 3,600 seconds applies to each process.
* **extract** reads existing observed-scale regression logs and recovers the three parameter files. Pass summary files in log order or a list of sample sizes. Supply one complete log per first trait. Do not pass a single pair log as two trait logs.
* **scores** intersects FID and IID across files. The common rows must occur in identical order. Reorder by both identifiers before retrying a mismatch. Duplicate IDs fail. The original profile header uses FID IID PHENO CNT CNT2 SCORE with leading whitespace. The study scripts also use SCORESUM, which the original Python parser rejects literally. Java reads either sixth-column label and accepts native genotype-score results with fid, iid and score_sum. Check denominators and missing calls before mixing outputs. The result is multi_trait.score.
* **betas** intersects SNP ID and A1 plus A2 if present. Use the same column order across input files. The parser accepts SNP, SNPID, RS or RSID and b or beta. The output multi_trait.beta preserves first-file order and the effect allele. No strand or allele flips are inferred. Check omission counts.
* **weights** calculates multi_trait.weights and multi_trait.variances alone. For all weighting commands supply explicit vectors in file order or use `--params DIR` with headerless ldsc_ns.txt (trait, N), ldsc_h2s.txt (trait, observed-scale h²) and ldsc_rgs.txt (trait, trait, rG). Trailing SE and P columns are allowed. The rG vector traverses the upper triangle by row, e.g. AB, AC, BC. If every trait is represented but a pair is missing, the source assigns zero. Java flags each such pair. Check that assumption.

Files are comma-separated. Identify traits by basename without the last extension, or use `--traits A,B` in file order. Supply distinct names containing letters, numbers, underscores or internal hyphens. Select `--all-traits true` for every target. The [upstream computation](https://github.com/uqrmaie1/smtpred/blob/563ba907aaf2bf13f817bf290a4c6ac86d62fa4f/smtpred.py#L366-L516) standardizes each aligned vector with population SD, rescales to the expected variance and applies target-specific weights. OLS uses one million markers. BLUP defaults to 90,000 effective markers. No regularization or clipping is applied.

## Warnings and recovery

**SKIP3** means a required input, runtime or dependency is unavailable. Restore the named file or approved environment. Use extract if you already have complete logs. **FAIL2** means an invalid analysis, such as a singular fit, incompatible IDs or empty correlation result. Read WARNINGS.md and analysis-status.json and retry with a fresh output path after correcting the cause.

**Simulation only.** For two traits with valid h² but no usable rG, the [study script](https://github.com/mkelcb/shaprs-paper/blob/c6d0aa25a0a0261eed9b13392d8e553fdd69948b/revisions_ajhg/bash/shaPRS_revisionSim2_AJHG.sh#L829-L837) inserts the known scenario correlation. Only use `--simulation-rg R` for that design. If triggered, both the estimates and subsequent scores carry SIMULATION_ONLY.txt. Keep that file with the parameter directory. SE 0.1 and P 0.005 are placeholders. Never use this fallback for empirical IBD data.

## Check against upstream

Use Python 3.11+ for the two test drivers. [prepare.py](../../tools/literature/smtpred/prepare.py) checks fixed source hashes and uses the original programs under Python 2.7. Put the pinned SMTpred scripts and README.md at the root of refs. Copy data/ldsc/ldsc_*.txt, data/snp_effects/OLS/trait*.txt and eur_w_ld_chr.tar.gz there. Prefix the six data/individual_scores/ profile basenames with OLS- or SBLUP- according to their subdirectory. Use the unmodified LDSC checkout linked above. Inputs and outputs remain local.

```sh
python -B tools/literature/smtpred/prepare.py --refs refs --python /path/to/python2 --ldsc ldsc --out controls
python -B tools/literature/smtpred/compare.py --controls controls --python /path/to/python2 --jar omicsmatic.jar --out comparison.json
```

The [comparison](../../tools/literature/smtpred/compare.py) checks public examples, the study’s two target orders, both weighting modes, the variant intersection, LD-score estimation and recovery from logs. The original study’s exact software revision, simulation replicates and individual CD and UC profiles were unavailable. These checks establish numerical behavior on the public inputs. They do not reproduce the clinical prediction results.
