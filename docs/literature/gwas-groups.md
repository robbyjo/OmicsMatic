# Two-stage GWAS clumping

Use `plink-clump leads` with `--primary-cutoff` to search for secondary associations outside previously occupied regions. The native Java command reuses the [single-stage LD calculation](plink-leads.md). It reports support for each index and explains every candidate held out of the second stage.

**Before interpretation, check the allele match, sample roster and definition of an occupied region.** A fixed or entirely uncalled marker cannot establish LD. An unsupported result means that no other qualifying variant joined the same clump. It may reflect missing information in the panel.

## Inputs and choices

Supply a tab-separated table with `trait`, `chr`, `pos`, `id` and `p`. Use one qualifying record per trait and marker, positive one-based coordinates on human autosomes, and a matching variant-major PLINK BED/BIM/FAM prefix. Specify `--genome-build GRCh37` or `GRCh38`. No strand or build conversion is attempted. All eligible IDs and positions must match the BIM. Check the alleles separately. The input may come from a [quantitative scan](plink-quantitative.md) with a selected `--round`. Use `--metric neg_log10_p` for negative log P values and express both cutoffs on that scale.

1. Use `--scope trait` and `--boundary strict`. With P values, the first pass clumps P below `--primary-cutoff`. Candidates strictly between that threshold and `--cutoff` are eligible for the second pass. An exact primary boundary is held out of both. An exact secondary boundary fails the initial filter. For negative log values, larger scores are more significant.
2. Supply `--kb` and `--r2-list`. Within each pass an unassigned marker joins an earlier index if founder LD exceeds the r² threshold and the separation falls inside the PLINK window. For 1,000 kb this permits up to 999,999 bp. Select founders by FID and IID with `--keep`. An LD cutoff in a list always starts its own pair of passes.
3. Specify `--prior-bp` as a separate **inclusive** radius. Use `--prior-basis index` for distance to the previous index or `members` for distance to any previous clump marker. Choose `--prior-include all` to count primary singletons as occupied or `supported` to require at least one supporting marker. The nearest anchor explains each hold. Ties use index significance and row order.
4. Clump the remaining secondary rows afresh. Secondary evidence cannot upgrade a first-stage singleton. Same-tier index signals can remain close together if LD is low. The command rejects pooled traits, regional lead suppression and final distance merging in this mode. Choose a physical span for reporting with `--span` and `--flank-bp` if needed. These settings do not change the prior radius.

## Examples checked against PLINK 1.9

Run from the directory containing the prepared public inputs. The first example uses all 633 EUR-labelled samples encoded without pedigree filtering. The next two change one region rule each. The last restricts the panel to samples with neither parent recorded. Both rosters are sensitivity analyses. The published 632-person selection was unavailable.

```sh
java -jar omicsmatic.jar plink-clump leads --input hits.tsv --genome-build GRCh38 --scope trait --bfile panel --kb 1000 --r2-list 0.05 --primary-cutoff 5e-8 --cutoff 5e-7 --boundary strict --prior-bp 1000000 --prior-basis index --prior-include all --out all --no-log --no-config
java -jar omicsmatic.jar plink-clump leads --input hits.tsv --genome-build GRCh38 --scope trait --bfile panel --kb 1000 --r2-list 0.05 --primary-cutoff 5e-8 --cutoff 5e-7 --boundary strict --prior-bp 1000000 --prior-basis members --prior-include all --out members --no-log --no-config
java -jar omicsmatic.jar plink-clump leads --input hits.tsv --genome-build GRCh38 --scope trait --bfile panel --kb 1000 --r2-list 0.05 --primary-cutoff 5e-8 --cutoff 5e-7 --boundary strict --prior-bp 1000000 --prior-basis index --prior-include supported --out supported --no-log --no-config
java -jar omicsmatic.jar plink-clump leads --input hits.tsv --genome-build GRCh38 --scope trait --bfile panel --kb 1000 --r2-list 0.05 --primary-cutoff 5e-8 --cutoff 5e-7 --boundary strict --prior-bp 1000000 --prior-basis index --prior-include all --keep founders.keep --out parents --no-log --no-config
```

Inspect `signals.tsv` for tier, support, number of other markers, nonmissing genotype count and minor allele count (MAC). Join to `loci.tsv` and `membership.tsv` using `r2_cutoff` and `locus`. `leads.tsv` lists all candidates passing the wider threshold. For each cutoff, the membership and `held.tsv` tables together account for every candidate once. `held.tsv` explains an occupied region or exact primary boundary. `suppressed.tsv` is empty in this mode. For an index the self-assignment value 1 only identifies membership. Inspect the panel column before considering LD evidence.

**SKIP3** means a required file or founder selection is unavailable. Restore the missing prerequisite and check the FAM and keep file. **FAIL2** means validation failed. Resolve missing BIM IDs, mismatched positions, duplicate pairs or inconsistent thresholds and retry in a fresh directory. Always review `WARNINGS.md` when present, including warnings about fixed markers, missing calls, undefined comparisons and tied scores.

## What matched in the Ménière disease study

[Shi et al.](https://doi.org/10.1016/j.ajhg.2026.05.011) describe a 1 million bp window and r² 0.05. We used 1,000 kb for the LD window and a separate 1,000,000 bp prior radius. The article leaves the prior region boundaries and singleton policy incompletely specified.

The [GWAS Catalog deposit GCST90809428](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90809001-GCST90810000/GCST90809428/) contains 13,423,260 records. Of the 529 rows below 5e-7, 289 were below 5e-8. The [public high-coverage panel](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/) gave unique biallelic matches for 526 rows. Three indels matched both allele orders at the same position. The analysis keeps them in `unmatched.tsv` for review. They occur at 6:133149079, 8:70689443 and 8:71012035. One meets the primary threshold.

| Reference and prior rule | Assigned markers | Held markers | Index signals | Published lead positions and support matched |
| --- | ---: | ---: | ---: | ---: |
| All 633, prior indices including singletons | 351 | 175 | 15 | 15 |
| All 633, prior members including singletons | 351 | 175 | 15 | 15 |
| All 633, prior indices with support only | 352 | 174 | 16 | 15 |
| Neither parent recorded, 525, prior indices including singletons | 351 | 175 | 15 | 15 |

Each row agreed with the original PLINK runs on the same inputs. The [published tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC13393102.2/mmc2.xlsx) list eight supported indices (five significant, three suggestive) and seven unsupported indices (one significant, six suggestive). The baseline recovered those 15 positions and classifications. The unsupported indices were fixed in this European subset. Their LD is undefined. They should not be interpreted as evidence of independent association in Europeans.

Excluding singletons from occupied regions lets 8:1496429 enter the suggestive pass, just 226 bp from 8:1496203. That creates one additional fixed index. At 3:89529342, Table S2 gives P = 1.07e-7 for the insertion. Table S22 and the original deposit agree on 2.713e-7. Both values are retained in the comparison. The raw deposit, including the unnamed insertion, was used for selection.

All 633 ways of leaving one sample out of the 633-person roster produced the same assignments, index and support decisions, and held markers as the baseline. This checks the sensitivity of the reconstructed analysis to a single omission. It cannot identify the original roster or establish identical r² estimates.

## Reproduction

With Python 3.10 or newer, run from the repository root. The [reference script](../../tools/literature/gwas_groups/reference.py) reads the unharmonised 544 MB compressed archive in bounded ranges and checks the provider's checksum. It retains only the qualifying rows. The panel reader requests small indexed regions, matches positions and biallelic allele sets in either order, and reports unmatched candidates separately. It does not substitute nearby markers. The reference panel uses unphased hard calls for LD even though the source VCF is phased.

```sh
python tools/literature/gwas_groups/reference.py --out data
python tools/literature/gwas_groups/verify.py --jar omicsmatic.jar --plink1 /path/to/plink --data data --work new-check --all-omissions
```

Alternatively, use the [versioned reference archive](gwas-groups/REFERENCES.json) if authorized. The [verifier](../../tools/literature/gwas_groups/verify.py) uses Java 17 or newer. Only the comparison requires PLINK 1.9. The optional omission check requires a JDK and runs each selection through the packaged Java command. For offline checks, supply `--paper-dir` containing the matching `PMC13393102.2.xml` and `mmc2.xlsx`. Review [the recorded results](gwas-groups/RESULTS.json), then remove the disposable check directory. The data directory is a separate reusable reference.

The independent comparison filters the two report files in Python and runs [PLINK 1.9 clumping](https://www.cog-genomics.org/plink/1.9/postproc#clump) separately on each. Both PLINK P thresholds are set to 1e-6 after filtering so every surviving marker can be an index or member. The verifier checks all index assignments, support labels and held IDs. The original meta-analysis, cohort genotypes and downstream fine-mapping are outside this comparison.
