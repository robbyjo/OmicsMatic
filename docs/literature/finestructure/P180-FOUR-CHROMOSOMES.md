# Four-autosome analysis of the public Armenian panel

The Armenian population study used 926 people and 482,117 autosomal SNPs. It estimated ChromoPainter v2 parameters on chromosomes 1, 4, 15 and 22, then painted all autosomes and clustered the combined output using fineSTRUCTURE 4.1.1. The public Figshare deposit provides genotypes for 36 Armenian individuals. It also includes a separate PLINK set for 23. The deposited VCFs contain local GATK phasing in a subset of heterozygotes. The authors’ complete phased international panel and individual-level posterior partitions were unavailable for direct comparison. [Study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739871/) · [Figshare deposit](https://doi.org/10.6084/m9.figshare.27277578) · [Inventory of both VCFs](P180-PHASE-INVENTORY.json)

The independent analysis uses the denser VCF. Per chromosome, biallelic SNPs pass filters for missingness at most 1%, Hardy–Weinberg P at least 10⁻⁶ and minor allele frequency at least 0.001, computed on these 36 individuals. GRCh37 position and both alleles must match the 2,504-sample 1000 Genomes Phase 3 reference. SHAPEIT 5.1.1 phases each chromosome independently, using one thread, seed 15052011 and the GRCh37 genetic map. The phase conversion checks each diploid dosage against its deposited genotype and converts the genetic distances between successive markers to recombination rates. [Chromosome 22 phasing and references](STUDY-REFERENCES.json) · [Other three chromosomes and indexes](P180-PANEL-REFERENCES.json) · [Phasing workflow](../../../tools/literature/finestructure/p180_phase.sh)

The four phased chromosomes retain **157,749 SNPs**, comprising 66,627 on chromosome 1, 52,610 on chromosome 4, 26,089 on chromosome 15 and 12,423 on chromosome 22. All 5,678,964 diploid genotype comparisons preserved the source alleles. Of 1,851,393 heterozygous calls, 1,790,494 were initially unphased and 60,899 carried local phase.

All 36 individuals remain in the all-against-all panel. ChromoPainter v2 estimates both parameters for each recipient using ten EM updates. The final estimates receive equal weight across recipients and across the four chromosomes. We then paint the four chromosomes with those common estimates and compare the five expected-count matrices per chromosome between the original program and the packaged command. Random copying-path samples are disabled in these comparisons. The standalone ChromoCombine 0.0.4 combines the matrices and estimates the correction factor. Independent decimal and Java calculations use the raw per-chromosome regional matrices. The historical combiner's last-donor discrepancy in its two output regional matrices is documented separately. [Chromosome 22 EM verification](P180-CHR22-EM.json) · [Regional matrix checks](CHROMOCOMBINE.md) · [Study replay](../../../tools/literature/finestructure/p180_paint.py)

| Chromosome | Matched SNPs | Mean final Ne | Mean final mutation parameter | Median Ne change in last update | Median mutation change in last update |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 66,627 | 1,022 | 0.001531 | 10.6% | 4.42% |
| 4 | 52,610 | 938 | 0.001518 | 9.43% | 4.53% |
| 15 | 26,089 | 1,320 | 0.001863 | 12.4% | 4.64% |
| 22 | 12,423 | 1,272 | 0.001783 | 12.9% | 5.06% |

The four final means supplied to the fixed-parameter painting runs were pooled to **Ne 1,138.00667931131** and **mutation parameter 0.00167382159444444**. All 144 recipient–chromosome trajectories supplied an initial value and ten updates, or 1,584 rows. The last two columns quantify how much the two parameters still moved on the paper's tenth update.

The four-chromosome correction factor was **0.436740221** as printed by ChromoCombine and 0.43674022149289987 in Java, within 3.69 × 10⁻¹⁶ of the independent decimal calculation. All 1,260 ordered nonself donor–recipient pairs contributed. Every value in the combined count, length and mutation matrices matched the sum of the four inputs at source print precision (3,888 entries). The two combined regional matrices each had 36 last-column discrepancies. All five packaged output files matched the direct source program byte for byte. [Standalone, adapter, decimal and Java cross-check](COMBINE-FOUR-CHROMOSOMES.json)

## Clustering the 36-person panel

The standalone fineSTRUCTURE 0.0.2 program and the packaged command used the calibrated four-chromosome counts, seed 73180 and the paper's schedule of 100,000 burn-in iterations, two million sampling iterations and thinning every 10,000. The two runs agreed on all 2,412 saved fields, including every person's sampled cluster in 201 states. Their fitted 36-tip trees also agreed exactly. The independent tree run used 10,000 initialization iterations and 1,500 comparisons because the paper gives no equivalent settings for its 4.1.1 tree. [Model settings and complete comparisons](P180-PAINT.json)

The saved states contained three clusters in 197 draws and four in the other four. The five Sasun participants occupied one cluster together in **0 of 201** draws. The mean posterior probability of sharing a cluster was 0.396 across the ten within-Sasun pairs and 0.538 across the 155 Sasun/other-Armenian pairs. Both sets included probabilities from zero to one. On the fitted tree, the five Sasun participants' common ancestor included **33 people**, comprising all 13 Central, all seven Eastern, eight Western and all five Sasun participants. The published S10 hierarchy shows a terminal composed of five Sasun people. The two analyses differ in chromosome coverage, cohort membership, inferred haplotypes and clustering release. These results document the extent of the difference. [Observed group-level results](P180-PAINT.json) · [Published figure and transcription](PAPERS.md)

## Replaying the comparison

Restore the denser Figshare VCF and the generation-pinned map and reference files into a private analysis directory. For chromosomes 1, 4, 15 and 22, run the phasing shell script against the source VCF, then use the phase converter on each corresponding `work/phaseN` directory. The conversion writes the exact identities, native phase and original painter map. Run the recipient-range EM helper for each chromosome or supply the equivalent full standalone `ChromoPainterv2` EM output under `work/emN/direct.EMprobs.out`. The four-chromosome driver validates every recipient and all eleven EM rows before it executes both direct and packaged commands. It writes individual-level products under its new private `--out` path and only group-level results to `--receipt`. [Phase converter](../../../tools/literature/finestructure/p180_phase.py) · [Independent full-donor EM ranges](../../../tools/literature/finestructure/p180_em_ranges.py) · [Analysis and validation driver](../../../tools/literature/finestructure/p180_paint.py)

The phase script expects the SHAPEIT executable at `work/shapeit/bin/SHAPEIT5_phase_common` and its libraries at `work/shapeit/lib`; the public reference receipt identifies the exact archives. The driver expects the original regional workbook at `refs/P180-mmc2.xlsx`. Its three standalone program locations are given in the script and their actual executable digests are recorded in the result. Set `repo`, `study`, `vcf` and `jar` to the corresponding absolute paths.

```sh
for chr in 1 4 15 22; do
  bash "$repo/tools/literature/finestructure/p180_phase.sh" "$vcf" "$study" "$chr"
  receipt="$study/work/phase$chr.json"
  if [ "$chr" = 22 ]; then receipt="$study/work/P180-PHASE.json"; fi
  python3 "$repo/tools/literature/finestructure/p180_phase.py" "$study/work/phase$chr" "$receipt" --chromosome "$chr"
  python3 "$repo/tools/literature/finestructure/p180_em_ranges.py" "$study" "$chr"
done
python3 "$repo/tools/literature/finestructure/p180_paint.py" --root "$study" --jar "$jar" \
  --out "$study/work/new-four-chromosome-comparison" --receipt "$study/work/P180-PAINT.json"
```
