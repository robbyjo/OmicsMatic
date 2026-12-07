# HaploGrep 2 classification against original releases

HaploGrep 2.1.16 is the version named in P045’s Reporting Summary. Its methods specify PhyloTree Build 17. This comparison exercises that version and releases 2.1.25 and 2.4.0 on public human mitochondrial reference data. The 1,074 participants in the method-paper comparison come from 1000 Genomes Phase 1. [P045 publication and Reporting Summary](https://doi.org/10.1038/s41586-025-09811-4) · [Original software releases](https://github.com/seppinho/haplogrep-cmd/releases)

## Original classifications

The comparator runs each upstream JAR directly and then through the public OmicsMatic command. All 29 successful reports match byte for byte, including every extended mutation field, original sample order and rank. They contain 29,225 rows and 136,420 fields. Inputs cover the complete Phase 1 VCF on Builds 15 and 17, three scoring methods, HSD, FASTA, single-sample VCF and compressed multisample VCF. Earlier release 2.1.16 writes the classification score as `Overall_Rank`. Later releases have a separate integer `Rank` and decimal `Quality`. The thirtieth case verifies that 2.1.16 rejects the ten-hit option. [Exact results by release and input](ORIGINAL-COMPARISON.json)

| Reference check | 2.1.16 | 2.1.25 | 2.4.0 |
| --- | ---: | ---: | ---: |
| Whole Phase 1 VCF, mitochondrial classifications | 1,074 | 1,074 | 1,074 |
| Literal Build 17 names recovered from 5,435 reference profiles | 5,425 | 5,423 | 5,426 |
| HG00097, first hit and score | T2f1a1, 0.9189 | T2f1a1, 0.9189 | T2f1a1, 0.9189 |
| H100 from HSD and from GenBank HM625681.1 FASTA | H100, 0.8351 | H100, 0.8351 | H100, 0.8351 |
| Source FASTA headed AY255133 | B4g1a, 0.8534 | B4g1a, 0.8534 | B4g1a, 0.9646 |

The Build 17 reference tree explicitly associates HM625681 with H100. The published H100 HSD and complete FASTA reproduce that classification independently of input representation. The two earlier releases retain `310.1C` in the FASTA input profile by default, while 2.4.0 applies the alignment rule yielding `315.1C`. All three call H100. Another upstream file is named `AY195749.fasta` but contains a record headed `AY255133`. The receipt follows the sequence record. [Pinned original examples](https://github.com/seppinho/haplogrep-cmd/tree/fc038fbbd3585838091960f8e5a878d069ca0572/test-data)

The 5,435 named profiles are tree-definition controls. The 2.4.0 authors’ unit test exempts identifiers containing the double-underscore substitution or the string M4. With those exemptions the original 2.4.0 result is 5,434 of 5,435, as their test specifies. The literal counts above preserve every mismatch. The HG00097 unit test supplies the expected first haplogroup, but compares its quality variable to itself. Its reported numeric score above is checked directly against the executable. [Original assertions](https://github.com/seppinho/haplogrep-cmd/blob/fc038fbbd3585838091960f8e5a878d069ca0572/src/test/java/genepi/haplogrep/HaplogrepCmdTest.java)

Retain scores as emitted. Eight of the 1,074 Build 17 Kulczynski scores from 2.4.0 exceed one, reaching 1.0102. The same metric reaches 1.0292 in the named reference profiles. The Phase 1 Hamming output reaches 174.6 despite using the column title `Quality`. These scores have metric-specific units. [Score ranges and counts](ORIGINAL-COMPARISON.json)

## The method paper’s four-metric comparison

The independent 1000 Genomes archive copy decompresses to precisely the same VCF bytes as the developers’ fixture. The 2016 method paper reports 98.0% agreement across four metrics on these 1,074 samples. Supplementary Table 3 identifies 20 discordant donors and gives their four classifications, including ties and three-decimal Kulczynski scores. The original 2.4.0 CLI exposes Kulczynski, Hamming and Jaccard. For the fourth method the benchmark calls the released `Kimura2PRanking` library class directly. Passing an unknown metric name to the original CLI falls back to Kulczynski. All 3,222 first labels from the three exposed methods match the library, and all printed scores match within four-decimal rounding. [Method paper and Supplementary Table 3](https://doi.org/10.1093/nar/gkw233) · [Numerical comparison](ORIGINAL-PUBLISHED-DATA.json)

| Result from the 2.4.0 library | Build 16 | Build 17 |
| --- | ---: | ---: |
| All four single first hits agree | 1,024/1,074 | 1,026/1,074 |
| Four methods share at least one tied best hit | 1,054/1,074 | 1,055/1,074 |
| Published discordant donors without any shared best hit | 20/20 | 18/20 |
| Additional donors without a shared best hit | 0 | 1 |
| First labels among the printed candidates | 80/80 | 67/80 |
| Entire tied sets match printed candidates | 79/80 | 64/80 |
| Kulczynski scores within the published rounding | 19/20 | 9/20 |

Build 16 reproduces the identities of all 20 named discordant donors. Its tie-aware rate is 98.14%, compared with the paper’s printed 98.0%. One of the 20 quality values differs by 0.00345, beyond the tolerance for a three-decimal printed score. Supplementary Table 2 expressly identifies Build 16 for its separate benchmark. Table 3 identifies the Phase 1 input and gives no precise software version. The Build 16 and 17 runs therefore remain separately reported. [Original publication benchmark](ORIGINAL-PUBLISHED-DATA.json)

## Independent HmtDB classifications

Diroma et al. assigned mitochondrial haplogroups to 943 of 1,242 exome-derived assemblies using HmtDB mt-classifier, RSRS and PhyloTree Build 15. Their Additional File 1 shares 772 sample identifiers with the complete Phase 1 VCF. Of those, 101 carry the explicit published result “not predicted.” The remaining 671 can be compared to the VCF-based classifications. Both the calls and source-specific differences are retained. The parent/descendant counts use the corresponding release tree, re-rooted at its named mitochondrial MRCA. [Diroma et al. and Additional File 1](https://doi.org/10.1186/1471-2164-15-S3-S2) · [Independent comparison](ORIGINAL-PUBLISHED-DATA.json)

| Among the 671 published calls | Build 15 | Build 17 |
| --- | ---: | ---: |
| Exact literal label | 454 | 336 |
| Published label is an ancestor of the VCF call | 109 | 213 |
| VCF call is an ancestor of the published label | 16 | 7 |
| Labels on different resolved branches | 10 | 18 |
| Different labels with at least one unrecognized literal | 82 | 97 |

## Restoration and reproduction

Restore unmodified software, input data and comparison sources with the generation-specific commands in the reference manifest. Archived program SHA-256 values are checked during each run. For 2.4.0, extract the ZIP member `haplogrep.jar` into `refs/haplogrep-2.4.0.jar` and verify its member hash. The two earlier original executables can be restored directly under their versioned names. The PDF and article by Weissensteiner et al. carry CC BY-NC 4.0 terms. The Diroma article and its workbook carry CC BY 2.0 terms. [Source hashes, licenses and restoration commands](REFERENCES.json)

```bash
tools="$REPO/tools/literature/haplogrep2"
python3 -B "$tools/original_runs.py" refs direct
python3 -B "$tools/original_compare.py" refs "$OMICS_JAR" packaged original.json --original direct

mkdir metrics
javac -cp refs/haplogrep-2.4.0.jar -d metrics "$tools/original_metrics.java"
for b in 16 17; do
  for m in kulczynski hamming jaccard kimura2p; do
    java -Xmx2500m -cp metrics:refs/haplogrep-2.4.0.jar original_metrics \
      refs/test-data/vcf/ALL.chrMT.phase1.vcf.gz "$b" "$m" "metrics/$b-$m.tsv"
  done
done
python3 -B "$tools/original_papers.py" refs metrics direct published.json --pdftotext pdftotext
```
