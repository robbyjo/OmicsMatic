# Annotate human splice-site variants with MaxEntScan

Use `study-stats maxentscan` to compare a reference allele and an alternate allele at an annotated human intron boundary. The Java implementation uses the [Yeo and Burge model](https://pubmed.ncbi.nlm.nih.gov/15285897/). It reads the original weight tables locally. Perl and Ensembl VEP are unnecessary for routine use.

**Check prerequisites before analysis.** Supply your own authorized model files. The [Bioconda recipe](https://github.com/bioconda/bioconda-recipes/blob/master/recipes/maxentscan/meta.yaml) lists the original license as unknown. Model files and upstream programs are excluded from the JAR. The tested [Bioconda distribution](https://anaconda.org/bioconda/maxentscan/files) is `maxentscan-0_2004.04.21-pl5321hdfd78af_4.tar.bz2`. Its folder `share/maxentscan-0_2004.04.21-4` contains `me2x5` and the `splicemodels` subdirectory with `splice5sequences` and `me2x3acc1` through `me2x3acc9`. Pass that folder as `--models`. Leave the files unchanged. See [verified hashes and comparisons](maxentscan/RESULTS.json).

- **Exit 3 (SKIP3)** means a required file is unavailable. Restore the indicated model or reference and rerun in a fresh output directory.
- **Exit 2 (FAIL2)** indicates invalid input or execution failure. Check `WARNINGS.md`, model digests, intron coordinates, contig spelling and forward genomic alleles. Neither failure publishes partial score tables.
- **Exit 0** can include excluded rows. Review `excluded.tsv`, `WARNINGS.md` and the scored row count. Empty results do not imply absence of a splicing effect.

## Example from the human intron retention study

Build with `./gradlew executableJar` or `gradlew.bat executableJar` at the repository root. Obtain the matching [UCSC hg38 FASTA](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz). Save the following tab-separated row as `xab2.tsv`. These one-based inclusive coordinates come from [Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12808957.1/mmc2.xlsx) of [Park and Xing, P193](https://pmc.ncbi.nlm.nih.gov/articles/PMC12808957/).

```tsv
chrom	intron_start	intron_end	strand	pos	ref	alt
chr19	7623290	7623730	-	7623728	T	C
```

```sh
java -jar build/cli/omicsmatic-0.4.1.jar study-stats maxentscan --input xab2.tsv --models share/maxentscan-0_2004.04.21-4 --fasta hg38.fa.gz --out xab2 --no-config --no-log
```

The XAB2 donor score is 6.749 for T and 2.986 for C, giving REF minus ALT of 3.763. Both allele scores match the two decimals printed for rs2335521. The printed article and Table S1 differ on the intron start coordinate. The example uses the table's 7,623,290. The minus-strand donor lies at the other end of the intron.

## Prepare your table

Each input row pairs a variant with a known intron. Keep repeated tissues or transcript annotations in separate rows and retain the original roster. Extra columns are allowed. Join output by `record`, the one-based data row after the header. Use the same genome assembly for all coordinates, allele labels and reference sequences. The reader accepts plain or gzipped FASTA, scans it once for requested intervals and requires exact contig names. No index or uncompressed genome copy is created.

- Use the example columns for an ordinary TSV. `intron_start` and `intron_end` are the lower and higher genomic coordinates of the intronic bases. Use a single `+` or `-` for transcript strand. Supply uppercase forward genomic alleles, including for minus-strand introns.
- For a TSV exported from Table S1, use `--format p193` with headers `Intron` and `Variant`. For the example, those values are `chr19_7623290_7623730_-` and `chr19_7623728_T_C_b38`. Do not use the workbook title rows. Repeated identical strand labels in one field are retained and flagged. Conflicting strands are invalid.

## Read the scores

`scores.tsv` reports the reference and alternate scores and their difference at full precision. The `MaxEntScan_ref`, `MaxEntScan_alt` and `MaxEntScan_diff` columns follow the [Ensembl release 116 plugin](https://github.com/Ensembl/VEP_plugins/blob/release/116/MaxEntScan.pm) convention of subtracting before rounding each field to three decimals. A positive difference indicates a higher score for the reference. Scores can be negative. Treat them as research annotations, without assigning a clinical classification.

For a single nucleotide variant, the operation checks REF against the FASTA and uses the transcript orientation. A donor window covers three exonic and six intronic positions. An acceptor window covers twenty intronic and three exonic positions. If the windows overlap and both contain the variant, both sites are reported. No sliding-window or cryptic-site prediction is performed. `excluded.tsv` identifies non-SNV alleles and SNVs outside these windows. Non-SNV alleles receive no FASTA check or score.

[P175](https://doi.org/10.1016/j.ajhg.2026.07.002) used MaxEntScan through VEP to annotate candidate variants. [P206](https://doi.org/10.1016/j.ajhg.2024.09.002) considered both MaxEntScan and SpliceAI for APC variants. These entries document the role of the score. The present comparison covers annotated SNVs in P193. It does not reproduce full VEP workflows, the other studies' variant selection, SpliceAI predictions or clinical conclusions.

## Reproduce the checks

Use Python 3.11 or later with assertions enabled and Perl 5. Place the original [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12808957.1/mmc2.xlsx) at `mmc2.xlsx` and the [Ensembl file](https://raw.githubusercontent.com/Ensembl/VEP_plugins/release/116/MaxEntScan.pm) at `MaxEntScan.pm`. For the Perl comparison, use the raw Bioconda archive contents before installation changes the paths. The verifier checks the source hashes and relocates only the installation prefix in a temporary directory. Use fresh output names.

```sh
python3 tools/literature/maxentscan/verify.py mmc2.xlsx hg38.fa.gz share/maxentscan-0_2004.04.21-4 perl build/cli/omicsmatic-0.4.1.jar java comparison
python3 tools/literature/maxentscan/verify_ensembl.py MaxEntScan.pm share/maxentscan-0_2004.04.21-4 mmc2.xlsx hg38.fa.gz comparison/native/scores.tsv ensembl.json
python3 tools/literature/maxentscan/roster.py mmc2.xlsx comparison/native/scores.tsv rosters.json
```

Across 31,035 observations, 281 donor and 565 acceptor rows met the window criteria. All 1,692 allele scores matched the Perl scripts at their printed precision. All 2,538 numeric values, including differences, matched the plugin's scoring routines. This comparison tests the arithmetic independently of VEP's transcript selection. The exclusions comprise 7,474 non-SNV observations and 22,715 SNVs outside the supplied intron's two windows.

**Keep both roster counts visible.** Table S1 has 8,735 distinct intron identifiers across 49 tissues. Removing 470 rows with repeated same-strand tokens leaves 8,624 identifiers and 1,494 thyroid events, matching two reported counts. This sensitivity check removes one scored donor observation. The study's exact selection rule remains uncertain. The default analysis preserves all 31,035 observations.
