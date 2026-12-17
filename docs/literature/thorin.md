# THORIN family haplotype scaffolds

[R036, Hofmeister et al.](https://www.nature.com/articles/s41586-025-09357-5) used identity by descent (IBD) with surrogate parents to orient phased haplotypes across autosomes. `thorin map` implements the [THORIN 1.2.0](https://github.com/RJHFMSTR/THORIN/tree/b726e12994eff9d61c23be2dc68dcce1e85ee914) copying model, IBD segment calls and target genotype scaffold in Java. It starts with phased genotypes, surrogate assignments and a chromosome map. No THORIN binary or C++ compiler is required to run the command.

## Choose a profile first

**The paper and the published command apply the length filter at different stages.** The paper's Methods and the [tutorial](https://github.com/RJHFMSTR/THORIN/blob/b726e12994eff9d61c23be2dc68dcce1e85ee914/docs/docs/tutorials/interchrs.md) describe a strictly greater than 3 cM cutoff for the scaffold. The [released script](https://github.com/RJHFMSTR/THORIN/blob/b726e12994eff9d61c23be2dc68dcce1e85ee914/pipeline/step2_interchromosomal_phasing/src/thorin_scaffold.sh) leaves the [scaffold cutoff](https://github.com/RJHFMSTR/THORIN/blob/b726e12994eff9d61c23be2dc68dcce1e85ee914/src/thorin/thorin_parameters.cpp) at zero and then selects sample IDs by length.

| Required profile | Sites marked as phased in `scaffold.vcf` | Inclusion in `scaffolded_samples.txt` |
| --- | --- | --- |
| `paper` | A or B segment longer than 3 cM | At least one such segment |
| `pipeline` | Every A or B segment | At least one A or B segment at least 3 cM long, using the published script's six-significant-digit length |

Both profiles retain the complete probability and segment tables. Record the profile used. The paper does not establish whether the exact released script produced every reported result.

## Run one chromosome

```sh
java -jar omicsmatic.jar thorin map --input family.vcf.gz --unrelated background.vcf.gz \
  --groups surrogate-groups.txt --map chr20.gmap.gz --chromosome 20 \
  --profile paper --scaffold-format both --out scaffold-20
```

1. Supply two sorted panels in plain VCF, gzip-compressed VCF or BCF 2.2 (`.bcf`, raw or BGZF), with matched genome build, chromosome spelling and alleles. Specify `1` through `22` or the corresponding `chr` name. Only the requested chromosome is analysed. Use one biallelic record per position, GT first and complete diploid genotypes. Phase all heterozygotes before running. The tool accepts homozygous unphased calls. Use literal A/C/G/T/N alleles. If provided, INFO/END must match the REF span. Resolve symbolic alleles, breakends and conflicting spans before running. The BCF reader scans the entire file without an index and creates a temporary GT projection for the selected chromosome. Allow space for this projection. Per-file limits include 1 GiB input, 8 GiB decoded, 100,000 samples, 1 million records and 100 million genotype cells. The same reader checks BCF output. Split large files by chromosome in advance and preserve both sample sets.
2. Put targets and their surrogate relatives in the family panel. The background must be unrelated to all targets. Java checks disjoint sample IDs. Verify kinship independently. The program joins positions shared by the panels, reports discarded position counts and rejects inconsistent alleles. If marker IDs disagree, the scaffold takes the background ID, as in the source executable. Review the warning and differing ID count. Keep the same samples when comparing runs because the transition rates depend on both panel sizes.
3. List one target per line, with no header. For example, `child01 G1=relativeA;relativeB G2=relativeC` uses two relatives on side 1 and one on side 2. A single `G1` or `G2` is also supported. Separate fields by whitespace. For two groups, always put G1 first. Use each relative once per target. Check group orientation across chromosomes. **G1 does not establish maternal origin.**
4. The map has a three-column header followed by increasing base positions, a rate column and nondecreasing genetic distances in centimorgans. Java interpolates the last column and warns about extrapolation. Confirm map units and coverage. The optional `--effective-size` defaults to 15,000.
5. Use a fresh private output directory. The tables contain identifiers and genotype information. Review `WARNINGS.md` and `analysis-status.json` before using results.

## Interpret the outputs

* `probabilities.tsv` reports per-site copying probabilities by target haplotype (0 or 1) and group. HOLE represents the unrelated panel. The implementation saves blocks of forward probabilities and recomputes their interiors during the reverse pass. The table retains single-precision values. Allow disk space for one row per target, site, haplotype and group.
* `segments.tsv` follows the [upstream state definitions](https://github.com/RJHFMSTR/THORIN/blob/b726e12994eff9d61c23be2dc68dcce1e85ee914/src/containers/haplotype_set.cpp). A preserves the current order and B swaps it. C and D contribute no phase. For an interior segment, the reported end position is the preceding marker but the length extends to the first marker of the next segment. The last segment ends at the last marker. The original D label uses accumulated evidence through a state transition. A single-group terminal D can display G2 even for a G1-only input. Treat UPD as a software code. It has no diagnostic interpretation here.
* `--scaffold-format vcf` (default) writes `scaffold.vcf`. Choose `bcf` for BGZF `scaffold.bcf` plus `scaffold.bcf.csi`, or `both` to keep all three files. Both formats contain GT for targets in group-file order. The output uses missing QUAL. The upstream binary writes zero for QUAL. To check a region, run `bcftools view -r 20:1000000-2000000 scaffold-20/scaffold.bcf`. A slash marks an unphased call. `scaffolded_samples.txt` lists eligible target IDs in sorted order. Review empty lists and use consistent grouping on all chromosomes before separate SHAPEIT5 refinement.

**SKIP3** indicates a missing required input. Restore the named file or skip the analysis. **FAIL2** indicates a failed check, such as mismatched alleles, incomplete genotypes, an invalid group or map, or an unsupported chromosome. Correct the input and rerun in a new directory. A successful run with no eligible targets still warrants review.

## Independent numerical check

Use [the verifier](thorin/verify.py) with Python 3.11 or newer, a C++17 compiler and an unmodified source checkout at the tag above. Preserve original file bytes. The verifier checks source hashes and compiles the original grouping, map, HMM, IBD and genotype-encoding methods with synthetic input and a capture function in place of BCF output.

```sh
python -I -B docs/literature/thorin/verify.py --java /path/to/java \
  --jar omicsmatic.jar --source /path/to/THORIN --out comparison.json
```

For each profile, all 25,214 probabilities agreed at float32 precision, all 18 segments agreed and all 5,403 target genotypes agreed across three synthetic families and 1,801 sites. The paper profile phased 1,764 calls. The pipeline profile phased 3,372. The fixture covers the exact 3 cM boundary, one- and two-group inputs and states A through D. The separate check below covers the Linux executable and file handling.

## Linux executable and index checks

**Single-group results depend on the executable.** The [released shell script](https://github.com/RJHFMSTR/THORIN/blob/b726e12994eff9d61c23be2dc68dcce1e85ee914/pipeline/step2_interchromosomal_phasing/src/thorin_scaffold.sh) names `bin/thorin_v1.2_static`. Its output differed from an executable built from the [same revision](https://github.com/RJHFMSTR/THORIN/tree/b726e12994eff9d61c23be2dc68dcce1e85ee914). Both report version 2.0 in the banner. Record the exact build or executable hash. Java follows the tagged source for both profiles. Check single-group results against the particular build your study requires before combining them. The bundled binary also lacks the source build's `--scaffold-cM` option.

| Baseline, pipeline profile | G1 and G2 segments | G1 only | G2 only | Phased GT calls |
| --- | ---: | ---: | ---: | ---: |
| Compiled source and Java | 9 | 4 | 5 | 3,372 |
| Bundled static binary | 9 | 60 | 82 | 4,029 |

Both executables printed identical copying probabilities on all four fixtures. Only the single-group segment tables differed. The static binary is fingerprinted in [executable.py](thorin/executable.py). This comparison does not identify the cause or establish which build generated the paper's results.

For the full comparison use the checked-out source at the revision above, a C++17 compiler, Boost, HTSlib, zlib and bcftools. On Ubuntu 24.04 we used GCC 13.3, Boost 1.83, HTSlib 1.19 and bcftools 1.19. From the THORIN source root, set the two absolute paths and use fresh output directories.

```sh
set -eu
OMICS=/absolute/path/to/OmicsMatic
JAR=/absolute/path/to/omicsmatic.jar
g++ -O3 -std=c++17 -Wno-ignored-attributes -Isrc $(find src -name '*.cpp' | sort) \
  -lboost_program_options -lboost_iostreams -lboost_filesystem -lhts -lz -lpthread -lm -o thorin-source
python3 -I -B "$OMICS/docs/literature/thorin/executable.py" all \
  --root synthetic --source ./thorin-source --static ./bin/thorin_v1.2_static \
  --java "$(command -v java)" --jar "$JAR" --output comparison
```

The verifier can also run in three steps. `reference` creates the indexed inputs and Linux results. `compare` runs the JAR on BCF and compressed VCF. `audit` uses bcftools to read Java's scaffolds and query their indexes. Review `reference.json`, `comparison.json` and `audit.json`.

Four panels exercise the 3 cM boundary at, just below and just above the cutoff, and a reordered 62-haplotype panel with a map plateau, extrapolation, changed effective size, unmatched positions, differing IDs and GT:DP fields. For the paper profile the verifier passes the next float above 3 to the source executable's inclusive cutoff. Each of eight panel/profile cases matched all 18 segments, 5,403 GT calls with phase, target order and target membership. All 25,214 probabilities per case agreed within the rounding error of the two-decimal output. Compressed VCF and BCF yielded identical Java tables and scaffold text. bcftools read all 14,408 Java BCF records and returned the expected records in 344 indexed interval queries.

These comparisons use synthetic data. Study participant data, parental-side assignment and downstream phasing remain outside the validation.
