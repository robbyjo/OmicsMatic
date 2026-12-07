# Classifying human mitochondrial haplotypes with HaploGrep 2

`haplogrep classify-original` runs one of three byte-verified original applications on a local human mitochondrial HSD, VCF or FASTA file. The output is the original tab-delimited report. Choose the release and PhyloTree build explicitly when comparing published lineages. P045's reporting summary identifies **2.1.16 with Build 17**. P071 identifies HaploGrep 2 with Build 17 and leaves the patch version unspecified.

```sh
# P045's reported software and phylogeny, using your local human mtDNA file
java -jar omicsmatic.jar haplogrep classify-original --input human-mt.fasta \
  --format fasta --release 2.1.16 --phylotree 17 --out results-216

# Retain the ten highest-scoring lineages and the evidence fields for each
java -jar omicsmatic.jar haplogrep classify-original --input human-mt.vcf.gz \
  --format vcf --release 2.4.0 --phylotree 17 --hits 10 --extend-report true --out results-240

# Covered regions are taken from the input HSD
java -jar omicsmatic.jar haplogrep classify-original --input samples.hsd \
  --format hsd --release 2.1.25 --metric hamming --out results-2125
```

## Install an original release

The default installation path is `~/.local/opt/omicsmatic/haplogrep2/VERSION/haplogrep.jar`. To use another location, pass `--haplogrep-jar FILE` or set `HAPLOGREP2_JAR`. The launcher checks the complete JAR SHA-256 against the selected release before execution. It uses the Java executable that ran OmicsMatic unless you supply `--java FILE`. FASTA alignment uses the original JAR's bundled native library. The verified Linux run used x86-64. Windows users can run HSD and VCF locally, or run FASTA on a supported x86-64 Linux host.

| Release | Official asset | Complete JAR SHA-256 |
|---|---|---|
| 2.1.16 | [haplogrep-2.1.16.jar](https://github.com/seppinho/haplogrep-cmd/releases/download/v2.1.16/haplogrep-2.1.16.jar) | `424d17c0e6e9ab4348d06293053a7edfacd24a606790b8badd1391408c48998e` |
| 2.1.25 | [haplogrep-2.1.25.jar](https://github.com/seppinho/haplogrep-cmd/releases/download/2.1.25/haplogrep-2.1.25.jar) | `0197ab269bb1cb12cf033c05c8770900b73cc400a3c93573049641d7e5153ad1` |
| 2.4.0 | [haplogrep.zip](https://github.com/seppinho/haplogrep-cmd/releases/download/v2.4.0/haplogrep.zip), member `haplogrep.jar` | `f11bddf6f2ca792663f82b84268a19bf071c07d64b41a4a4eda2cb2099f1326b` |

For 2.4.0 the full ZIP SHA-256 is `22b8d4609ef7aa3a42dc7e2f3baab5278c3e58ed6b300e85ff4f9234b607e82e`. These commands restore an installation into a new directory:

```sh
release=2.4.0
dest="$HOME/.local/opt/omicsmatic/haplogrep2/$release"
mkdir -p "$(dirname "$dest")" && mkdir "$dest" && cd "$dest" || exit 1
curl -fL -o haplogrep.zip https://github.com/seppinho/haplogrep-cmd/releases/download/v2.4.0/haplogrep.zip
echo '22b8d4609ef7aa3a42dc7e2f3baab5278c3e58ed6b300e85ff4f9234b607e82e  haplogrep.zip' | sha256sum -c - &&
  unzip -p haplogrep.zip haplogrep.jar > haplogrep.jar &&
  echo 'f11bddf6f2ca792663f82b84268a19bf071c07d64b41a4a4eda2cb2099f1326b  haplogrep.jar' | sha256sum -c -
```

For either 2.1 release save the corresponding official JAR directly as `haplogrep.jar` and check its digest above. Keep the upstream MIT notice and the accompanying package and reference credits. [HaploGrep 2 publication](https://doi.org/10.1093/nar/gkw233) · [Original software and licence](https://github.com/seppinho/haplogrep-cmd) · [2.4.0 release notes](https://github.com/seppinho/haplogrep-cmd/releases/tag/v2.4.0)

## Choose the input and settings

| Setting | Effect |
|---|---|
| `--phylotree BUILD` | 2.1.16 and 2.1.25 default to `17`. 2.4.0 defaults to `17_FU1`, the forensic update. Use `--phylotree 17` for the unmodified Build 17 used in P045 and P071. The application must contain both the tree and its corresponding weights. |
| `--rsrs true` | Selects RSRS tree/weight resources. The default is rCRS. Build 17 supplies both references in all three releases. The 2.4.0 `17_FU1` distribution supplies rCRS only. Check the reference used to create the input variant profile. |
| `--metric kulczynski\|hamming\|jaccard` | Selects the original distance ranker. Default is Kulczynski. The historical command dispatchers substitute Kulczynski for unrecognized names, including `kimura`. The adapter rejects those names. |
| `--hits N` | 2.1.25 and 2.4.0 return up to N ranked hypotheses per sample, default one. 2.1.16 returns exactly its best hit and accepts only one as the requested count. |
| `--extend-report true` | Adds the original missing, found and remaining polymorphisms, the amino-acid-change field and the input profile. |
| `--chip true` | For VCF genotype-array data, the original limits the known range to sites represented in the input. This changes the evidence used to assign a lineage. |
| `--mt-contig NAME` | Declares the exact single mitochondrial contig for a VCF using a custom identifier. Standard names such as MT, chrM, rCRS and NC_012920.1 are recognized automatically. Positions must be 1–16,569. |
| `--het-level X` | 2.4.0 VCF heteroplasmy threshold, from 0 to 1. Omitting it leaves the upstream default of 0.9. |
| `--fix-nomenclature true` | 2.1.25 FASTA option to enable the original nomenclature correction. 2.1.16 has no corresponding switch. |
| `--skip-alignment-rules true` | 2.4.0 FASTA option to disable the release's normally enabled alignment rules. |
| `--timeout-seconds N` | Optional positive wall-clock limit for the upstream process. Omitting the option leaves the runtime uncapped. |

Input files can be plain or gzip-compressed. VCF input must contain one mitochondrial contig and a named genotype column for every sample. In HSD, provide tab-separated sample ID, covered range, haplogroup placeholder or label, and the observed polymorphisms. The original treats its first line containing `range` as a header. An explicit header protects a first sample whose identifier contains that word. FASTA supports multiple records. The original takes each identifier up to the first whitespace and replaces literal pipes with underscores. The adapter checks the resulting identifiers for collisions before launch.

## Read the classification

Read columns by header. In 2.1.16 `Overall_Rank` is the scalar classification quality. For example, the original H100 Build 17 control returns H100 with `Overall_Rank=0.8351`. In 2.1.25 and 2.4.0 `Rank` is the integer position in each sample's list and `Quality` is the scalar score. Interpret the score in the selected metric’s units. The original 2.4.0 Hamming run on the 1,074-sample Phase 1 VCF reached 174.6. Even Kulczynski exceeded one for 8 of 1,074 samples (maximum 1.0102), as did Jaccard for 7 (maximum 1.0205), using original Build 17. Only the explicit ordinal rank in the newer releases expresses the hypothesis order directly. Treating all scores as probabilities, or imposing a common [0, 1] range, would discard legitimate results. Reference build and covered bases also affect the scores. Extended fields retain their original spelling, order and quoting.

A successful output contains `classifications.tsv`, `runtime.log`, `analysis-status.json` and the run manifest. The manifest records the actual release and input digests, tree, reference, metric and classified sample/row counts. Every input sample must appear exactly once at each returned rank starting at one. Read `WARNINGS.md` when present for original warnings, truncated rank lists or a nonfinite quality. A nonfinite quality makes that particular assignment unreportable.

Exit 3 identifies missing data or a missing, incompatible or incorrect runtime. Restore the selected release and retry in a new output directory. Exit 2 identifies an invalid option/input, an upstream failure, or an incomplete report. For example, a FASTA containing only unknown bases can make the original process exit zero without producing a report. The adapter checks the completion marker and report independently before publishing a classification. The original file, runtime JAR and any preexisting output directory remain intact. Original console text and report data may carry sample identifiers, so use an output location appropriate for the input.
