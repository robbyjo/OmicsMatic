# P154 · Writing DeepRVAT gene scores as BGEN pseudovariants

P154 used Python `bgen` to write one pseudovariant per gene before testing associations with REGENIE. It is the only direct use of this writer in the 250-paper collection. P106, P136 and P191 describe BGEN-formatted data. P154 names `bgen` 1.6.1 in the paper and its reporting summary. The paper’s code archive pins 1.6.3 in its environment. We tested both editions and 1.11.0. [Nature Genetics Methods](https://doi.org/10.1038/s41588-024-01919-z) · [Corpus source audit](SOURCE-ROLES.json) · [Author software deposit](https://doi.org/10.5281/zenodo.12742874)

## What the authors wrote

Each gene has one score ψ per participant, or one score per repeat before averaging. Both authenticated author converters use an unphased, diploid, 16-bit Layout 2 BGEN record with artificial alleles A and C. In the BGEN allele order, AA, AC and CC receive probabilities **ψ, 0 and 1 − ψ**. The expected A count is therefore **2ψ** and the expected C count is **2(1 − ψ)** before quantization. The converter can select one repeat or take its arithmetic mean across all repeats. It performs no additional score scaling. The source’s BGEN sample list and Oxford SAMPLE rows preserve the burden array's sample order. [Original code](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/deeprvat/deeprvat/associate.py#L293-L472) · [Native workflow](NATIVE.md)

The source keeps the input gene order. It looks up each internal gene ID in the metadata Parquet, then selects the protein-coding GTF gene with that Ensembl ID. It writes `pseudovariant_gene_<Ensembl ID>` in both BGEN identifier fields and keeps the chromosome string from the GTF. The position is **gene length** computed as PyRanges End minus Start. For example, APOC3 spans 116829706–116833072 in the 1-based GENCODE v38 GTF, so the written position is 3367. Although the source comment mentions a midpoint, the executable expression gives 3367. Use the gene annotation to recover an actual locus. [GENCODE v38](https://www.gencodegenes.org/human/release_38.html) · [Measured source coordinates](STUDY-INPUTS.json)

**Which allele is tested matters.** Both original workflow snapshots run REGENIE step 2 with `--ref-first`. The paper-deposit Snakefile also selects `--average-repeats`. Gene-score dosage, the REGENIE-reported effect allele, and a regression coefficient’s sign must be interpreted together. The independent REGENIE benchmark checks both orientations and records the effect of explicitly setting its INFO option. [Downstream validation and commands](ZARR.md)

## Which historical inputs are available

The paper reports 469,382 UK Biobank participants for the all-ancestry analysis. Their gene scores, exposures and outcome records require an approved UK Biobank application. The complete paper-cited software ZIP contains no released participant burden matrix. Public data include model checkpoints, the code’s randomly generated example and association summaries. Earlier checks reconciled all 1,153 significant gene–trait results with Supplementary Table 9. None of those summaries identifies the sample-by-gene scores used to create the historical BGEN. Researchers seeking the exact historical BGEN need authorized burden arrays, gene/sample axes, the GTF and the corresponding source edition. [Study data availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525182/) · [Released association summaries](https://doi.org/10.5281/zenodo.12736824) · [Previously verified discovery results](../deeprvat/STUDIES.md) · [Prior input audit](../deeprvat/STUDIES-ELIGIBILITY.json)

The July paper deposit and September v1.0.0 implementation read different layouts. July loads `burdens.zarr`, `genes.npy`, `sample_ids.zarr`, `x.zarr` and `y.zarr` from a single directory, with the same participant order throughout. Its workflow writes BGEN and sample metadata in separate rules. The packaged July route can emit the Oxford sample file with the original function. Pass the shared directory to `--xy` and point the burden, gene and sample switches to its members. Select `--repeat mean` or a nonnegative repeat index. The September function reads phenotype and covariate arrays from `--xy` and separately loads the burden sample IDs. Our September control reversed all phenotype-side IDs and verified that the original BGEN and SAMPLE still use burden order while the phenotype/covariate files use the other order. [Source-edition guide](ZARR.md) · [Direct writer and companion checks](../../../tools/literature/bgen_python/study_original.py)

The later v1.0.0 repository includes an expected chunk-combination result. The two 500-row input chunks reproduced all sample IDs and all scores in order. The result contains **1,000 samples, 269 columns and six score arrays**. It supplies the scores and sample labels but omits the gene axis, checkpoint identities and inference provenance. We used explicit column placeholders for this numerical check. The historical writer and an independent binary decoder checked every value in each repeat and the mean, **1,883,000 probability triplets**. Across the six individual repeats, 494 positive values quantized to zero and 202 values below one quantized to one. The mean panel contained 171,760 distinct incoming scores and 17,980 encoded levels. These results quantify what the 16-bit writer preserves. The authors describe their separate software training example as randomly generated. [Test that uses the expected array](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/tests/deeprvat/test_associate.py) · [Example provenance](https://deeprvat.readthedocs.io/en/latest/quickstart.html) · [Fixture results](STUDY-FIXTURE.json)

## Measured human-genotype benchmark

We selected eight genes for a public reference-panel encoding benchmark and then looked up their published P154 discoveries. Seven have significant results in the all-ancestry Supplementary Table 9, covering 53 of its 1,153 rows. TTR has no positive row in that table. The observed genotypes come from 3,202 individuals in the IGSR high-coverage phased release dated 2022-04-22. No UK Biobank participant data were used. [Public high-coverage panel](https://www.internationalgenome.org/data-portal/data-collection/30x-grch38) · [Physical worksheet rows](STUDY-SUPPLEMENT.json)

For each gene we retained complete, diploid, biallelic SNVs within 300 bases of a HAVANA exon belonging to a protein-coding gene in GENCODE v38. The panel supplies an unspecified FILTER marker in its filtered release. We accepted that marker and PASS, and required alternate allele frequency above zero and below 0.001. Alternate counts and observed chromosome counts were checked against the released VCF fields. In total there were **800 eligible SNVs, 2,307 alternate copies and 2,021 nonzero participant–gene cells**. For the two control arrays we calculated the normalized minor-allele count, first with Beta(1,25) frequency weights and then with equal weights. Each score divides the weighted participant count by twice the sum of weights across eligible sites of the gene. The third panel is their arithmetic mean. These are observed-genotype controls for serialization. Assessing DeepRVAT biological predictions requires the full 34-annotation input and trained ensemble. [Source files, per-gene counts and range checksums](STUDY-INPUTS.json) · [Reusable aggregate reference](STUDY-REFERENCES.json)

| Gene | Eligible SNVs | Carriers in the 3,202-person panel | P154 Table 9 rows |
| --- | ---: | ---: | ---: |
| APOC3 | 49 | 143 | 5 |
| LDLR | 232 | 579 | 13 |
| PCSK9 | 166 | 389 | 7 |
| LPL | 162 | 391 | 5 |
| ANGPTL3 | 63 | 174 | 11 |
| TTR | 55 | 145 | 0 |
| MC4R | 26 | 75 | 2 |
| HBB | 47 | 125 | 10 |

The two source snapshots, three original library editions and three score panels yielded **18 direct files and 461,088 checked probability triplets**. A binary Layout 2 decoder and the metadata-aware bgen 1.11.0 reader checked sample order, gene order, both IDs, chromosome, gene-length position, allele order, ploidy and both dosages. All three writer editions generated the same 16-bit integer matrices. Versions 1.6.1 and 1.6.3 also emitted identical BGEN file bytes. The modern release produced different file bytes with the same numeric values. All observed scores rounded to the nearest 1/65,535 grid step. Maximum absolute A-dosage error across panels was 0.000015255. [Direct results including every gene](STUDY-DIRECT.json)

The final package ran 15 comparisons on these measured inputs. Three native wide-table runs, nine original Python writer runs and three runs through the July Zarr converter reproduced all **384,240 probability triplets** on the 16-bit grid and every ordered Oxford SAMPLE row. The three July runs used bgen 1.6.1. The nine Python adapter runs used 1.6.1, 1.6.3 and 1.11.0. Each comparison used the direct release results for the same score panel. [Final package and per-gene outcomes](STUDY-FINAL-PACKAGE.json) · [Previous package comparison](STUDY-PACKAGE.json)

## Reproduce the control

Use the environment and command installation instructions in the Zarr guide. The data preparation script additionally needs tabix on PATH and uses the GENCODE SHA-256 recorded in the reference manifest. Run in private scratch space. The cloud reference holds only gene annotations, aggregate allele counts and source information. Its generation-specific restore instructions permit direct inspection of those public tables. Local preparation retains each source sample order to test serialization. [Environment setup](ZARR.md) · [Archive and restore](STUDY-REFERENCES.json) · [Preparation](../../../tools/literature/bgen_python/study_inputs.py) · [Data checks](../../../tools/literature/bgen_python/study_validate.py)

```bash
set -eu
: "${WORK:?private work directory}" "${PREP_PY:?Python with NumPy, pandas, pyarrow and Zarr 2}"
src="$PWD/tools/literature/bgen_python"
curl -fL --retry 3 https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/gencode.v38.annotation.gtf.gz -o "$WORK/gencode.v38.annotation.gtf.gz"
"$PREP_PY" "$src/study_inputs.py" --gtf "$WORK/gencode.v38.annotation.gtf.gz" --out "$WORK/measured"
# The authenticated July and September associate.py files are described in ZARR.md.
# WRITER_PY needs the original dependency set for the selected bgen edition.
: "${WRITER_PY:?}" "${JULY_SOURCE:?}" "${SEPTEMBER_SOURCE:?}" "${EDITION:?}"
"$WRITER_PY" "$src/study_original.py" --control "$WORK/measured" --source "$JULY_SOURCE" --snapshot july --out "$WORK/original-july-$EDITION"
"$WRITER_PY" "$src/study_original.py" --control "$WORK/measured" --source "$SEPTEMBER_SOURCE" --snapshot september --out "$WORK/original-september-$EDITION"
```

For the complete package comparison, first run the two original-source commands for each edition in its matching Python environment. The comparison interpreter needs Python bgen 1.11.0 and NumPy. Each original writer environment under `BGEN_LIBS` must be named `v1.6.1`, `v1.6.3` or `v1.11.0`. Set `JULY_PY` to the full historical converter environment with bgen 1.6.1. [Comparison driver](../../../tools/literature/bgen_python/study_package.py) · [Original writer installation](ORIGINAL.md)

```bash
: "${READER_PY:?}" "${JULY_PY:?}" "${BGEN_LIBS:?}" "${JAR:?}"
"$READER_PY" "$src/study_package.py" --jar "$JAR" \
  --jar-sha256 6f7bd5d5d8ab242686694a81e2b653216a4c03e83b38e55ba729153de9444e49 \
  --control "$WORK/measured" --original-root "$WORK" --july-source "$JULY_SOURCE" \
  --july-python "$JULY_PY" --library-root "$BGEN_LIBS" --out "$WORK/packaged"
```
