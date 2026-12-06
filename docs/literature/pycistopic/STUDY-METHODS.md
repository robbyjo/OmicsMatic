# pycisTopic study methods

## P008 reproductive tract atlas

Lorenzi and colleagues grouped scATAC fragments by cell type, called MACS2 peaks, built consensus regions and fitted latent Dirichlet allocation models. They combined binarized topic regions and differentially accessible regions for downstream motif analysis. The released Müllerian epithelium and mesenchyme notebooks specify separate analyses. [Paper](https://doi.org/10.1038/s41586-025-09875-2) · [Original analysis notebooks](https://github.com/ventolab/Human-ReproductiveTract-Development-Atlas/tree/6bf543f82433b792940b17acbe06b6acccdcf187/analyses_for_figures/figures_3_4_M%C3%BCllerian_Wolffian_regionalisation/TF_inference_scenicplus) · [Cell annotations](https://github.com/ventolab/Human-ReproductiveTract-Development-Atlas/tree/6bf543f82433b792940b17acbe06b6acccdcf187/preprocessing/scatacseq) · [Original ATAC data, E-MTAB-15479](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-15479)

| Notebook setting | Epithelium | Mesenchyme |
| --- | ---: | ---: |
| Minimum cell-label transfer score | 0.5 | 0.5 |
| Maximum cells per group before donor exclusions | 1,000 | 1,500 |
| Candidate topic counts | Even counts from 2 to 50 | Even counts from 2 to 50 |
| Selected topic count | 18 | 24 |
| MALLET iterations / seed | 150 / 555 | 150 / 555 |
| MALLET CPUs | 20 | 24 |
| Alpha / eta | 50 / 0.1 | 50 / 0.1 |
| Regional membership | Otsu | Otsu |
| Cellular membership | Li, 100 bins | Li, 100 bins |

Both notebooks enable per-topic alpha and leave per-topic eta disabled. The regional Otsu call passes `ntop=3000`. The peak-calling code uses cell-type pseudobulks, BEDPE, `hs` genome size, shift 73, extension 146, `keep_dup=all`, and q-value 0.05. It builds consensus regions with a 250-base half-width and the hg38 v2 blacklist.

The authors adapt UCSC hg38 chromosome-size names to the fragment reference before writing pseudobulk coverage. They replace lowercase `v` with `.` and use the second underscore-delimited component when one exists. For example, `chr14_GL000009v2_random` becomes `GL000009.2`. Apply the notebook transformation to the chromosome-size table when using those fragment files. [Original notebooks](https://github.com/ventolab/Human-ReproductiveTract-Development-Atlas/tree/6bf543f82433b792940b17acbe06b6acccdcf187/analyses_for_figures/figures_3_4_M%C3%BCllerian_Wolffian_regionalisation/TF_inference_scenicplus)

**Historical replay requires the original cross-donor barcode draws and fitted model outputs.** The notebooks apply Python random sampling across donors, then exclude particular samples. They refer to locally stored model and membership files. To compare with the historical analysis, supply those files and their ordered inputs. A newly assembled donor or cell-type cohort answers a different reproducibility question.

## P094 facial development atlas

Erickson and colleagues built ATAC metacells using SEACells 0.3.3, with a target of 75 cells per metacell and 15 initial eigenvalues. The paper reports pycisTopic 2.0a0 object creation, topic modeling and binarization, candidate enhancer identification, and `find_diff_features`. The tagged author code is archived at Zenodo. The Dryad release describes sample-level Cell Ranger ARC feature matrices, fragments and their indices. The authors' portal lists RNA and spatial expression views. [Paper](https://doi.org/10.1038/s41588-026-02748-y) · [Code archive](https://doi.org/10.5281/zenodo.21825224) · [Tagged source](https://github.com/AlekErickson/human_face_development/tree/v1.0.1) · [Study data](https://doi.org/10.5061/dryad.7m0cfxq8t) · [Authors' portal](https://adameykolab.hifo.meduniwien.ac.at/cellxgene_public/)

**The located public releases do not identify the authors' ordered metacell matrix, selected topic count, fitted topic weights or binarized memberships.** Obtain those artifacts to compare historical topic assignments. The supplemental workbook instead reports linked peaks and genes in Table 2, with the CAGE interval source in Table 7. The study driver can compare those separate annotation tables using their published coordinate columns. [Publisher workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649600.1/41588_2026_2748_MOESM4_ESM.xlsx)

## Reproduce a comparison in a private workspace

Obtain an authorized study archive from E-MTAB-15479 and the matching public annotation file. Set `sample` to the source library name. The library check reads both original peak-matrix encodings, compares every named row and column, and checks the reported source dimensions. The selector emits the eligible labels for each tissue. For a historical study design, apply the notebook's sample exclusions and original cross-donor sampling procedure before peak calling.

```sh
scripts=tools/literature/pycistopic
python -B "$scripts/study_library.py" --archive "$archive" --metadata "$annotations" \
  --sample "$sample" --output "$study_dir/library.json"
python -B "$scripts/study_select.py" "$annotations" "$study_dir/selected" --sample "$sample"
```

After generating a private tissue matrix, set `tissue_dir` to the directory containing `matrix.mtx`, `regions.tsv` and `cells.tsv`. The comparison uses a single MALLET worker for deterministic source correlation. It computes model metrics, compares each ordered probability matrix, and checks feature identity and scores for both threshold methods. The original package and adapter need separate fresh outputs. [Original software](ORIGINAL.md) · [Workflow interface](WORKFLOW.md)

```sh
"$python" -B "$scripts/study_model.py" original --matrix "$tissue_dir/matrix.mtx" \
  --regions "$tissue_dir/regions.tsv" --cells "$tissue_dir/cells.tsv" --topics "$topics" \
  --mallet "$mallet" --out "$study_dir/direct"
"$python" -B "$scripts/study_model.py" run --matrix "$tissue_dir/matrix.mtx" \
  --regions "$tissue_dir/regions.tsv" --cells "$tissue_dir/cells.tsv" --topics "$topics" \
  --mallet "$mallet" --python "$python" --java "$omicsmatic_java" --jar "$jar" --out "$study_dir/adapter"
"$python" -B "$scripts/study_model.py" compare --matrix "$tissue_dir/matrix.mtx" \
  --regions "$tissue_dir/regions.tsv" --cells "$tissue_dir/cells.tsv" --topics "$topics" --jar "$jar" \
  --direct "$study_dir/direct" --run "$study_dir/adapter" --output "$study_dir/comparison.json"
```
