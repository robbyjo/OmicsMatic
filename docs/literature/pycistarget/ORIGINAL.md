# Original human pycisTarget enrichment

`pycistarget original` runs the academic pycisTarget 1.0a2 package on local human genomic region sets. It calls the original `cisTargetDatabase`/`cisTarget.run_ctx` or `DEMDatabase`/`DEM.run`. These methods calculate enrichment and motif hits, add the release's human transcription-factor annotations, and derive database and query-region cistromes. The bundled launcher checks the installed method file hashes. [Original academic release](https://github.com/aertslab/pycistarget/tree/8cd78f110f4eeeb38d8f7006a1100a13d636d984)

The P008 epithelial and mesenchymal notebooks run both methods on topic and differential-accessibility region sets. Both use human hg38 SCREEN v10 clustered databases, `Direct_annot` and `Orthology_annot`. Their SCENIC+ wrapper runs all regions and a second analysis excluding promoters within 500 bp of transcript starts. The paper leaves the installed source revision and live BioMart release unspecified. [Epithelial and mesenchymal notebooks](https://github.com/ventolab/Human-ReproductiveTract-Development-Atlas/tree/6bf543f82433b792940b17acbe06b6acccdcf187/analyses_for_figures/figures_3_4_M%C3%BCllerian_Wolffian_regionalisation/TF_inference_scenicplus) [P008 methods](https://doi.org/10.1038/s41586-025-09875-2)

## Running an analysis

Supply a headered TSV with `collection`, `set`, `chrom`, `start` and `end`. The optional `collection` column defaults to `default`. Intervals use half-open BED coordinates. Pass `--collection` when the input contains several collections. `--target Topic1` selects a single foreground while retaining all other named sets in that collection as the DEM background candidates. Omit `--target` to run each set in turn. A new output directory is required.

```sh
java -jar omicsmatic.jar pycistarget original --method dem \
  --sets epithelium-topics.tsv --collection Topics --target Topic1 \
  --tss human-transcript-starts.tsv --region-mode all \
  --database hg38_screen_v10_clust.regions_vs_motifs.scores.feather \
  --annotations motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl \
  --python /path/to/private-venv/bin/python --out epithelial-dem

java -jar omicsmatic.jar pycistarget original --method cistarget \
  --sets epithelium-topics.tsv --collection Topics --target Topic1 \
  --tss human-transcript-starts.tsv --region-mode without-promoters \
  --database hg38_screen_v10_clust.regions_vs_motifs.rankings.feather \
  --annotations motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl \
  --python /path/to/private-venv/bin/python --out epithelial-distal-cistarget
```

Provide a score Feather for DEM or a ranking Feather for cisTarget. cisTarget normalizes against the size of the entire database. A Feather containing only a few study intervals changes this denominator. The supplied annotation file is a human v10nr_clust table in the upstream format. The launcher passes both direct and orthology annotation classes, motif similarity FDR 0.001 and orthologous identity threshold 0.0.

For P008 promoter handling, supply a headered `chrom,tss` TSV with one human protein-coding transcript start per row. Use tab delimiters. `tss` is the unshifted BioMart transcription_start_site value. The wrapper places a half-open interval at [TSS−500, TSS+500). The all-regions DEM uses those sites to match the foreground promoter fraction when sampling background. `--region-mode without-promoters` first excludes overlapping query regions and then runs the unbalanced background selector. [Historical wrapper, lines 134–155](https://github.com/aertslab/scenicplus/blob/86fa25e6819919e2a824c14f7fd0d6e01e257ae9/src/scenicplus/wrappers/run_pycistarget.py#L134-L155)

| Method | Settings applied |
|---|---|
| cisTarget | Recovery AUC fraction 0.005, NES ≥3.0, maximum rank fraction 0.05 |
| DEM | Adjusted p ≤0.05, log2 fold change ≥0.5, mean foreground ≥0, foreground motif hits with scores >3 |
| Region mapping | More than 0.4 of either query interval or database interval must overlap |
| Background selection | Other named sets in the same collection, exact shared query names removed, default maximum 500, source random seed 555, Python hash seed 0 |

**Background warning.** The original 1.0a2 unbalanced selector shuffles eligible background names and evaluates a slice without assigning it. It can return more than `--max-background`. This applies when transcript starts are omitted and in promoter-exclusion runs. The launcher surfaces this in `WARNINGS.md` and records every effective region. With matched promoters the original assigns the selected slices. Mapping can give more than one database interval per sampled query and can map separate queries to a shared database interval. [Pinned DEM source](https://github.com/aertslab/pycistarget/blob/8cd78f110f4eeeb38d8f7006a1100a13d636d984/src/pycistarget/motif_enrichment_dem.py)

## Runtime, results and recovery

Obtain pycisTarget and any academic database under the rights applicable to your institution. The JAR contains the independently authored launcher. Within an eligible private environment with Python 3.11, the following package set worked on Linux.

```sh
python3.11 -m venv private-pycistarget
. private-pycistarget/bin/activate
python -m pip install 'numpy==1.26.4' 'pandas==1.5.3' 'scipy==1.11.4' \
  'pyarrow==15.0.2' 'numba==0.59.1' 'pyranges==0.0.111' 'scikit-learn==1.3.2' \
  'h5py==3.10.0' 'ctxcore==0.2.0' 'setuptools<81' attrs
python -m pip install \
  'pycistarget @ git+https://github.com/aertslab/pycistarget.git@8cd78f110f4eeeb38d8f7006a1100a13d636d984'
```

The SCENIC+ project identifies pycisTarget and its cisTarget databases under the suite's academic terms. Each user supplies their own eligible installation and authorized local assets. [pycisTarget license](https://github.com/aertslab/pycistarget/blob/8cd78f110f4eeeb38d8f7006a1100a13d636d984/LICENSE.txt) [SCENIC+ suite license scope](https://github.com/aertslab/scenicplus#license)

- `summary.tsv` records foreground/background query counts, mapping row counts and enriched motifs per target.
- `effective-regions.tsv` gives the original selected query coordinates. `mapping.tsv` gives original `Target` → `Query` pairs, meaning study query → reference interval.
- `enrichment.tsv` contains motif statistics, direct and orthology annotations and hit counts. `motif-hits.tsv` and `cistromes.tsv` give the individual database or region-set memberships.
- `runtime.json` identifies the source fingerprints, dependencies, seeds and cisTarget database denominator. `original.log` and `status.tsv` retain diagnostics.
- **SKIP3** means a required input, interpreter or compatible private package is unavailable. Supply the indicated path or rebuild the private environment and run with a fresh output directory. **FAIL2** means invalid inputs or an original analysis failure. Consult `WARNINGS.md` and `original.log` for the specific cause. Successful zero-enrichment sets produce header-only scientific tables and a warning.

## P008 donor-derived topic comparison

The final application ran Topic1 with all 5,876 SCREEN motifs in each tissue, using both the complete foreground and the promoter-excluded foreground. Each of the eight runs matched a separate invocation of the original source on all numerical enrichment fields, direct and orthology annotations, mapped pairs, individual motif-hit regions and cistrome memberships.

| Donor-derived tissue | Foreground | Foreground queries | DEM background queries | Enriched DEM motifs | Enriched cisTarget motifs |
|---|---|---:|---:|---:|---:|
| Epithelium | All regions | 4,402 | 500 | 20 | 111 |
| Epithelium | Promoters excluded | 3,391 | 26,194 | 4 | 65 |
| Mesenchyme | All regions | 3,542 | 500 | 0 | 116 |
| Mesenchyme | Promoters excluded | 2,100 | 33,447 | 0 | 99 |

The two mesenchymal DEM runs produced their original empty enrichment tables and displayed the zero-enrichment warning. The promoter-excluded DEM rows retain the original package’s unbalanced background behavior. The study controls used Ensembl GRCh38 release 113 transcript starts. Each cisTarget run checked every requested database column against byte-verified source ranges before analysis and retained the full 1,837,304-region normalization universe. The study effects refer to the reconstructed donor-derived Topic1 region sets. The original publication did not specify its live BioMart release or its exact pycisTarget software revision.

The eight human cases used the recorded science JAR. A subsequent native-DEM correction left the original adapter class and worker byte-identical. Independent positive controls for both original methods also passed on the corrected JAR.

Study qualification and independent numerical controls are recorded in [ORIGINAL-VALIDATION.json](ORIGINAL-VALIDATION.json).
