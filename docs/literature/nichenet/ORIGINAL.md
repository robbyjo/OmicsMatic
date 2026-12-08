# Original NicheNet R workflow

`nichenet original` runs three functions from the installed `nichenetr` R package. The ligand activity test evaluates how well a ligand's prior regulatory potentials distinguish a supplied receiver gene set from background genes. The target and receptor tables report weights from the selected prior networks. The expression data determine the candidate lists and response; the returned regulatory potentials come from the model. These comparisons describe associations among the inputs. The P005 study did not identify a package revision. The verified reference implementation is release 2.2.0, commit `f9906f3a51ddc09405a04ece9de375688e03facb`. The package declares GPL-3. [Upstream release](https://github.com/saeyslab/nichenetr/tree/f9906f3a51ddc09405a04ece9de375688e03facb) · [Human and mouse prior models, CC BY 4.0](https://zenodo.org/records/7074291)

## Run the original functions

```sh
java -jar omicsmatic-0.4.1.jar nichenet original \
  --model ligand_target_matrix_nsga2r_final.rds \
  --geneset receiver-program.txt --background receiver-expressed.txt \
  --ligands candidates.txt --receptors receiver-receptors.txt \
  --lr-network lr_network_human_21122021.rds \
  --weighted-lr weighted_networks_nsga2r_final.rds \
  --rank-by aupr_corrected --top-ligands 15 --top-targets 250 \
  --out ligand-results
```

Supply one case-sensitive symbol per line in each list. Model rows are target genes and columns are ligands. A numeric wide TSV, optionally gzipped, can replace the model RDS. Its first column has the header `target`, `gene`, or an empty header. The optional receptor calculation needs all three receptor switches. Its edge table has `from` and `to` columns. The weights table adds `weight`. The R worker also accepts an original weighted-network RDS with an `lr_sig` member. Species and gene nomenclature must agree across the lists and models.

- `predict_ligand_activities(single=TRUE)` produces AUROC, AUPR, prevalence-corrected AUPR and Pearson correlation. Choose any of these four measures for ranking. The default is corrected AUPR. All ligands tied at the requested rank boundary qualify. Omitting `--top-ligands` keeps all candidates. The worker preserves repeated gene-set and background observations and reports that they affect the evaluation weights.
- `get_weighted_ligand_target_links` uses the full model target column to determine the requested top-target threshold, then intersects with the response gene set. The default is 250. A ligand can have several targets tied at that threshold or no qualifying target. In the latter case the original output includes a missing target and weight.
- `get_weighted_ligand_receptor_links` intersects expressed receptor edges with the weighted network. A header-only receptor table records a valid empty intersection. The `original.rds` file retains the original R outputs and selected ligands.

`activities.tsv`, `target-links.tsv` and optional `receptor-links.tsv` contain the numerical results. `runtime.tsv` records dimensions, status counts and package versions. `WARNINGS.md` records missing model symbols, undefined metrics, repeated response observations and empty link results. A constant predictor produced both upstream warnings and an undefined Pearson coefficient in the verified test. A missing interpreter, package or input produces exit code 3 with a recovery instruction. Incompatible model dimensions, unidentifiable response classes, duplicate candidates and invalid scores produce exit code 2. For R failures, `caller.log` remains in the result directory.

## Installation and restoration

The qualified installation used Ubuntu, R 4.6.2 and a user library at `$HOME/.local/opt/omicsmatic/nichenet/2.2.0/R-library`. Supply a different directory through `--r-library`. Use `--rscript` to select a specific R executable. The runtime receipt lists the exact tagged source artifact, all 153 loaded namespace versions and the 85 dependency archives installed into the feature library. The qualified installation used 84 compiled distributions and built `ggiraph` from source. [Runtime lock](ORIGINAL-RUNTIME.json) · [Generation-pinned source and reference restore commands](ORIGINAL-REFERENCES.json)

```sh
python3 tools/literature/nichenet/original_restore.py \
  docs/literature/nichenet/ORIGINAL-RUNTIME.json ./archive-cache --check-only
python3 tools/literature/nichenet/original_restore.py \
  docs/literature/nichenet/ORIGINAL-RUNTIME.json ./archive-cache --library ./R-library
```

Run the restore command from the repository root. With the example destination, add `--r-library ./R-library` to the original analysis command. The default private installation is `$HOME/.local/opt/omicsmatic/nichenet/2.2.0/R-library`.

The first command verifies the official package and all 85 exact dependencies. The second installs them into an empty directory on a compatible host, compiles the source dependency, installs the tagged NicheNet package and checks the resulting namespaces. The source installation used the system's existing base and shared R packages. Match those versions against the runtime lock, along with the Linux R build and platform libraries. [Original installation script](../../../tools/literature/nichenet/original_install.py)

## Healthy-donor comparison

The independent comparison used 2,638 annotated peripheral blood cells and 11,505 measured genes from the public PBMC3k data. One contrast used B-cell sender expression, a CD14+ monocyte receiver and FCGR3A+ monocytes for comparison. The other used CD14+ monocyte sender expression, a CD4 T-cell receiver and CD8 T cells for comparison. A gene qualified as expressed when detected in at least 10% of cells in its group. Each receiver program comprised the 150 genes with the greatest positive mean log-normalized expression difference among receiver-expressed genes. These are descriptive cell-type contrasts within one donor. [Public PBMC3k processed data](https://doi.org/10.6084/m9.figshare.22577536) · [Input preparation](../../../tools/literature/nichenet/original_inputs.py)

Four direct R profiles used the full deposited model with 33,354 targets and 1,226 ligands. The two cell contrasts yielded 41 and 35 candidate ligands. Each profile was repeated through the packaged command using the complete RDS files and a 51-ligand union TSV retaining every target. The eight comparisons covered all four ranking measures, target and receptor weights, and selection order. All 2,708 numerical fields agreed at exported precision across 304 activity rows and the accompanying link tables. All four RDS runs returned identical complete R objects. TSV runs preserved the activity, target and selected-ligand objects and all receptor values. Their receptor data frames have different R class and column-name attributes from the deposited network tibbles. [Direct R calculations](../../../tools/literature/nichenet/original_direct.R) · [Comparisons](ORIGINAL-COMPARISON.json) · [Twelve diagnostic profiles](ORIGINAL-DIAGNOSTICS.json)

The three full prior models and the official GPL archive have generation-specific recovery commands and complete SHA-256 readbacks. The 110-member archive containing the observed expression data and derived scientific tables was independently reread on the authorized Linux host. [Reference recovery](ORIGINAL-REFERENCES.json) · [Private archive receipt](ORIGINAL-RETENTION.json)
