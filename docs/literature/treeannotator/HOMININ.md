# Independent validation on published hominin posteriors

Püschel and colleagues released four sets of time-calibrated hominin trees alongside their MrBayes consensus estimates. Each set contains 9,002 trees on the same 25 taxa. The authors had already discarded 25% of the run and sampled every tenth tree. We used all deposited trees with zero additional burn-in and conditional median node heights. The fixed catalog's Australian mitochondrial study has its own public figure comparison. [Hominin paper](https://doi.org/10.1038/s41559-021-01431-1) · [Versioned deposit](https://doi.org/10.5281/zenodo.4537445) · [P041 study comparison](PAPERS.md)

The original Newick labels and branch lengths round-tripped exactly through NEXUS translation for all 36,008 trees. R/ape 5.8.1 independently read the unchanged Newick files. DendroPy 5.0.8 read the outputs of the native command, the packaged original adapter, the directly invoked BEAST 2.6.0 TreeAnnotator and the authors' deposited MrBayes consensus trees. All 196 target-node clades matched between the native and upstream paths. The two programs agreed exactly on their reported posterior support, conditional mean age and median age wherever the original emitted the field. The largest discrepancy between R and Java across the 36,008 log credibility scores was 4.44 × 10⁻¹⁴. [Numerical results](HOMININ-COMPARISON.json)

The table summarizes the clade containing the chimpanzee and the hominins, conditional on its presence. Ages are millions of years before the present. The authors describe this common ancestor as approximately 7.5 million years old. The subset frequencies can differ from the authors' full-run majority-rule probabilities. All 24 internal clades in each deposited consensus occurred in its corresponding released sample. [Paper results](https://www.nature.com/articles/s41559-021-01431-1) · [Source data](https://doi.org/10.5281/zenodo.4537445)

| Author's dataset | Distinct clades including tips | Support | Mean age, Ma | Shortest 95% interval, Ma |
| --- | ---: | ---: | ---: | ---: |
| Dembo | 60 | 0.999556 | 7.53 | 6.66–8.52 |
| Flores | 59 | 0.996445 | 7.53 | 6.59–8.50 |
| Naledi | 56 | 0.997001 | 7.56 | 6.68–8.57 |
| Sediba | 59 | 0.999889 | 7.49 | 6.61–8.44 |

### Reproduce the comparison

Restore the single exact source generation and use the released package or build the JAR from the implementation commit in BUILD.json. The source lock records the archive's SHA-256, published MD5, license and attribution. The preparer checks the archive before extracting the eight tree files used in this comparison. Set `OMICS_JAR` to the packaged application and `BEAST_JAR` to the original 2.6.0 JAR. Install R/ape 5.8.1 and Python/DendroPy 5.0.8 for the independent comparison. [Source and restore record](HOMININ-REFERENCES.json) · [Original program releases](ORIGINAL.md) · [Build](BUILD.json)

```sh
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/treeannotator/hominin-v1/Hominin-div-time-evolution-v1.0.zip#1796599721454338' .
tools=tools/literature/treeannotator
python "$tools/hominin_prepare.py" Hominin-div-time-evolution-v1.0.zip work/trees
mkdir -p work/ape work/direct260 work/native work/wrapped260
for case in dembo flores naledi sediba; do
  Rscript --vanilla "$tools/hominin_reference.R" "work/trees/${case}_post_tc_trees.txt" "work/trees/$case.con.tre" "work/ape/$case"
  java -Djava.awt.headless=true -cp "$BEAST_JAR" beast.app.treeannotator.TreeAnnotator -burnin 0 -heights median "work/trees/$case.trees" "work/direct260/$case.tree"
  java -jar "$OMICS_JAR" treeannotator summarize --trees "work/trees/$case.trees" --burnin-percent 0 --heights median --out "work/native/$case"
  java -jar "$OMICS_JAR" treeannotator summarize-original --release 2.6.0 --beast-jar "$BEAST_JAR" --trees "work/trees/$case.trees" --burnin-percent 0 --heights median --out "work/wrapped260/$case"
done
python "$tools/hominin_compare.py" work "$OMICS_JAR" work/comparison.json
```
