# Original ADMIXTOOLS 2 validation

Six packaged commands matched independent calls to the authors’ R package on two empirical inputs. The largest numerical difference was zero across 1,954,076 comparisons of R objects and exported tables, including the block arrays used for resampling. All 9,123 exported table cells matched. The checks also reproduced 27 values printed in the authors’ tutorial at the displayed precision. [Scientific comparison](ORIGINAL-COMPARISON.json)

## Original release

The GitHub release titled **v2.0** points to tag **v2.0.1**, commit `b9be65b5e62144c94467ac7868b754a6a00b0e68`. Its DESCRIPTION and installed R package both report **2.0.0**, under GPL-3. The v2.0.2 tag also reports 2.0.0 internally. P025’s reporting summary lists 2.0.0. That version string does not identify the investigators’ Git commit. P071 and P180 describe analyses with ADMIXTOOLS 2 without reporting the package version. The qualified source here is the public v2.0 release. [Authors’ release](https://github.com/uqrmaie1/admixtools/releases/tag/v2.0.1) · [Original DESCRIPTION](https://github.com/uqrmaie1/admixtools/blob/b9be65b5e62144c94467ac7868b754a6a00b0e68/DESCRIPTION)

## Empirical benchmarks

| Operation | Genuine source input and independent comparison |
|---|---|
| `f2-original` | The Reich laboratory’s complete packed allmap genotype panel has 621,038 markers and 836 individuals. Selecting the 99 individuals labelled Basque, French, Han or Yoruba yielded 710 ordered 0.05-Morgan blocks representing 544,250 retained markers. All 11,360 pair-by-block estimates and both ordered axes matched. The call used autosomes, zero permitted population missingness and the original default pseudohaploid adjustment. |
| `qpadm-original` | The release vignette supplies Denisova.DG as target, Altai_Neanderthal.DG and Vindija.DG as sources, and four named outgroups. Both weights, their standard errors, two rank tests and three nested models matched. The fitted unconstrained weights were 49.5982 and −48.5982, each with standard error 23.3382. These reproduce the authors’ infeasible fit and its uncertainty. |
| `qpwave-original` | The same source and outgroup sets yielded the tutorial’s rank-zero test, χ² 11.9 with three degrees of freedom, P = 0.00768. The exact source object and exported table matched independently. |
| `qpgraph-original` | The authors’ seven-population, 27-edge graph was fitted to all 708 supplied blocks using 10 starting points. The original and packaged runs agreed in the optimizer results, edges, covariance output and all 21 f₂, 21 f₃ and 441 f₄ rows. |
| `find-graphs-original` | Two consecutive searches used one seeded R stream, one admixture event, Chimp.REF as outgroup, up to three generations and three proposed graphs per generation. The searches returned nine and seven models. All 16 topology hashes, mutation histories, scores and edge tables matched. The selected best graph matched independently. |
| `compare-graphs-original` | The authors’ graphs 1 and 100 from the released set of 205 fitted candidates were scored on 20 shared block-bootstrap draws. Each fit used two optimizer starts. All training and held-out scores, the returned fit objects and all eight comparison statistics matched. The first topology had the lower held-out score in all 20 draws, with a mean paired difference of −20,999.23. The source empirical P value reached its 1/20 floor. The tutorial illustrates 100 draws. |

The upstream seven-population example contains 7 × 7 × 708 blocked f₂ estimates. Its block-length labels sum to 780,009. The two searches used seed 42 and the same population order throughout. A single seed was also used before paired resampling, so each pair was compared on the same training and held-out blocks. These are software and tutorial comparisons independent of the catalog studies. [Original empirical data and graph examples](https://github.com/uqrmaie1/admixtools/tree/b9be65b5e62144c94467ac7868b754a6a00b0e68/data) · [Original graph methods](https://github.com/uqrmaie1/admixtools/blob/b9be65b5e62144c94467ac7868b754a6a00b0e68/vignettes/graphs.Rmd) · [Study applications](PAPERS.md)

### Historical graph object

The source distribution includes a fitted object, `example_qpgraph_ref_results`, in addition to the input graph. The fitted score was 19,219.983781 in that object and 19,219.984148 in the fresh fit. All 27 edge identities and types matched, with a maximum weight difference of 3.88 × 10⁻⁸. All observed f₃ estimates agreed within 7.82 × 10⁻⁹.

The fresh release computes the residual as observed minus fitted. The stored fit reports the opposite sign for the same ordered f₃ triples. Comparing the signs literally gives maximum differences of 0.215651 for the residual and 193.134 for Z. Reversing one convention reduces the maxima to 5.68 × 10⁻⁹ and 8.39 × 10⁻⁶, respectively. The aggregate records both results. [Versioned qpGraph code](https://github.com/uqrmaie1/admixtools/blob/b9be65b5e62144c94467ac7868b754a6a00b0e68/R/qpgraph.R) · [Numerical results](ORIGINAL-COMPARISON.json)

## Reproduce the comparisons

The private Linux Rscript is `~/.local/opt/omicsmatic/admixtools2/2.0.0/bin/Rscript`. It uses R 4.2.3, igraph 2.0.3 and a private library with the installed original package. The exact R base can be restored from the project’s conda lock. The package, its 14 extra CRAN sources and the earlier allmap source generation have byte counts and SHA-256 digests in the recovery receipt. The source archive retains the upstream DESCRIPTION and the dependencies’ original terms. [Reference generations](REFERENCES.json) · [Base R environment](../infercnv/R42-LINUX64.explicit)

Restore each public reference from its recorded generation into an empty working area. In the commands below, `BASE_R` identifies the restored R installation, `REF` holds the recovered source archives, and `RTOOLS` identifies the repository’s `tools/literature/admixtools2` directory. Run in a new working directory with Bash, Python 3.11 or later and Java. The Python comparator checks the supplied JAR’s complete SHA-256 before execution.

```bash
set -eu
mkdir inputs-source human-demo direct
git_source=b9be65b5e62144c94467ac7868b754a6a00b0e68
tar -xzf "$REF/admixtools-b9be65b5.tar.gz" -C inputs-source
tar -xzf "$REF/examples.tar.gz" -C human-demo --strip-components=1 \
    data/allmap.geno data/allmap.snp data/allmap.ind

# Skip the installation line when using the verified private Rscript above.
sh "$RTOOLS/original_install.sh" "$BASE_R" "$REF" "$PWD/r-install"
R="$PWD/r-install/bin/Rscript"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
"$R" --vanilla "$RTOOLS/original_direct.R" inputs . inputs
"$R" --vanilla "$RTOOLS/original_direct.R" f2 human-demo direct/f2
for op in qpadm qpwave qpgraph find-graphs compare-graphs; do
    "$R" --vanilla "$RTOOLS/original_direct.R" "$op" inputs "direct/$op"
done
python3 "$RTOOLS/original_compare.py" \
    --source "inputs-source/admixtools-$git_source" --direct direct \
    --inputs inputs --genotypes human-demo --jar "$JAR" --rscript "$R" \
    --jar-sha256 "$JAR_SHA256" --out packaged
```

The comparison writes the scientific aggregate to `packaged/ORIGINAL-COMPARISON.json`. The released populations, graph objects, bootstrap draws and marker lists remain explicitly tied to their respective example. [Direct reference calls](../../../tools/literature/admixtools2/original_direct.R) · [Package and published-value comparison](../../../tools/literature/admixtools2/original_compare.py) · [Complete result-object and TSV checks](../../../tools/literature/admixtools2/original_verify.R)
