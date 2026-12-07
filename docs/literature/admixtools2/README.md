# ADMIXTOOLS 2

Use `java -jar omicsmatic-0.4.1.jar admixtools2` to compute blocked f₂ statistics, fit qpAdm/qpWave models, fit or search admixture graphs, or compare two candidate graphs. The six statistical commands call the original `admixtools` R package. The Java `graph-constraints` command checks limits on admixture events in a supplied topology without installing R. [Command and input guide](ADAPTER.md) · [Native graph check](NATIVE.md)

| Scientific question | Command | Main result |
| --- | --- | --- |
| Which population allele-frequency differences are available in each genomic block? | `f2-original` | Population-labelled f₂ block array and block metadata |
| Can a target be represented as a mixture of proposed sources relative to the right populations? | `qpadm-original` | Source weights, standard errors and rank tests |
| What rank is consistent with the left and right sets? | `qpwave-original` | Rank tests, degrees of freedom and P values |
| How well does a given directed graph fit the data? | `qpgraph-original` | Optimized edges, score, observed and fitted f₃ statistics |
| Which candidate topologies does a search propose under specified constraints? | `find-graphs-original` | Candidates by generation and replicate, their scores and the best eligible graph |
| How do two graphs score on the same held-out blocks? | `compare-graphs-original` | Paired bootstrap fit scores and the original `compare_fits` result |
| How many admixture events can lie on a path to a leaf? | `graph-constraints` | Per-leaf depths and checks against supplied minimum or maximum bounds |

For example, give qpAdm an original genotype prefix, a target name, and two files of population names, one identifier per line. The right populations define the contrasts used to distinguish sources. Choose `--allsnps true` when the analysis calls for each quartet to use its available genotypes. On one released panel this choice changed a fitted proportion by **0.2740** relative to shared markers. Both modes reproduced the original R results exactly. [Genotype and missing-site controls](ADAPTER-DIAGNOSTICS.json)

```sh
java -jar omicsmatic-0.4.1.jar admixtools2 qpadm-original \
  --geno-prefix panel --target Target --left sources.txt --right outgroups.txt \
  --allsnps true --rscript /path/to/Rscript --out fit
```

The tested source is tag **v2.0.1**, commit `b9be65b5e62144c94467ac7868b754a6a00b0e68`, which installs as R package version **2.0.0**. All six original commands were checked against direct calls on the upstream empirical inputs. Across 1,954,076 numerical comparisons the maximum difference was zero. All 9,123 exported table cells matched. Independent checks on the genotype-input path compared complete R objects, including a 7 × 7 × 692 blocked array. Ten focused Java tests passed. See the runtime guide for tested dependencies, source hashes and installation. [Original validation and restoration](ORIGINAL.md) · [Direct comparisons](ORIGINAL-COMPARISON.json) · [Build](BUILD.json) · [Reference generations](REFERENCES.json)

## Study evidence

| Paper | Attributed operation and available comparison |
| --- | --- |
| **P071, Shimao** | The Methods describe automated graph search and ancestral admixture constraints. The paper names the search `findGraphs`. The tested R release exports `find_graphs`. The study guide records the recovered topologies, parameter choices and agreement with the available published evidence. [Shimao graph analysis](SHIMAO.md) · [Numerical comparison](SHIMAO-COMPARISON.json) |
| **P180, Armenian population history** | The Methods describe graph search and fitting, qpAdm two-source fits and qpWave source tests. The direct and packaged checks use public WGS and ancient reference data. The evidence distinguishes two marker/outgroup configurations, tested fits, and the paper’s 250 reported search replications. [Armenian study analysis](P180.md) · [Scientific comparisons](P180-COMPARISON.json) |
| **P025, Ranis and Zlatý kůň** | The Reporting Summary lists `admixtools` 2.0.0. Specific f-statistic and graph results are attributed to the original DReichLab software. P025 contributes a version citation only to this R family. [Page-specific attribution](P025.md) |

P071 and P180 omit the R package release. Their method descriptions establish use of the family. The tested package revision is independently recoverable. The separate `admixtools` family covers original C binaries and their reported versions. [Catalog source review](PAPERS.md) · [Original C programs](../admixtools/README.md)
