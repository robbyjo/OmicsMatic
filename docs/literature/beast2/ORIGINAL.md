# BEAST2 mitochondrial MCMC verification

## What P041 reported

Silcocks, Farlow, Hermes and colleagues used BEAST 2.6.0 to investigate human mitochondrial lineages in Australia and Papua New Guinea. The article identifies the release on PDF page 12. Supplementary Note 7, physical page 25, identifies an uncorrelated lognormal relaxed clock, a Bayesian skyline coalescent prior and the mitochondrial mutation rate reported by Fu and colleagues. The authors used 30 million MCMC iterations, logged a tree every 1,000 iterations and assessed mixing with Tracer 1.7 using ESS above 200. TreeAnnotator produced the maximum clade credibility summary. [Article](https://doi.org/10.1038/s41586-023-06831-w) · [Supplementary Note 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC10733150.1/41586_2023_6831_MOESM1_ESM.pdf)

The open publication contains the tree illustration. No matching BEAST XML, trace or sampled trees were found in the reviewed public materials. Sequence data, variant calls and metadata are governed through NCIG and NCI project TE53. Verification used the public publication files only. An earlier figure measurement recovered the four marked clade ages as approximately 30.8, 18.1, 28.5 and 24.0 thousand years, within the approximately 35,000 years described by the caption. Those measurements verify the published figure. Historical MCMC likelihoods, ESS values and posterior intervals remain unavailable from the public materials. [Authors’ data statement](https://pmc.ncbi.nlm.nih.gov/articles/PMC10733150/#notes1) · [Published marker measurements](../treeannotator/STUDY-COMPARISON.json)

## Independent public mitochondrial analysis

The Taming the BEAST tutorial distributes the Hayasaka, Gojobori and Horai primate mitochondrial alignment and an analysis XML that embeds it. Its 12 species include human, chimpanzee, other apes, monkeys and a ring-tailed lemur and a tarsier. All 10,776 alignment characters in the NEXUS file agree with the XML after resolving the source matching-character convention. This historical tutorial revision declares BEAST 2.5.0. Both 2.6.0 and 2.6.7 accept the unchanged XML. The four-partition HKY model uses a strict clock and a calibrated Yule prior, with a monophyletic human–chimp clade assigned a normal age prior of mean 6 and standard deviation 0.5. The later 2.7 tutorial revision specifies a different package requirement and settings. [Pinned tutorial and data provenance](https://github.com/Taming-the-BEAST/Introduction-to-BEAST2/tree/816c32c66ee2ff7e18f0cf6bb93f4a657a9cc72e) · [Original analysis XML](https://github.com/Taming-the-BEAST/Introduction-to-BEAST2/blob/816c32c66ee2ff7e18f0cf6bb93f4a657a9cc72e/xml/Primates.xml)

Each release ran the full 1,000,000-step analysis with seeds 73040 and 73041. A run logs 5,001 trace rows, 25 numerical fields per row and 1,001 trees. Removing the first 10% of the logged records, rounded down, leaves 4,501 trace rows and 901 trees. The supplied source chain provides a separately generated reference for posterior comparisons. Source and package equality is assessed within each seed and release. Different seeds and the deposited run are compared by posterior summaries and clade frequencies. [Released reference chain](https://github.com/Taming-the-BEAST/Introduction-to-BEAST2/tree/816c32c66ee2ff7e18f0cf6bb93f4a657a9cc72e/precooked_runs) · [Numerical results](ORIGINAL-COMPARISON.json)

The complete scalar trace, NEXUS tree file and final sampler state were byte-identical for every direct and packaged pair. This covers 500,100 numerical trace values, 4,004 sampled trees and 88,088 branch lengths. For the four fresh chains, independent recomputation from branch lengths agreed with the reported root heights and human–chimp MRCA ages within 4.3 × 10⁻¹⁴. [Seeded comparisons](ORIGINAL-COMPARISON.json)

| Run | Mean log likelihood | Mean tree height | Mean human–chimp age | Lowest trace ESS |
| --- | ---: | ---: | ---: | ---: |
| Deposited tutorial chain | −5,442.06 | 85.18 | 5.95 | 50.0 |
| 2.6.0, seed 73040 | −5,442.06 | 85.87 | 5.95 | 49.8 |
| 2.6.0, seed 73041 | −5,441.74 | 86.27 | 5.97 | 59.2 |
| 2.6.7, seed 73040 | −5,441.63 | 83.94 | 5.96 | 39.0 |
| 2.6.7, seed 73041 | −5,441.62 | 84.86 | 5.95 | 50.0 |

All 25 central 95% intervals from each fresh chain overlap their respective intervals from the deposited chain. The largest difference in a clade frequency from the deposited chain is 0.00444. Across the four fresh runs, 10–13 of 25 trace fields have an autoregressive ESS of 200 or less under coda. The million-step tutorial therefore provides a run and output-format control with limited precision for some posterior means. Scientific interpretation of a new model requires its own convergence assessment. [Full posterior intervals, ESS and combined Monte Carlo standard errors](ORIGINAL-COMPARISON.json)

## Reproduce the comparison

Restore the exact NEXUS data, XML and source trace/tree files into their original relative directories, or download those files at the pinned Git revision. The reference receipt supplies generation-specific recovery for the sources and both released BEAST JARs. Use an empty comparison workspace and assign `INPUT`, `DIRECT`, `PACKAGED` and `OMICS_JAR` to absolute paths. The packaged command also accepts release-specific runtime configuration as documented in the adapter guide. [Reference recovery](REFERENCES.json) · [Original adapter](ADAPTER.md)

```sh
mkdir -p "$DIRECT" "$PACKAGED"
for version in 2.6.0 2.6.7; do
  for seed in 73040 73041; do
    suffix=
    if [ "$seed" = 73041 ]; then suffix=-second; fi
    direct="$DIRECT/direct-$version$suffix"
    mkdir "$direct"
    (cd "$direct" && java -Xmx700m -XX:ActiveProcessorCount=2 \
      -Djava.awt.headless=true -Duser.language=en -cp "$BEAST_ROOT/$version/beast.jar" \
      beast.app.beastapp.BeastMain -java -seed "$seed" -threads 1 \
      -statefile run.state "$INPUT/xml/Primates.xml")
    java -jar "$OMICS_JAR" beast2 run-original --xml "$INPUT/xml/Primates.xml" \
      --release "$version" --seed "$seed" --threads 1 --out "$PACKAGED/$version-$seed"
  done
done
python3 tools/literature/beast2/compare_mcmc.py "$INPUT" "$DIRECT" \
  "$PACKAGED" "$OMICS_JAR" "$NEW_COMPARISON"
```

The independent R reader uses ape 5.8.1 and coda 0.19-4.1. It verifies the rooted, binary trees, their branch lengths and taxon labels, recalculates tree heights and human–chimp MRCA ages from edges, and reconciles each posterior with its log prior and likelihood. It also compares the total log likelihood with the sum from the four site partitions. [Python comparator](../../../tools/literature/beast2/compare_mcmc.py) · [R reader](../../../tools/literature/beast2/compare_posterior.R)
