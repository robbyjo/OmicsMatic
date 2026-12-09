# MatchIt exon and covariate matching

Use `matchit nearest` to match each treated unit to controls using a logistic propensity score and named numeric covariate calipers. In the MosCoverY paper, a treated unit is a Y-chromosome exon. Controls are candidate autosomal exons used to normalize sequencing coverage. The authors modelled Y-exon membership with GC content and exon length and requested up to 100 controls per Y exon. [Study methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12696490/) · [Released analysis code](https://github.com/ValeraKus/mLOY_Exomes)

```sh
omicsmatic matchit nearest --data exons.tsv --id id --treatment chrY \
    --covariates GC,length --ratio 100 --discard control \
    --calipers GC=0.01,length=5 --out native-match
omicsmatic matchit original --data exons.tsv --id id --treatment chrY \
    --covariates GC,length --ratio 100 --discard control \
    --calipers GC=0.01,length=5 --release 4.7.2 --out original-match
```

Supply a unique ID per row, a binary treatment indicator and finite numeric covariates. Preserve candidate order and apply the study’s preprocessing before calling the command. The released MosCoverY analysis rounded GC fractions to two decimals. The calipers above are multipliers of covariate standard deviations after common-support filtering. A length caliper of 5 therefore has units of standard deviations. [Native options](NATIVE.md) · [Original R runtime](ORIGINAL.md)

Read `pairs.tsv` to see each allocation round and the IDs of the matched units. Use `units.tsv` to inspect scores, discarded status, subclass membership and matching weights. The ratio gives the maximum number of controls requested for each treated unit. The available controls and calipers determine how many actually receive assignments.

**Inspect warnings before using matching weights.** Check zero-weight units and partially filled subclasses. MatchIt 4.6.0 can assign an exported subclass that conflicts with the package’s own matched pair. In the MosCoverY fit, 17,831 of 18,114 matched controls were affected. Use the pinned 4.7.2 comparison to check subclass membership and weights before downstream normalization. If the requested upstream package is unavailable, the command reports a skip and identifies the required R library. [Runtime comparisons and recovery](ORIGINAL.md)

The authors’ archived fitted object and the published xGen normalization panel have different memberships. The study validation documents both and identifies where exact reconstruction is supported. Using the published 173 Y target intervals and allowing a missing gain or loss count when the observed counts pass the cutoff reproduces all 17,031 published Y–control pairs. The release does not specify how the authors produced this panel. A separate numerical check measures the effect of the strict gain/loss cutoff in the paper text. [Study validation](PAPERS.md) · [Independent check and threshold sensitivity](NEIGHBOURS.md)
