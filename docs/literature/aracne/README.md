# ARACNe-AP regulatory network inference

Use `aracne-ap network-original` to calibrate a mutual-information threshold for the sample count and requested P value, run seeded bootstraps, remove indirect associations with the data processing inequality (DPI), and consolidate supported edges. The pancreatic cancer study P134 used the adaptive-partitioning edition of ARACNe for three bulk cohorts and obtained its TCGA network from the `aracne.networks` R package. [Study and data](PAPERS.md) · [Original method](https://doi.org/10.1093/bioinformatics/btw216)

**You need your own authorization for the original engine.** Configure the unmodified SourceForge 2016-04-01 `Aracne.jar` and a Java 8 launcher in your private environment. Run OmicsMatic with Java 17 or later. The adapter checks the original JAR's SHA-256. A modern JVM can start OmicsMatic but fails to load dependencies for the 2016 original. [Original runtime setup](ORIGINAL.md) · [Columbia license](https://github.com/califano-lab/ARACNe-AP/blob/30967ea10494fcb42c2bfd00604c94907da5397b/LICENSE.md)

```sh
export ARACNE_AP_JAR=/private/path/to/Aracne.jar
export ARACNE_AP_JAVA8=/path/to/java8/bin/java
java -jar omicsmatic.jar aracne-ap network-original \
  --expression expression.tsv --regulators regulators.txt \
  --pvalue 1e-8 --seed 1 --bootstraps 100 --out new-network
```

Supply a plain-text expression matrix with a `gene` column, one column per sample and a unique identifier for each row. The regulator file contains one identifier per line, without a header. Choose a fresh output directory. `network.tsv` contains regulator, target and mutual information. The original bootstrap consensus also includes its significance value. Use `infer-original` for one unresampled original network.

**The native estimator gives different edges on measured expression.** At the same calibrated cutoff on a 6,249-gene human B-cell matrix, the Java estimator retained 384 edges and the original retained 869. They shared 94. Use the original commands when reproducing a source release or comparing with historical ARACNe-AP networks. Native `aracne-ap infer` is available for analysis using the published adaptive-partition method on a tie-free expression matrix with an explicit absolute MI cutoff in nats. Native `aracne-ap dpi` applies the pruning step to a supplied three-column MI edge table. [Native scope](NATIVE.md) · [Mathematical and permutation controls](PARTITION-CONTROLS.md)

**SKIP3** means an original runtime prerequisite is unavailable. Read `WARNINGS.md`, configure an authorized original JAR and the named Java version, then retry in a new output directory. **FAIL2** identifies a failed run or invalid input. Check the reported identifiers, sample columns, input matrix, parameters and upstream log. Tied ranks in a native input require either an explicitly documented tie-free panel or the seeded original engine. A completed network can contain zero edges at a stringent threshold. Record that outcome and the actual cutoff. [Original validation](ORIGINAL.md)
