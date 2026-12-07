# GSA-MiXeR 2.1.1 original validation

The original release fitted simulated quantitative traits on the authors’ chromosome 21–22 European 1000 Genomes benchmark. The PLINK files contain 503 people and 34,958 markers, with 17,206 markers on chromosome 21 and 17,752 on chromosome 22. The fixture’s SIMU log records a 31,257-marker simulation panel and 10 causal variants in each of three components. The association files include all 34,958 benchmark markers. These runs qualify the software on the authors’ test case. The real-data analysis of P131 is documented separately. [Original release](https://github.com/precimed/gsa-mixer/tree/ab28c098d5394b1c95c0f3494915da4e825e0d3e) · [Original integration tests](https://github.com/precimed/gsa-mixer/blob/ab28c098d5394b1c95c0f3494915da4e825e0d3e/precimed/mixer-test/test_cli.py)

| Analysis | Input and parameters | Scientific checks |
| --- | --- | --- |
| Chromosome split and LD | Two original trait tables, both PLINK trios, minimum pairwise LD r² 0.05, minimum LD-score r² 0.01, 10 Mb window | Every source field and row in both splits, both complete serialized LD files, 20,000 markers selected by original pruning |
| Original integration tests | Trait 1 and trait 2 baseline, trait 1 full gene effects, two chromosomes, original excluded intervals, seed 123, two three-epoch Adam stages | All fitted parameters, baseline SNP contributions and weights, 283 gene-set rows and six optional annotation rows |
| Source uncertainty control | Default 100 draws and explicitly zero draws | Every zero-draw point estimate, count, likelihood and AIC remains identical to its 100-draw value. All 566 zero-draw uncertainty fields remain undefined |
| Unshortened fit | Trait 1, 100 Adam epochs per baseline and full stage, seed 1000, hard pruning r² 0.6, MHC exclusion, one thread and all available benchmark markers | All fitted parameters, baseline SNP contributions and weights, 283 gene-set rows |
| Original MAGMA workflow | Private MAGMA 1.10, 10 kb windows, merged original PLINK genotypes, original trait 1 P values and sample size, ten fitted gene coordinates and 271 named GO sets | SNP-to-gene annotations, ten gene results, gene-level covariance file and 70 competitive gene-set results |

The benchmark GO file has 370 membership rows and 282 distinct labels, including ten individual genes and the coding-gene aggregate. GSA-MiXeR adds the `base` row. Independent checks reconstruct all 282 member-group gene counts, unique-overlap degrees of freedom, aggregated single-gene likelihood gains and AIC differences. The last two agree exactly. Dividing each group’s full-to-baseline heritability ratio by the coding-gene ratio reproduces enrichment. Propagating the reported heritability standard error through the same normalization reproduces the reported enrichment standard error. The largest absolute difference for these identities across the tested fits was 3.56 × 10⁻¹⁵. The detailed machine checks include the original and packaged output hashes. [Comparison receipt](ORIGINAL-COMPARISON.json)

**Interpretation and warnings.** The `base` row lacks the four membership/likelihood fields in every model. With zero draws, the complete uncertainty columns are blank. MAGMA explicitly discarded 201 one-gene sets with insufficient variance. All 201 appear in the original log. An upstream NumPy warning about the degrees of freedom occurs when the original fast likelihood code internally uses a point estimate without additional draws. Users should inspect the retained warnings, SNP coverage and available result columns for their own analysis. The historical published schizophrenia enrichment file calls its standard errors `h2_std` and `enrich_std`. The 2.1.1 live workflow emits `se_h2` and `se_enrich`. The benchmark estimates should be interpreted within this simulated panel.

## Original deployment and recovery

The upstream GPL-3.0 tag is `ab28c098d5394b1c95c0f3494915da4e825e0d3e`. The official OCI release and SHA tags resolve to the same manifest. The installer verifies the 1,751,764,992-byte SIF before extracting the original scientific interpreter, Python modules, C++ library and their dependencies. Python 3.10.6, NumPy 1.23.3, SciPy 1.9.1 and pandas 1.5.0 run in the private user installation. The optional MAGMA comparison uses the separately available private MAGMA 1.10 executable. [GPL-3.0 license](https://github.com/precimed/gsa-mixer/blob/ab28c098d5394b1c95c0f3494915da4e825e0d3e/LICENSE) · [Runtime receipt](ORIGINAL-RUNTIME.json)

Run the following commands on a Linux host with Python 3.11+, Requests and `unsquashfs`. The first two steps require a fresh install path. Use a licensed MAGMA 1.10 executable with `--magma` when it is installed elsewhere. The default reference restore downloads the exact upstream revision. Add `--mirror` only when writing to the project's configured reference store.

```bash
src="$PWD/tools/literature/gsa_mixer"
rt="$HOME/.local/opt/omicsmatic/gsa-mixer/2.1.1"
python3 "$src/original_image.py" original.sif
python3 "$src/original_install.py" --sif original.sif --runtime "$rt" --work install
python3 "$src/original_references.py" --source-dir refs --out restored.json
python3 "$src/original_run.py" --toy refs/toy --out direct
python3 "$src/original_run.py" --toy refs/toy --original direct --jar "$JAR" --out packaged
python3 "$src/original_defaults.py" --toy refs/toy --original direct --out full-default
python3 "$src/original_defaults.py" --toy refs/toy --original direct --jar "$JAR" --out packaged-default
python3 "$src/original_partition.py" --original direct --out partition
python3 "$src/original_compare.py" --direct direct --packaged packaged --defaults full-default \
    --packaged-defaults packaged-default --toy refs/toy --jar "$JAR" --out comparison.json
```

The frozen source/fixture manifest records the original paths, SHA-256, byte counts and exact-generation restore commands. The GO membership fixture is recovered from tagged upstream source. The approved reference store also contains the two chromosome-specific binary LD files reconstructed by the original 2.1.1 program from the release-date European Phase 3 BIM and LD inputs. Each binary’s header dimensions were checked against its complete BIM, and both GCS generations were read back in full. [Public source and reference receipt](ORIGINAL-REFERENCES.json) · [Prepared LD receipt](ORIGINAL-PREPARED-LD.json) · [Reference conversion script](../../../tools/literature/gsa_mixer/original_cohort_ld.py)
