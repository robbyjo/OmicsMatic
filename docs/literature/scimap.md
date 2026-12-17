# Scimap spatial interactions

[R008](https://doi.org/10.1038/s41588-025-02351-7) compared cell-type interactions in human lung tumor images. Use calibrated coordinates in micrometers. Each image is analyzed separately. This command covers the 2D radius method. The study also quotes ten neighbors. In the original code the radius method ignores the k-nearest-neighbor setting. See [cell-neighborhood](cell-neighborhood.md) for the separate clustering analysis.

```sh
java -jar omicsmatic-0.4.1.jar scimap interactions --cells cells.tsv --radius 30 --permutations 1000 --seed 42 --out new-results
```

The input is a tab-separated table with one row per cell. Provide a nonblank phenotype and a unique cell ID within each image. The same ID can occur in other images.

```tsv
image	cell	x	y	phenotype
field1	a	0	0	T
field1	b	20	5	B
field1	c	35	15	T
field1	d	6	28	B
```

The Java calculation counts each contact in both directions. It includes points at the radius and distinct cells at the same location. It excludes the focal cell itself. For every permutation it shuffles the receiver labels of the directed edges, preserving the sender totals and receiver totals. It uses the first-seen phenotype order per image and a single seeded Java random stream across images. Reordering images or phenotypes can change the simulated null.

**Read the results carefully.** In `interactions.tsv`, `observed` is an edge count. The signed `count` is a score. Its magnitude is the observed value divided by that sender row's maximum. The source divides each sender row by one population value before that maximum normalization, which cancels the population divisor. The sign is negative below the permutation mean and positive otherwise. The two-sided normal P value uses the sample standard deviation of the shuffled counts. If variation is zero, equality gives P = 1 and a nonzero difference gives P = 0. No multiple-comparison adjustment is applied.

Inspect `images.tsv` for isolated cells. The long table omits pairs involving a phenotype with no contacts in that image. Do not replace those missing tests with zeros. SKIP3 means restore the input file. For FAIL2 check units, duplicated identifiers, missing values and memory. If there are no contacts in any image, the command stops. Work scales with the number of directed contacts times the permutation count. Use a new output directory for every attempt.

## Reference comparison

The study did not specify a scimap version. The [study-era implementation](https://github.com/labsyspharm/scimap/blob/775618a8846e97891359fd1dec08b219948ecbae/scimap/tools/spatial_interaction.py) is from 2.3.5. The same source file appears in 2.4.1. We used pandas 2.3.3 to match the earlier release. With pandas 3 the original stack operation retained missing neighbor slots in our test.

Save [that source](https://raw.githubusercontent.com/labsyspharm/scimap/775618a8846e97891359fd1dec08b219948ecbae/scimap/tools/spatial_interaction.py) as `si.py` and [the example](https://raw.githubusercontent.com/labsyspharm/scimap/0b7aaabcce80815a295aec1c1238f974f117fb33/scimap/tests/_data/example_data.h5ad) as `example.h5ad` in a local reference directory. The [verifier](scimap/verify.py) checks both SHA-256 hashes.

```sh
python -m pip install pandas==2.3.3 numpy==2.5.5 scipy==1.18.1 scikit-learn==1.10.0 joblib==1.6.0 h5py==3.16.0
python -B docs/literature/scimap/verify.py --java java --jar omicsmatic-0.4.1.jar --source reference --work new-check --receipt check.json
```

The comparison supplies the same permutation schedule to the original function and runs its jobs sequentially. It also counts every directed edge independently with a BallTree. Across 3,029 example cells it checked 32,826 directed edges and 625 phenotype pairs at radius 30 in the original coordinate units using 50 permutations. A two-image synthetic case used 1,000 permutations. Absolute score and P value differences were below 10⁻¹². The workbook for Figure 4f supplies group means for 102 interactions. It lacks the cell coordinates and individual permutation draws needed to reproduce the original interaction analysis.
