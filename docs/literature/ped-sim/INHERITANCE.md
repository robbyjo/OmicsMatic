# Finite-chromosome pedigree checks

Java and original ped-sim 1.4 each passed all 130 comparisons with analytic Poisson inheritance expectations. Each engine generated 2,000 outbred families per relationship class on four chromosomes of 10, 50, 120 and 200 cM. The checks include non-sharing relatives and assess both the number of segments and total cM above strict thresholds of 0, 8, 12, 16 and 20 cM. The largest absolute standardized deviations were 2.72 Monte Carlo standard errors for Java and 2.35 for upstream. The acceptance bound was six estimated standard errors plus 0.002 cM or 0.00001 segments for coordinate precision. [Java results](THEORY-NATIVE.json) · [Upstream results](THEORY-UPSTREAM.json)

## Expectations

One transmitted gamete switches parental origin at rate one per Morgan under the Poisson model. Let $H(t)$ be the stationary probability that a chromosome interval of length $t$ stays in the tested sharing state. Then $B(t)=-H'(t)$ is the intensity of interior tracts surviving that length. On a chromosome of length $L>t$ in Morgans, the expected number of tracts longer than $t$ is $H(t)+(L-t)B(t)$. The expected total cM in those tracts is $100[LH(t)+t(L-t)B(t)]$. Both statistics include tracts censored by chromosome ends. Chromosomes of length at most $t$ contribute zero.

In a direct ancestor line of $k$ meioses, $H(t)=2^{1-k}\exp[-(k-1)t]$. Half-siblings have $H(t)=0.5\exp(-2t)$. For full siblings, uninterrupted IBD1 and IBD2 each decay at rate four with stationary probabilities 0.5 and 0.25. For contiguous sharing in either state, transitions between IBD1 and IBD2 stay inside the tract. Its transient generator has rows $(-4,2)$ and $(4,-4)$ and initial unconditional probabilities $(0.5,0.25)$.

The collateral classes connect a full sibling to the descendant of their sibling. Here $g=1$ describes an aunt or uncle and $g=5$ the most distant class. The two shared substates distinguish whether the other parental haplotypes match. Their generator has rows $(-5,2)$ and $(2,-4)$ with $g-1$ subtracted from the diagonals for the extra transmissions. Initial sharing probability is $2^{-g}$, divided equally between substates. The checker evaluates the two-state models analytically. [Input construction](../../../tools/literature/ped-sim/inheritance_inputs.py) · [Analytic calculation](../../../tools/literature/ped-sim/inheritance_check.py)

## Reproducing the checks

Use Python 3.11 or later, the packaged OmicsMatic JAR and original ped-sim 1.4. The input files describe the same relationships for both engines, which use independent random number generators.

```sh
python3 inheritance_inputs.py poisson-fixture
ped-sim -d poisson-fixture/families.def -m poisson-fixture/map.txt --pois --seed 13681941 -o poisson-fixture/original
java -jar omicsmatic.jar ped-sim simulate --pedigree poisson-fixture/pedigree.tsv --pairs poisson-fixture/pairs.tsv --map poisson-fixture/map.txt --poisson --replicates 2000 --seed 13681941 --out poisson-fixture/native
python3 inheritance_check.py --segments poisson-fixture/original.seg --engine upstream --executable /path/to/ped-sim --inputs poisson-fixture
python3 inheritance_check.py --segments poisson-fixture/native/truth.tsv --engine java --executable omicsmatic.jar --inputs poisson-fixture
```
