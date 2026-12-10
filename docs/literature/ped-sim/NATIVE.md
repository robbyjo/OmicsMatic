# Simulated autosomal IBD in human pedigrees

`ped-sim simulate` transmits labeled founder haplotypes down a pedigree and reports true IBD1 and IBD2 segments for selected pairs. `ped-sim summarize` applies the marker density and length rules used for Figure 3b of P078. The authors compared observed long segments in ancient relatives with segments from simulated pedigrees. P025 subsequently used a simulated reference to interpret background-adjusted sharing. [P078](https://doi.org/10.1038/s41588-023-01582-w) · [P025](https://doi.org/10.1038/s41586-024-08420-x) · [Study roles](SOURCE-ROLES.json)

## Simulate a pedigree

```sh
java -jar omicsmatic.jar ped-sim simulate \
  --pedigree family.tsv --pairs pairs.tsv --map refined_mf.simmap \
  --interference nu_p_campbell.tsv --seed 3075670188 --replicates 100 --out simulated
```

The input tables are tab-delimited. Each known parent must have its own row. Rows may be out of pedigree order. Each missing parent contributes a new unrelated founder haplotype to that child. To model siblings sharing the same unobserved parent, create a named founder row and reuse its ID. The pair file selects distinct people and preserves the supplied orientation.

```tsv
id	father	mother
father	0	0
mother	0	0
child1	father	mother
child2	father	mother
```

```tsv
id1	id2
child1	child2
father	child1
```

Use one contiguous block per human autosome (1–22) in the map. Each unheaded row gives chromosome, increasing bp and nondecreasing genetic positions in cM. Three columns give a sex-averaged map. Four columns give paternal and maternal positions, in that order. For interference, supply a four-column map and a separate five-column table containing chromosome, male ν, male p, female ν, female p in matching chromosome order. Both map inputs accept lines starting with `#` as comments. Use `--poisson` for independent crossover events.

The simulator draws an initial parental homolog with equal probability at each meiosis and chromosome. Under Poisson recombination, chromatid crossovers have independent exponential spacings with mean one Morgan. Under Housworth–Stahl interference, chiasma spacings have gamma shape ν and scale 1/[2ν(1−p)] Morgans. The first event uses the stationary forward recurrence time, sampled as a uniform fraction of a size-biased gamma interval with shape ν+1. Independent chromatid thinning retains half the chiasmata, and a Poisson process adds p escape crossovers per Morgan. The transmitting parent's map places each event in bp by linear interpolation. The crossover base belongs to the preceding homolog. Upstream v1.4 uses C++ random generators and a numerical approximation for the first event. A shared integer seed identifies separate realizations in the two engines. Use `simulate-original` for release-specific draws, phased founder genotypes, HBD, fixed crossover pools or upstream DEF files. [Ped-sim methods](https://doi.org/10.1371/journal.pgen.1007979) · [Upstream source](https://github.com/williamslab/ped-sim/tree/86937a333b901211bd705219fca6f4df5ae751fa) · [Original adapter](ORIGINAL.md)

`truth.tsv` reports replicate (starting at 1), id1, id2, chromosome, inclusive start/end bp, IBD1/IBD2 state and start/end/length in cM. The state counts matching founder copies across the two people. Adjacent equal states are coalesced. Reported cM positions interpolate the mean of the male and female maps when both are supplied. Length is end minus start. `pair-summary.tsv` retains every selected replicate-pair, including those with no sharing. It gives segment counts and cM totals for each state. `occupied_cm` counts IBD2 length once. The simulation produces inheritance truth before any genotyping or ancient-DNA calling errors.

## Apply the P078 marker-grid summary

```sh
java -jar omicsmatic.jar ped-sim summarize \
  --segments simulation.seg --format original --markers v54.1_1240K.snp \
  --merge-adjacent --out full-sibling-summary
```

Apply `--merge-adjacent` to a file of full-sibling pairs and run the other classes separately without the flag. For native output, supply `--format native --segments simulated/truth.tsv`. Original input is the unheaded nine-column SEG file (id1, id2, chromosome, start bp, end bp, state, start cM, end cM, length cM). Its IDs carry the upstream replicate labels, and the additional output replicate column is 1. Supply a six-column Eigenstrat SNP file whose third field is in Morgans, or a two-column TSV headed `chromosome` and `morgan`. Preserve marker order and use matching genome assemblies.

1. In full-sibling mode, merge consecutive rows of the same ordered pair, replicate and chromosome when the next physical start equals the previous physical end plus one. This can join IBD1 and IBD2. Recompute the merged genetic length from the outer endpoints.
2. Clip each endpoint to the chromosome's marker range and discard intervals of zero clipped span. Interpolate each clipped endpoint to its fractional zero-based marker index. At an exact repeated position, native interpolation takes its rightmost index.
3. Require raw length >4 cM and marker-index span divided by raw length >220 SNPs/cM. The authors’ notebook writes clipped length to uppercase `LengthM`. Downstream filtering and sums read lowercase `lengthM`, the input ninth field or the earlier merged length.
4. For each surviving ordered pair, count and sum segments strictly longer than 8, 12, 16 and 20 cM. `max_IBD` is the maximum for the first cutoff. A surviving pair with only 4–8 cM segments retains zero counts, sums and maximum. Groups with no surviving segments are omitted by default. Supply `--universe FILE` (TSV columns `replicate`, `id1`, `id2`) to retain known zero pairs.

`summary.tsv` reports replicate, the ordered pair, maximum in cM, and a sum in cM and count for each cutoff. The manifest records original, joined, filtered and retained segment counts and exact input hashes. [Authors’ notebook](https://github.com/hringbauer/ancIBD/blob/96cba990b29fde5b0e2a8275a05463a34e86e898/notebook/pedsim/process_pedsim.ipynb) · [Original pair summaries](https://github.com/hringbauer/ancIBD/blob/96cba990b29fde5b0e2a8275a05463a34e86e898/package/ancIBD/IO/ind_ibd.py)

**A missing input or unavailable original release returns SKIP3.** Restore the named file or install the requested release, then use a new output path. Invalid pedigrees, maps and options return FAIL2. A summary with no passing segments writes an actionable warning to `WARNINGS.md`. [Native package checks](BUILD.json) · [Upstream installation and checks](ORIGINAL.md)

A 22-autosome human-map comparison tested 512 independent families per model. For each crossover model, both engines produced 45,056 parent–offspring segments spanning their chromosomes. The eight full-sibling count and length distributions met the prespecified comparison limits. Both implementations passed 130 analytic Poisson checks each across 11 relationship classes and five length cutoffs. [Two-model comparison](ORIGINAL-NATIVE-MODELS.json) · [Native Poisson controls](THEORY-NATIVE.json) · [Upstream Poisson controls](THEORY-UPSTREAM.json) · [Study figures and workbook](PAPERS.md)
