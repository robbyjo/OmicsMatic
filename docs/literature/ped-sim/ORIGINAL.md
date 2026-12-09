# Original ped-sim for P078

P078 compared long identity-by-descent segments observed in ancient individuals with segments from simulated human pedigrees. That Figure 3b comparison uses the original simulator’s IBD output without supplying founder genotypes. The project also qualifies the upstream phased-VCF mode on modern, public founder haplotypes as a separate tool check. [P078 paper](https://doi.org/10.1038/s41588-023-01582-w) · [Ped-sim method](https://doi.org/10.1371/journal.pgen.1007979)

## The three reported versions

| Study evidence | Reported upstream version | Recoverable original |
|---|---|---|
| Article, Code availability | 1.4, 20 January 2022 | Published release `86937a333b901211bd705219fca6f4df5ae751fa`. This is the adapter default. |
| Saved parent–offspring, sixth-degree through a full-sibling link (av5), and full-sibling notebook output | 1.1.16, 8 February 2021 | The authors’ version-header commit is `c7e74da4cdc3328623b1e8801c9cf4f5f16378e3`. Select `--release 1.1.16` and its binary. |
| Supplementary Note 8 | 1.0.6 | **SKIP3.** No corresponding source or release was identified. All four official upstream branches trace the relevant change directly from 1.0.5 to 1.1. An authentic 1.0.6 distribution is needed to validate this version. |

The study notebook gives seeds 3075670188, 1933301268 and 3038461378 respectively for its three saved runs. Its saved banners identify the executable version used for those runs. The exact DEF files and raw segment outputs were outside the deposited notebook tree. A user can rerun the study’s saved scenarios only to the extent that its inputs are available or explicitly reconstructed. [Official 1.4 release](https://github.com/williamslab/ped-sim/releases/tag/v1.4) · [1.1.16 version-header change](https://github.com/williamslab/ped-sim/commit/c7e74da4cdc3328623b1e8801c9cf4f5f16378e3) · [1.0.5 to 1.1 change](https://github.com/williamslab/ped-sim/commit/65beb6b08b0aef733e736f878dddaf8c5e878862) · [Study notebooks](https://github.com/hringbauer/ancIBD/tree/96cba990b29fde5b0e2a8275a05463a34e86e898/notebook/pedsim) · [Supplementary Note 8](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/41588_2023_1582_MOESM1_ESM.pdf#page=24)

## Install and run

Both upstream sources include the GNU GPL v3 license. The project’s installer downloads the source archive for the chosen commit, verifies its SHA-256 and the license, builds the unmodified release, and verifies its version banner. The qualified Linux host used GNU C++ 13.3.0, make 4.3, Boost 1.83 and zlib development headers. The installer uses Python 3.12 or later. Each executable is installed to a new path. Source archive hashes and the two host binary hashes are given below. [1.4 license](https://github.com/williamslab/ped-sim/blob/86937a333b901211bd705219fca6f4df5ae751fa/LICENSE) · [Upstream usage and input formats](https://github.com/williamslab/ped-sim/blob/86937a333b901211bd705219fca6f4df5ae751fa/README.md)

| Version | Source archive SHA-256 | Qualified host binary SHA-256 |
|---|---|---|
| 1.4 | `29c3e99ec10cacc40ab45f4c8136ba2652c7b059e640297436963144853c91cb` | `21f78db315ef9fc65038091470b3e216dcd2da0da26fd637e9b809e9faba3929` |
| 1.1.16 | `93477a3b2bc2afbc5430e4bfd35d1a65094dddbed259a88ec57c84003745a31e` | `e1a4e1ff7638384bce78e6b25bd439dba9f769bd3033ee3c041ef2b38997c128` |

```sh
python3 tools/literature/ped-sim/install_original.py --release 1.4 --output /path/to/bin/ped-sim-1.4
python3 tools/literature/ped-sim/original_references.py /path/to/references
java -jar omicsmatic.jar ped-sim simulate-original \
  --ped-sim /path/to/bin/ped-sim-1.4 --release 1.4 --def family.def \
  --map /path/to/references/refined_mf.simmap --interference /path/to/references/nu_p_campbell.tsv \
  --seed 3075670188 --fam --out new-pedigree-run
```

The other crossover choices are `--poisson` and `--fixed-crossovers FILE`. Fixed crossover rows specify a proband label, M or P, chromosome and physical position. The simulator assigns complete observed meiosis patterns by parental sex. With a phased VCF, `--retain-phase` preserves phased calls, `--error-rate 0 --missing-rate 0` preserves the copied alleles, and `--founder-ids` writes the original-to-simulated founder correspondence. `--breakpoints` retains founder-haplotype transmissions. The upstream defaults for error and missingness are both 0.001. Input founder genotypes must be phased and nonmissing, with chromosomes in map order. Supplied options are checked against the selected version’s usage text. The adapter records input and binary SHA-256 values, the actual seed and the resulting segment counts.

The nine tab-delimited columns in `simulation.seg` are the two person IDs, chromosome, inclusive start and end in bp, state (IBD1, IBD2 or HBD), genetic start, genetic end and length in cM. HBD describes autozygosity in an individual. The original uses the mean male and female genetic coordinates for autosomal reporting. Adjacent raw intervals meet at consecutive physical bases. `simulation-everyone.fam` describes every person in the pedigree, including any unprinted relatives. Match genotype sample IDs to it before using a pedigree as a genotype companion file.

**If the selected binary is missing or mismatched, the command exits 3 and writes setup instructions to WARNINGS.md.** For an invalid model, unsupported option, input error or simulator failure, exit 2 identifies what to correct. The output path must be new. An empty segment table or a header-only output VCF produces a visible warning. Original logs accompany successful analyses.

## Human references

The pinned Bhérer GRCh37 map is the refined full-sample map. The upstream recipe joins the matching physical markers in the male and female maps for chromosomes 1–22. This yields 833,776 ordered markers. The two historical ped-sim source snapshots contain identical Campbell interference parameters for those chromosomes. Exact-generation commands and full readback receipts cover the raw map, derived exchange and parameter table. The existing 503-person Phase 3 EUR founder panel has its own immutable reference record. [Bhérer et al. maps](https://doi.org/10.1038/ncomms14994) · [Map author’s source archive](https://github.com/cbherer/Bherer_etal_SexualDimorphismRecombination/tree/0456f74ab8a2dce4d5172914bb799ff3d26d0b43) · [Campbell parameters](https://github.com/williamslab/ped-sim/blob/86937a333b901211bd705219fca6f4df5ae751fa/interfere/nu_p_campbell.tsv) · [Map and parameter generations](ORIGINAL-REFERENCES.json) · [Public founder panel generation](../ibdseq/STUDY-REFERENCES.json)

## Scientific controls

Independent direct runs used 32 outbred nuclear families with two parents and two children per family. Each model produced exactly 2,816 parent–offspring IBD1 segments, one per parent–child pair per autosome. These simulations used the public human map and an explicit seed. They do not represent ancient participants. The two release builds agreed on these scientific controls.

| Full-genome model | All segments | Sibling IBD1 | Sibling IBD2 | Sibling IBD1 cM | Sibling IBD2 cM |
|---|---:|---:|---:|---:|---:|
| Poisson | 6,461 | 2,447 | 1,198 | 53,237.371875 | 26,264.164324 |
| Campbell interference | 6,569 | 2,497 | 1,256 | 53,302.709703 | 25,969.981241 |

A fixed-crossover control on chromosome 3 used predetermined crossover positions and the original sex-matched pattern assignment. A separate synthetic consanguineous pedigree produced 86 IBD1, 39 IBD2 and 10 HBD segments. All 10 HBD records paired the individual with itself. A separate genotype control drew on 48 real phased founder candidates at 1,941 public chromosome 3 sites. Four simulated families contained eight children and 16 people in total. Both original releases passed 15,528 child–parent genotype checks each with zero Mendelian inconsistencies. Each comparison reruns the direct release and its packaged adapter using identical inputs and seed, then compares the scientific files, including FAM, segment, breakpoint, founder mapping and decompressed phased VCF where requested. The receipt includes per-product hashes. [Packaged qualification](ORIGINAL-QUALIFICATION.json)

### Independent Java crossover distributions

For each crossover model, the separate random samplers simulated 512 nuclear families on the same 22 autosomes. The test used an independent random seed for each implementation. In every model and implementation, all 45,056 parent–child chromosome records covered the complete chromosome in IBD1. Per sibling pair, the comparison evaluated counts and total cM for IBD1 and IBD2. The criteria set before running Java were a mean difference within five pooled standard errors and an empirical two-sample CDF distance within the simultaneous envelope at family-wise α = 0.001 across eight comparisons. All eight passed both checks. The largest mean difference was 1.198 pooled standard errors. The largest CDF distance was 0.04883. [Per-model and per-metric statistics](ORIGINAL-NATIVE-MODELS.json)

To repeat, install both versions and build the map as above. Use the `eur-matched.vcf.gz` exact-generation restore in the linked founder panel manifest. Supply the same arguments to both phases, and add the candidate JAR and its known digest for the second phase.

```sh
python3 tools/literature/ped-sim/original_qualify.py direct \
  --references /path/to/references --work /path/to/new-work \
  --v14 /path/to/bin/ped-sim-1.4 --v1116 /path/to/bin/ped-sim-1.1.16
python3 tools/literature/ped-sim/original_qualify.py verify \
  --references /path/to/references --work /path/to/new-work \
  --v14 /path/to/bin/ped-sim-1.4 --v1116 /path/to/bin/ped-sim-1.1.16 \
  --jar /path/to/omicsmatic.jar --jar-sha256 "$JAR_SHA256" --receipt /path/to/new-receipt.json
```
