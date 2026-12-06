# AmpliconArchitect for human tumor genomes

OmicsMatic runs the original focal-amplification reconstruction, exports the read-count model fitted to each breakpoint graph, and provides Java operations for estimating edge copy numbers, inspecting paths, and comparing tumor breakpoints with genomic annotations. Choose the human assembly used for alignment and seed calling. [Original software](https://github.com/AmpliconSuite/AmpliconArchitect) · [Paper uses and comparisons](PAPERS.md)

## Reconstruct an amplicon

```sh
java -jar omicsmatic.jar ampliconarchitect run-original \
  --bam sample.bam --seeds sample_AA_CNV_SEEDS.bed --reference GRCh38 \
  --data-repo /references/AA --source /software/AmpliconArchitect-1.6.r2 \
  --python /software/aa-env/bin/python --mode FULL --extend EXPLORE --out sample-aa
```

The default uses release 1.6.r2 and its original Clarabel optimizer. Install the authors' Python dependencies and the Clarabel package in the selected interpreter. Supply the upstream checkout or its `src` directory. The distributed source identifiers bind the worker to the referenced release. The University of California terms permit research, educational and nonprofit use with the original notices. [Pinned 1.6.r2 source](https://github.com/AmpliconSuite/AmpliconArchitect/tree/c3350be450bd24bbd34891428be1dce1c78a059b) · [Verified runtime and reference installation](ORIGINAL.md)

Place `file_list.txt`, the indexed FASTA and the corresponding annotation files under `--data-repo/<assembly>/`. Supported human assemblies are hg19, GRCh37 and GRCh38. Provide indexed coordinate-sorted tumor alignments and BED seed intervals in the same assembly. The worker compares the seed contigs and lengths in the BAM and FASTA. Supply `--coverage-bam` or `--coverage-bed` when the study uses separate background coverage information. By default, the modern run derives its statistics in the current analysis. To use a known original cache, pass `--coverage-stats`. The worker copies it into a private working directory and the upstream software checks whether the entries apply.

| Option | Scientific effect |
| --- | --- |
| `--mode FULL` | Fit breakpoint graphs, decompose their walks, and draw SV views. `BPGRAPH`, `CYCLES`, and `SVVIEW` select the corresponding original stages. |
| `--extend EXPLORE` | Search for intervals connected to the input seeds. `CLUSTERED` groups the provided intervals into one amplicon. `UNCLUSTERED` treats each seed separately. |
| `--downsample` | Set target coverage. The upstream default of 0 targets 10× for higher-coverage BAMs. Use −1 for full coverage. |
| `--pair-support`, `--foldback-support`, `--insert-sdevs` | Control paired-read breakpoint evidence and the insert-size threshold. Omitting an option uses the release's own setting. |
| `--sv-vcf` | Supplement the internal breakpoint evidence with existing structural-variant calls. `--sv-all-filters` and `--sv-single-ended` expose the corresponding upstream switches. |
| `--timeout-seconds` | Set a wall-clock limit for an original run. Zero allows it to finish without a time limit. |

The result includes the original `aa_summary.txt` and the relevant `aa_amplicon<N>_graph.txt`, `aa_amplicon<N>_cycles.txt`, PNGs and PDFs for the selected mode. Read `original-result.json`, `manifest.yaml`, `runtime.json` and `reference-inputs.json` alongside the estimates. A graph or a circular walk alone does not establish the AmpliconClassifier class used by a paper. [Graph and walk interpretation](NATIVE.md)

### Paper-era release 1.2

P042 reported version 1.2. A surviving source revision reports exactly that version. The study did not publish its precise commit. To use that revision, add `--release 1.2 --legacy-python /path/to/python2.7` and point `--source` to the matching checkout. The controller specified with `--python` uses Python 3 and pysam for input checking. The original caller needs Python 2.7 with pysam, numpy, matplotlib and a licensed MOSEK 8 installation. Follow the reported prerequisite if this operation is skipped. [Version 1.2 source and installation requirements](https://github.com/AmpliconSuite/AmpliconArchitect/tree/446950f0cdf3c70eae42794027a5d6452594c0b3) · [P042](https://doi.org/10.1038/s41586-025-09812-3)

## Estimate copy numbers from the original graph model

```sh
java -jar omicsmatic.jar ampliconarchitect fit-flow \
  --edges sample-aa/flow-1-edges.tsv --balance sample-aa/flow-1-balance.tsv --out native-flow
java -jar omicsmatic.jar ampliconarchitect fit-flow-original \
  --edges sample-aa/flow-1-edges.tsv --balance sample-aa/flow-1-balance.tsv \
  --source /software/AmpliconArchitect-1.6.r2 --python /software/aa-env/bin/python --out clarabel-flow
```

An edge row gives its identifier, exposure coefficient `c` and observed read count. Sequence edges are numbered S1 through Sn and junction edges J1 through Jm. Each incidence row gives the constraint identifier, an edge identifier and its coefficient. Each sequence edge has a balance constraint at both ends. Retain incidence multiplicities, including repeated contributions from a fold-back junction.

Both commands estimate nonnegative copy numbers by minimizing the sum of `c × copy_number − observed × log(copy_number)` across edges, subject to flow conservation. The log term vanishes for an edge with zero observations. The original command calls the released exponential-cone implementation. Java solves the dual with damped Newton steps and a decreasing log barrier for boundary estimates. Before fitting, Java checks which edges can participate in a balanced walk. A positive read count on a structurally impossible edge fails the fit. A forced-zero edge with zero reads receives exactly zero copies. For general incidence matrices the same check uses linear feasibility. The support flags are in `flow-support.tsv`. The manifest records the numerical objective, balance residual and duality gap. See `copies.tsv` for the edge estimates. [Original likelihood and constraints](https://github.com/AmpliconSuite/AmpliconArchitect/blob/c3350be450bd24bbd34891428be1dce1c78a059b/src/clarabel_solver.py)

## Paper-specific operations

- `ampliconarchitect endpoint-bins --edges df_ecdna.tsv --tiles tiles.tsv --out NEW` implements the P042 endpoint counts. Required endpoint columns are `tumor_id`, `chrom1`, `pos1`, `chrom2` and `pos2`. Tiles have columns `chr`, `start` and `end`. Each half-open interval counts unique tumor IDs separately at endpoint 1 and endpoint 2, then adds the two counts. A tumor can contribute twice to a tile. Tile order and repeated tiles are preserved. [Authors' R analysis](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Figure_4/focal_amplifications.R#L96-L101)
- `ampliconarchitect compare-overlap --counts groups.tsv --out NEW` tests the difference between two overlap proportions. Provide two rows headed `group`, `overlap`, `total`. The default matches R's two-sided two-sample `prop.test` with continuity correction. `--correct false` selects the uncorrected test. A group with no events is valid. When the pooled variance is zero the test returns an undefined statistic and P value. [P011](https://doi.org/10.1038/s41586-026-11048-8)
- `inspect` and `junction-overlap` work directly on released graphs, paths and matched-assembly repeat tracks. Their outputs preserve original coordinates and orientation. [Formats, overlap definition and examples](NATIVE.md)

## Warnings and recovery

**Exit 3 — analysis skipped.** Read `WARNINGS.md` for the missing alignment index, input, reference, source release or installed runtime. Restore it, select the matching Python environment and choose a new output directory.

**Exit 2 — analysis failed.** Check the files named in `WARNINGS.md`, including `runtime.log` and any `original.log` or `legacy.log`. Correct the assembly mismatch, malformed graph, numerical failure or unsupported release option before retrying. If the original Clarabel engine exhausts its retry schedule, the worker reports the failure and withholds its fallback values. A successful run with warnings retains the original scientific outputs and a list of issues to inspect.
