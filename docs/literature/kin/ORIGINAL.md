# KIN original software and controls

The pinned KIN release ran on the authors’ simulated pedigree and on six generated BAM libraries. The three original output tables retain model likelihoods, posterior IBD fractions, and the relationship bins reported by the authors. Study-specific inputs, settings and results have separate records in this directory. [Original project](https://github.com/DivyaratanPopli/Kinship_Inference/tree/730066c8d5da174692c5fc66b7a276147e3a705f)

## Restore the two original commands

On Linux x86-64, use the location of this checkout for `PROJECT`. The current deployed Python location and package-source checksums are recorded in `RUNTIME.json`. Both Python distributions report version 0.1.0. The authors named their installation environment `kin-3.1.3`. The explicit Conda lock captures the 59 Linux packages that ran these tests.

```bash
set -eu
PROJECT=$(pwd)
SCRIPTS=$PROJECT/tools/literature/kin
DOCS=$PROJECT/docs/literature/kin
W=$(mktemp -d)
cd "$W"
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/kin/730066c8d5da174692c5fc66b7a276147e3a705f/Kinship_Inference-730066c8d5da174692c5fc66b7a276147e3a705f.tar.gz#1796545141021366' upstream.tar.gz
printf '%s  upstream.tar.gz\n' 68a6561522efb6b36665d8fc61e5aff802ab1a6c90f2aa9c266cc6766141649e | sha256sum -c -
tar -xzf upstream.tar.gz
SRC=$W/Kinship_Inference-730066c8d5da174692c5fc66b7a276147e3a705f
RT=$W/runtime
micromamba create -y -p "$RT" -f "$DOCS/conda-linux-64.txt"
export PATH=$RT/bin:$PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python -m pip install --no-deps --no-build-isolation "$SRC/pypackage/kin" "$SRC/pypackage/kingaroo"
python "$SCRIPTS/runtime.py" "$SRC" restored-runtime.json restored-conda.txt
```

The repository carries a GPL-3.0 licence and both Python package directories contain an MIT licence. The public original archive contains the complete `KIN_toy_example` fixture. `REFERENCES.json` records the generation, complete-object readback, byte length and SHA-256 of all 26 fixture members.

## Original pedigree inference

The pinned executable reads `target_samples.txt` and `interval.txt` from its input directory. The original fixture supplies `targets.txt`, and its README shows the older `-T` syntax. Stage the two filenames expected by this release. The simulation Snakefile specifies 10 Mb windows. All 17 original per-target HBD tables are retained. [Simulation Snakefile](https://github.com/DivyaratanPopli/Kinship_Inference/blob/730066c8d5da174692c5fc66b7a276147e3a705f/Simulations_test/Snakefile#L16)

```bash
cd "$W"
cp -r "$SRC/KIN_toy_example" toy-prepared
cp toy-prepared/targets.txt toy-prepared/target_samples.txt
printf '10000000\n' >toy-prepared/interval.txt
mkdir direct-toy
KIN -I "$W/toy-prepared" -O "$W/direct-toy" -c 12
```

**Pedigree agreement.** The release considers 136 pairs over 220 windows and ten models. At the original report’s relationship bins, 44 of 49 explicitly listed truth pairs agree. Four listed third-degree pairs were classified as second degree or unrelated. One listed fourth-degree pair was classified as third degree. The original report bins fourth and fifth degree as unrelated. The 87 pairs without individually listed truth all received that bin. `ORIGINAL-COMPARISON.json` gives each discordance and both sets of full report comparisons.

## From BAM to kinship

The deterministic `prepare_control.py` fixture contains 59,311 synthetic aligned reads, six targets and 3,200 SNPs across 50 windows on numeric chromosomes 1 and 2. The five BED fields specify chromosome, zero-based start, end, reference allele and alternate allele. Two direct preprocessing runs exercise existing indexes and de novo sorting, ROH estimation, and per-target contamination correction. The known-divergence control uses six explicit percentages from 1 to 6 and divergence 0.21. The uncorrected run supplies the complete scientific inputs for a separate 15-pair inference. The test data exercise software behavior without estimating a study population.

```bash
cd "$W"
python "$SCRIPTS/prepare_control.py" "$W/bam-control" >bam-control.json
mkdir direct-prepare direct-corrected direct-infer-control
B=$W/bam-control
(cd direct-prepare && KINgaroo -bam "$B/bams" -bed "$B/panel.bed" -T "$B/targets.txt" -cnt 0 -s 0 -r 1 -c 4 -N 2 -t 10 -i 1000000)
(cd direct-corrected && KINgaroo -bam "$B/bams" -bed "$B/panel.bed" -T "$B/targets.txt" -cnt .21 -cest "$B/contamination.tsv" -s 1 -r 0 -c 4 -N 2 -t 10 -i 1000000)
KIN -I "$W/direct-prepare" -O "$W/direct-infer-control" -c 6
python "$SCRIPTS/summary_edges.py" "$W/edges"
python "$SCRIPTS/packaged_controls.py" "$W" /absolute/path/omicsmatic.jar "$W/qualified"
python "$SCRIPTS/compare.py" "$W" "$W/qualified"
python "$SCRIPTS/compare_edges.py" "$W/qualified"
```

All reports are checked by column identity, pair order and value. Every original and packaged HMM likelihood, posterior and Viterbi state file is checked by shape and full bytes. For the two preprocessing settings, the checks include every retained scientific text output, all decoded alignment records, header fields outside the invocation command line, and indexed per-chromosome fetches. Relative input paths in recorded samtools command lines affect BAM bytes and index offsets.

**Interpreting a warning.** The original summary assigns one segment when it observes zero IBD1 windows. It can report a numerical-looking class and three fractions near one third for a pair with only `-Inf` likelihoods and `-9` posteriors. Consult the adapter’s `pair-status.tsv` or native `pair-diagnostics.tsv` before quoting a call. More overlapping data are needed for an insufficient-overlap pair. For tied outside-degree candidates, original Python hash order can change the printed runner-up. Compare all ten scores for those pairs. With the authors’ pandas 1.3.1, the displayed first-degree within-class log-likelihood ratio retained full precision in both the first-degree-only and mixed controls. `SUMMARY-EDGES.json` records the original and native outcomes.
