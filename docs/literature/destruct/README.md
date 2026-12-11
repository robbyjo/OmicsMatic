# DeStruct joint calling and breakpoint review

Use `destruct call` to discover structural variants jointly from aligned libraries. Use `destruct review` to identify population-specific predictions and examine supporting fragments or cells. The native `region-summary` command reproduces regional counts, plotted event locations and deletion-overlap tests from the human COLO320DM study. [Study and measurements](PAPERS.md)

**Warnings and required action.** A skipped analysis returns exit code 3 (`SKIP3`). Restore the input named in `WARNINGS.md`, or install the upstream caller when running `call`. An invalid input, upstream failure or timeout returns exit code 2 (`FAIL2`). Inspect `WARNINGS.md` and, for an attempted original run, `original.log`. Correct the cause and choose a fresh output directory. Successful upstream runs can also report warnings in the log. Keep each BAM, its reference, the library order, and the Python caller configuration together when reproducing a call.

## Call aligned libraries together

Prepare a tab-separated sheet with the following header. Relative BAM paths resolve from the sheet's directory. Use a distinct library name and BAM path on each row.

```tsv
library	bam
tumour	input/medium.bam
normal	input/normal.bam
```

```sh
java -jar omicsmatic.jar destruct call --samples libraries.tsv \
  --reference /data/destruct-reference --caller-config /data/chromosomes.py \
  --executable /opt/destruct/bin/destruct --max-jobs 1 --out joint
```

Install DeStruct with its runtime dependencies in a compatible Linux environment, or point `DESTRUCT_EXECUTABLE` at your installation. Prepare a reference for the BAM assembly with the upstream reference workflow or restore the published benchmark reference. Supply trusted Python code for `--caller-config`. For the benchmark, the configuration names the three chromosomes in the BAM sequence dictionary. Outputs include `breakpoints.tsv`, `libraries.tsv`, headerless `reads.tsv`, and a manifest. Upstream software and reference payloads are obtained separately. [Original caller and installation](https://github.com/amcpherson/destruct/tree/fb57c62ba572af744f4f464581d20e85b3075907) · [Benchmark, exact versions and references](ORIGINAL.md)

## Review existing calls

A population roster has tab-separated `library` and `population` columns, with one assignment per library. For the published COLO320DM inputs, the `p011` profile supplies the authors’ four assignments.

```sh
java -jar omicsmatic.jar destruct review --profile joint \
  --breakpoints joint/breakpoints.tsv --libraries joint/libraries.tsv \
  --populations library_populations.tsv --out population-review

java -jar omicsmatic.jar destruct review --profile p011 \
  --breakpoints COLO320DM__destruct_breakpoints.tsv \
  --read-cells COLO320DM-destruct-reads-cells.csv.gz --out p011-review

java -jar omicsmatic.jar destruct region-summary \
  --input p011-review/results/predictions.tsv --bins 10kb_bin_info.csv \
  --regions docs/literature/destruct/P011-REGIONS.tsv --chromosome 8 \
  --bin-start-before 130280001 --baseline T0 --out p011-regions
```

The default `num_reads` threshold selects 8,769 population-specific calls outside chromosomes 6, 8 and 13. Setting `--support-column evidence_reads` selects 10,142. The paper describes three supporting reads and leaves the field unspecified. Select the intended definition explicitly when comparing studies. [Read support by population and field](NATIVE.md)

The region command writes `events.tsv` with event membership and overlap, `counts.tsv` with per-population counts and medians, `amplicon-counts.tsv` with counts by population, chromosome and event type, and `deletion-tests.tsv` with baseline comparisons. The bars use both breakends inside the window. The location plots accept either breakend. The overlap fraction uses the distance between breakends. The command exposes the caption’s endpoint predicate and the plotting code’s full-span predicate. Both selected 2, 0, 11 and 1 small duplications in the four study populations. The deletion tests use the deposited script's two-sided alternative. The figure caption specifies one-sided tests. [Original code and figure data](https://zenodo.org/records/21725678) · [Paper and exact comparisons](PAPERS.md)

The four original study BAMs are publicly deposited and total 331,802,212,414 bytes. The paper omits the caller version, and its joint call from those BAMs remains unverified. Use the study’s deposited calls, reads, bins and script to repeat the figure comparison. The separate public two-library software benchmark exercises the caller on simulated reads aligned to the human reference. [Study inputs](STUDY-INPUTS.json) · [Read and figure checks](STUDY-AUTHOR-REPLAY.json)

On the public two-library benchmark the packaged run and the direct caller agreed across all 313 predictions, 314 library-support rows and 8,152 read ends. The deposited benchmark has the same oriented breakpoints and supporting bases. Read comments and three floating-point score columns differ from the new direct run. [Full original comparison](ORIGINAL.md) · [Packaged comparison](UPSTREAM-VALIDATION.json)

## Regenerate the deposited study figures

Use the archived author program to repeat the interval analysis, statistics and plotting in its recorded package environment. The project adapter checks the released inputs, runs the original code and compares the resulting figures with the deposit.

```sh
python tools/literature/destruct/run_study_figures.py --archive mmej-ecdna.tar.gz --out author-figures
```

A missing archive or incompatible environment produces `SKIP3` with the required input or package versions. A changed archive or failed comparison produces `FAIL2`. Choose a fresh output directory when retrying. Six packages appear directly in the figure code. Their operations and source locations are listed in the [released-code tool catalog](COMPANION-TOOLS.md). [Exact reproduction and input sources](PAPERS.md)
