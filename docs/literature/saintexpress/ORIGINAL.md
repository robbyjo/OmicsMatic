# Original SAINTexpress spectral-count scoring

P032 used SAINTexpress 3.6.1 on spectral counts from human T-cell MED12 pulldowns and rabbit IgG controls, retaining candidate interactions at BFDR ≤ 0.05. The scoring command starts from the counts. The upstream examples use an independently measured human TIP49 complex experiment with 35 test purifications, 27 baits, 1,207 preys and nine virtual negative controls. The authors describe how they condensed 35 negative purifications into those controls. [P032 methods](https://doi.org/10.1038/s41586-024-08314-y) · [TIP49 experimental and statistical protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC3446209/)

## Install and run

The exact release includes spectral-count executables for Linux x86-64 and Windows x64. The installer verifies the original ZIP length and SHA-256, the executable’s platform-specific SHA-256 and the program’s own version and spectral-count help text. The source declares GPL version 3 or later in the application’s two main programs. The distribution includes third-party libraries with their own notices. [Original release](https://sourceforge.net/projects/saint-apms/files/SAINTexpress_v3.6.1__2015-05-03.zip/download) · [Exact GCS restoration command and checksum](ORIGINAL-REFERENCES.json)

~~~sh
python tools/literature/saintexpress/runtime_install.py \
  --archive SAINTexpress_v3.6.1__2015-05-03.zip --prefix ./saint-3.6.1

java -jar omicsmatic.jar saintexpress score-original \
  --interactions inter.dat --prey prey.dat --bait bait.dat \
  --binary ./saint-3.6.1/SAINTexpress-spc --out ./scored
~~~

Use the installed .exe on Windows. The installer also accepts --download in place of --archive. A preexisting installation can be selected with --binary, the SAINTEXPRESS_SPC environment variable, or a SAINTexpress-spc executable on PATH. A new output directory is required. A missing installation, different version, or intensity executable produces SKIP3 and installation guidance.

## Inputs and outputs

All three input tables use tabs and have no header.

| Table | Ordered fields | Source interpretation |
| --- | --- | --- |
| inter.dat | run ID, bait ID, prey ID, spectral count | Nonnegative whole counts. An explicit test row with zero retains that pair in the scored table. An absent observation contributes zero to the count matrix. |
| prey.dat | prey ID, optional length or gene name, optional gene name after length | A numeric second column sets length and uses the prey ID as the gene name. A nonnumeric second field names the gene. With three columns the order is ID, numeric length, gene. The gene name is used to identify bait self-interactions. |
| bait.dat | run ID, bait ID, run type | The case-sensitive run types are T for target and C for control. Replicates share a bait ID and have distinct run IDs. |

Control-only pairs have no test entry to score. For an observed prey whose gene equals the bait ID, SAINTexpress zeroes its test counts and retains the reported pair. If the same run/prey cell occurs twice, the original engine uses the last count. The adapter records a warning. The shared reader checks for a compatible bait assignment, identifies missing run or prey IDs, and catches counts and sums exceeding the original’s integer representation.

The optional --ncounts R selects the highest R target replicate counts for probability calculation. --ncontrols L selects the highest L available controls per prey. Both default to 100. --frequency defaults to 0.5 and must be strictly between zero and one. In 3.6.1 the implementation calculates a frequency-dependent mask but its scoring code does not consume that mask. Both ordinary and topology-enabled direct fits produced identical outputs at 0.5 and 0.15. For --known-interactions the source discards a header and reads a term ID and its space-separated member prey IDs from the first two tab-delimited columns. Co-membership provides a prior for the topology fit. P032 does not report a supplied topology file or numerical settings for R, L or frequency.

The original 17-column list.txt retains source formatting, including pipe-separated replicate counts, two-decimal displayed scores, the Bayesian false discovery rate (BFDR), and any source-reported nonfinite log odds. The adapter validates the exact set of reported bait/prey pairs and reports undefined probability rows. The original.log contains the model fit messages and source invocation. The manifest records parameters and input hashes. Invalid options or inputs, timeouts and absent or incomplete result tables yield FAIL2. The genuine 3.6.1 executable returns zero without writing list.txt for an invalid frequency. The adapter checks both the arguments and the result.

## Qualification

The original default TIP49 fit reports 5,521 bait–prey rows. At its printed BFDR ≤0.05, 1,666 pass, including 49 at exactly 0.05. Selecting the highest target replicate changes the number passing to 2,821. Using the two highest controls per prey gives 1,191. On the declared artificial prior, 1,119 topology average probabilities change.

The paired driver invokes the original executable directly and via the production Java entry point. It compares the entire list.txt byte-for-byte for full TIP49 default, frequency, top-target, top-control, combined-parameter and topology runs. The topology sensitivity comprises declared artificial memberships over the original measured counts. An independent small count control covers an explicitly observed zero, a control-only prey, gene-name self-interactions and repeated counts.

~~~sh
python tools/literature/saintexpress/runtime_qualify.py \
  --archive SAINTexpress_v3.6.1__2015-05-03.zip \
  --binary ./saint-3.6.1/SAINTexpress-spc --jar omicsmatic.jar --out ./paired-check
~~~
