# MACS3 3.0.3 HMMRATAC

Use `macs3 hmmratac` on paired-end ATAC-seq fragments to train a three-state hidden Markov model and call accessible regions. The OmicsMatic command delegates fragment processing, fitting and calling to MACS3. P023 used this subcommand. The 2019 Java HMMRATAC program is a separate implementation. [MACS3 3.0.3 command](https://github.com/macs3-project/MACS/blob/8a833cf29e7357311ae6dc34d69175be5702b0ba/MACS3/Commands/hmmratac_cmd.py)

## Installation and inputs

The qualification environment uses Linux x86_64, CPython 3.12, C and C++ compilers, Python development headers, the standard `venv` module and system pip with `--python` support. The installer downloads thirteen SHA-256-verified distributions, builds into a new private environment and checks each version. Use `--verify` to check an existing copy. The CLI also accepts an independently installed `macs3` 3.0.3 executable. [Installer](../../../tools/literature/macs3_hmmratac/runtime_install.py) · [Environment lock](../../../tools/literature/macs3_hmmratac/runtime_lock.json) · [Original source and submodule verification](ORIGINAL-SOURCE.json) · [Clean-install test results](ORIGINAL-INSTALLER.json)

```sh
python3.12 tools/literature/macs3_hmmratac/runtime_install.py --env "$PWD/macs3-env"
python3.12 tools/literature/macs3_hmmratac/runtime_install.py --env "$PWD/macs3-env" --verify
java -jar omicsmatic-0.4.1.jar macs3 hmmratac --macs3 "$PWD/macs3-env/bin/macs3" \
  --input fragments.bedpe.gz --format BEDPE --save-training-data --save-states \
  --save-likelihoods --name atac --out atac-results
```

Supply paired alignments with `--format BAMPE` or genomic fragments with `--format BEDPE`. MACS3 BEDPE contains chromosome, fragment start and fragment end, with one line per paired fragment. These two formats form the original public CLI. The default emission is Gaussian. `--hmm-type poisson` selects Poisson emissions. `--modelonly` fits a reusable model. `--model FILE` decodes with a saved model. `--training BED` supplies training regions. `--cutoff-analysis-only` reports possible fold-enrichment cutoffs. [Original CLI definitions](https://github.com/macs3-project/MACS/blob/8a833cf29e7357311ae6dc34d69175be5702b0ba/bin/macs3)

## Outputs and warnings

`NAME_accessible_regions.narrowPeak` contains the open portion of a contiguous nucleosomal–open–nucleosomal triplet. Version 3.0.3 applies a strict greater-than test to the *whole triplet* for `--minlen`, drops the final qualifying open interval in its peak writer, then refines summits and scores on its enrichment track. It assigns the open label to the state with the largest sum of fitted emissions. Examine fitted means and state tracks when a high nucleosomal signal could affect this ordering. [Upstream assignment and peak writer](https://github.com/macs3-project/MACS/blob/8a833cf29e7357311ae6dc34d69175be5702b0ba/MACS3/Commands/hmmratac_cmd.py)

An empty peak file can be a successful outcome. Check state labels, enrichment, fragment sizes, coverage and `--minlen`. If automatic training finds no regions, inspect its recovered report at `diagnostics/NAME_cutoff_analysis.tsv` when available, or run cutoff analysis. Review `--lower` and `--upper` or supply independently chosen training regions. A successful cutoff-only invocation of this release exits the original executable with status 1. OmicsMatic checks the expected table and records the original status. Unavailable runtimes skip analysis with exit 3. Input or training failures return exit 2. Read `WARNINGS.md` and `analysis-status.json` in the output directory.

## Measured yeast benchmark

The release includes a budding-yeast paired ATAC-seq BAM and the corresponding fragment table from SRR1822137. Its regression script defines eight comparisons covering both formats, Gaussian and Poisson emissions, and reusing explicit training regions or a saved model. The authors accept an interval Jaccard greater than 0.99 when peak files differ. The qualifier records exact bytes and interval agreement separately. Additional synthetic controls exercise a positive profile, a zero-peak decode, model-only and cutoff-only modes, and failed training. [Author test script](https://github.com/macs3-project/MACS/blob/8a833cf29e7357311ae6dc34d69175be5702b0ba/test/cmdlinetest) · [Reference recovery](ORIGINAL-REFERENCES.json) · [Scientific verifier](../../../tools/literature/macs3_hmmratac/runtime_qualify.py)

The released fragment table contains 467,908 fragments. Both formats and both reuse modes produced 1,605 Gaussian peaks and 1,167 Poisson peaks. Compared with the archived narrowPeak files, all scores and genomic summits agreed. The Gaussian intervals matched exactly. One Poisson interval began at chrVI:183720 versus the archived 183710, giving a base-pair Jaccard of 0.99996559. The archived track header and peak-name prefix also differ. Both models trained on 44,757 bins across 195 regions. The designed positive profile returned 39 peaks from 40 open cores. [Original run](ORIGINAL-DIRECT.json) · [Column-by-column comparison](ORIGINAL-DEPOSITED-PEAKS.json)

The packaged command reproduced all 55 scientific files from the twelve successful cases byte for byte. On the failed-training control, it returned exit 2 and preserved all 96 diagnostic rows unchanged. [Packaged qualification](ORIGINAL-QUALIFICATION.json)

```sh
python3.12 tools/literature/macs3_hmmratac/runtime_references.py \
  --out yeast-reference --receipt yeast-references.json
python3.12 tools/literature/macs3_hmmratac/runtime_qualify.py \
  --reference yeast-reference --macs3 "$PWD/macs3-env/bin/macs3" --out yeast-direct
python3.12 tools/literature/macs3_hmmratac/runtime_qualify.py \
  --reference yeast-reference --macs3 "$PWD/macs3-env/bin/macs3" --out yeast-packaged \
  --baseline yeast-direct --jar /path/to/omicsmatic-0.4.1.jar
```
