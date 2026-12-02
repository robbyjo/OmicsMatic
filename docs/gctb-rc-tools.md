# Annotated common-variant weights with SBayesRC

Use the packaged Java entry point to estimate SNP weights from GWAS summary statistics, a matched LD eigen reference, and a SNP annotation table. It invokes GCTB 2.5.5 on Linux x86_64. Verification of a complete saved fit also runs on Windows.

```sh
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.GctbRcToolsCli --help
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.GctbRcToolsCli --fit-weights /absolute/path/to/gctb /data/matched-ld /data/gwas.ma /data/annotations.tsv /work/new-fit
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.GctbRcToolsCli --verify /work/new-fit
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.GctbRcToolsCli --replay /work/new-fit /absolute/path/to/gctb /work/new-replay
```

Supply a new output directory. The workflow captures its inputs and uses the original default annotated RC fit with one thread. GCTB chooses the eigen threshold and runs its default chain. The Java verifier checks the files for all five scientific outputs, LD and SNP axes, GWAS effect alleles, finite SNP estimates, mixture probabilities and annotation memberships. Fresh replay compares every scientific output byte. The resulting effect estimates and inclusion probabilities are in `worker/fit.snpRes`. The audit checks table consistency. Convergence and study-specific predictive accuracy require separate evaluation.

**The tutorial has one undefined annotation uncertainty estimate.** GCTB prints `-nan` for the standard deviation of `AnnoCondProb_p4`, annotation `Intercept`, in `fit.parSetRes`. For a full-fit check, select `--fit`; this tutorial exits 2. For the common-variant scoring use, select `--fit-weights`. This requires finite values across the complete SNP output and reports every undefined supplemental annotation SD in the terminal, `WARNINGS.md` and `RESULT-SCOPE.txt`. Exclude those annotation estimates from inference. The original values stay in the saved files. Replay inherits the selected result scope.

**Input requirements.** Supply a 2.5.5 eigen reference prepared against the selected GWAS summary. It must contain `snp.info`, `ldm.info` and the eigen file for every listed block. GWAS columns are `SNP A1 A2 freq b se p N` in order (the tutorial uses `BETA` for `b`). Annotations begin with `SNP Intercept`, with intercept equal to one and unique SNP IDs. Every LD SNP needs both a matching GWAS allele pair and an annotation. Inspect GCTB's reported allele flips and the GWAS/LD allele orientation before using weights. The tutorial reports 15,878 flips. PIP is the complement of the posterior probability of the first mixture component at the precision printed by GCTB.

**Warnings and recovery**

| Outcome | Action |
|---|---|
| Exit 3, analysis skipped | Use an authorized Linux x86_64 host with the exact executable, matched reference, summary and annotations. If installation or access is unavailable, skip the dependent analysis. |
| Exit 2, analysis failed | Inspect `FAILURE.json` in the newly created output, and any logs in `worker/`. Resolve malformed data, flagged SNPs, numerical failure or insufficient capacity and rerun in a new directory. For an existing output or saved verification failure, read the terminal diagnostic. |
| Verified result | Require `COMPLETED.json` and a successful `--verify` before consuming weights. Use `--replay` for a fresh original fit. |

## Reproducing the tutorial control

Use Linux x86_64, Python 3.11 or newer, GCS read access and an empty work directory with 4 GiB free. The setup helper downloads the checksum-pinned MIT release into a private directory or reuses the exact existing executable. The original ZIP is 2,294,269 bytes, SHA256 `ccc2752e1bc0d4a210bd9592d07c44468891677f8b2d5fc0a37aa2119c24c61f`. The executable is 5,518,608 bytes, SHA256 `649123c2fefacc23aa71c6537c9226b5a69f06f6045863672118009cbe680346`. [Original GCTB distribution](https://gctbhub.cloud.edu.au/software/gctb/)

```sh
python3 tools/literature/gctb255/tutorial_rc.py \
  --provider /work/gctb255 --output /work/tutorial \
  --original docs/literature/gctb205-source-audit/TUTORIAL-REFERENCE-GCS.json \
  --derived docs/literature/gctb205-source-audit/TUTORIAL-DERIVED-REFERENCE-GCS.json
```

The original control restores the tutorial panel, block map, simulated summary and annotation data. It makes block LD, decomposes LD against the actual summary and fits RC using the original commands. The panel has 378 people and 15,938 SNPs. The tutorial's MAF selection retains 15,878 for the GWAS and the matched LD. This reference covers the chromosome 22 tutorial only. Select appropriate population, variant and genome-build references for other studies. [Pinned upstream tutorial](https://github.com/jianzeng/GCTB/blob/cc7fa7d765c83a89c6375946cf77fe50ba1a317e/tutorial/GCTB_tutorial.Rmd)

To restore the precomputed matched LD, download the exact generation, verify its size (14,264,320 bytes) and SHA256, then extract into a new directory. The receipt records the checksums of both metadata files and all 26 eigen blocks, the GCS checksums and the complete download verification. [Reference receipt](literature/gctb255-validation/LD-GCS.json)

```sh
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/gctb-2.5.5/chr22-tutorial-cc7fa7d7-matched-v1/matched-eigen.tar#1796215364869980' matched-eigen.tar
echo '8f765f005072ac2ad9ed8ba2fb98beb73092a216bc890b1203e1ff38264304a5  matched-eigen.tar' | sha256sum --check - &&
  mkdir matched-ld && tar -xf matched-eigen.tar -C matched-ld
```

## Paper coverage

The original tutorial has 7,398 nonzero printed SNP effects and 8,480 zero printed effects with positive PIP. Across all 15,878 rows the largest difference between PIP and `1 − Pi1` is 0.0000005. The upstream command, Java scoring workflow and fresh replay produced identical scientific files. Windows verified the saved fit and rejected a corrupt last-row PIP, an incorrect full-fit label and a concealed SD warning. [Tutorial checks](literature/gctb255-validation/TUTORIAL-CHECKS.json) · [Provider identity](literature/gctb255-validation/PROVIDER.json) · [Linux qualification](literature/gctb255-validation/QUALIFICATION.json) · [Windows checks](literature/gctb255-validation/WINDOWS-CHECKS.json)

P141 used SBayesRC for common-variant weights alongside PRS-CS, then combined common- and rare-variant scores. The paper leaves its GCTB edition, exact LD, annotations and command unspecified. Version 2.5.5 is an explicit choice for new analyses. The included validation uses public tutorial data. The rare-variant weighting and combined prediction analysis remain separate. [Paper](https://doi.org/10.1038/s41588-026-02705-9) · [Paper-role census](literature/gctb205-source-audit/SOURCE-REVIEW.json) · [SBayesR 2.05beta and outstanding work](gctb205-pending.md)
