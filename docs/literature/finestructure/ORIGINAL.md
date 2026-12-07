# Original fineSTRUCTURE controls

## Published East Asian example

Daniel Lawson's R tutorial distributes one count matrix and four outputs for an East Asian HGDP example. The MCMC header identifies fineSTRUCTURE **0.0.2**, build date October 30, 2011, seed 1, 100,000 burn-in iterations, 100,000 further iterations and sampling every 100 iterations. The archive contains 140 samples, 1,000 recorded partitions and one tree partition. Every recorded partition has 17 groups. The independent checks below use the five original files as distributed. [Author's data page](https://people.maths.bris.ac.uk/~madjl/finestructure/finestructureR.html) · [Method paper](https://doi.org/10.1371/journal.pgen.1002453) · [Data restoration](ORIGINAL-REFERENCES.json)

**Posterior co-assignment.** The tutorial's `-e meancoincidence` operation estimates how often two individuals occur in the same sampled group. We counted the 1,000 group memberships of each ordered pair and divided by 1,000. All **19,600** values matched the distributed mean-coincidence CSV exactly, including the 422 entries strictly between zero and one. The two orientations of each pair are included in these counts. [Original example walkthrough](https://github.com/danjlawson/finestructure4/blob/8b307598144e532f822c2d8dbf86d6de3fd5d3a9/examples/example4/FinestructureExample.R#L44)

**Relative copying.** The walkthrough instructs readers to compute `-e X2` from the count matrix and tree partition. For each recipient group, the documented implementation divides its total copying from a donor group by the recipient group's total copying from all donors and the number of eligible donor individuals. Within a group of size *n*, there are *n* − 1 eligible donors. A zero denominator produces zero. We evaluated these quantities using the archived sample and group labels. [Original implementation](https://github.com/danjlawson/finestructure4/blob/8b307598144e532f822c2d8dbf86d6de3fd5d3a9/finestructure/state.cpp#L942)

The recomputed 17 × 17 matrix differs from the published `mapstate.csv` in **288 of 289 entries** at its reported six significant digits. The largest absolute difference is 0.01767089346. Only the singleton group's within-group value matches. Weighting that group's published row by its eligible donor counts gives 0.98941575, whereas the supplied count matrix gives 1. The original matrix has zero self-copying at this singleton. Running the unmodified 0.0.2 executable on these same inputs confirmed both findings. Its mean-coincidence CSV matched the archived file byte for byte. Its X2 output matched the independent formula in all 289 entries at its displayed precision. The largest difference between the two six-digit X2 tables is 0.01767094. The archive does not identify how this discrepancy arose. [Independent comparison](ORIGINAL-COMPARISON.json)

## Historical inference

The complete historical MCMC schedule was also run afresh on the original 140-person matrix using the standalone 0.0.2 executable and seed 1. All 1,001 fresh draws had 17 groups. The fresh run saved an additional endpoint at iteration 100,000. Across the 1,000 draw numbers shared with the archive, 717 partitions had identical sets of named members after disregarding group and within-group ordering. Their serialized group strings all differed. The pairwise means from these aligned draws matched 19,166 of 19,600 published entries exactly. Their maximum absolute difference was 0.023, and their mean absolute difference was 0.0001357. Including the fresh endpoint yielded 19,162 exact entries and a maximum difference of 0.023031. The 2011 header gives its build date and seed, but it does not identify the compiler or GSL build. [Full-schedule checker](../../../tools/literature/finestructure/original_deposited_chain.py)

## Reproduce the comparisons

The packaged 0.0.2 adapter and the direct original executable returned identical ordered values in all 12,012 fields of the full 1,001-draw MCMC. A separate shorter run, using seed 19, returned 41 saved partitions with 492 matching fields. Its tree had 140 named tips and the complete 5,084-character Newick matched. Both original CSV extractions matched the direct program byte for byte. The native Java co-assignment matched all 19,600 published values, and the maximum absolute difference between full-precision Java X2 and the independent formula was 6.94 × 10⁻¹⁸. [Numerical results](ORIGINAL-COMPARISON.json)

Restore `FinestructureRexampledata.zip` from the versioned object in the reference receipt or the author's site. Its SHA-256 is `50dab1d64006b1dab206a2921973d75869c4d1c1a6114ff26f8c35d3bfc4dec5`. Extract its five members into a new directory. From the repository root, run the following with Python 3.11 or newer. The output JSON contains aggregate checks. [Reference receipt](ORIGINAL-REFERENCES.json)

```bash
python3 tools/literature/finestructure/original_data_compare.py example-data \
    --jar "$JAR" --legacy-bin "$LEGACY_FS" --out comparison.json
```

The first command below fits the historical 200,000-iteration schedule directly. The second runs the short chain, the inferred tree, both CSV extractions and the complete historical schedule through the packaged CLI. It checks each original iteration field and the full Newick tree against the direct program. The original executable lives in `$RUNTIME_DIR/bin/finestructure`. Both commands require new work directories.

```bash
python3 tools/literature/finestructure/original_deposited_chain.py example-data \
    --legacy-bin "$LEGACY_FS" --work direct-full
python3 tools/literature/finestructure/original_inference_compare.py \
    --inputs example-data --runtime-dir "$RUNTIME_DIR" --jar "$JAR" \
    --full-direct-xml direct-full/EastAsiaSimple.EMlinked.xml --work packaged-comparison
```

## Release provenance

**Historical standalone 0.0.2.** The author archive specifies Creative Commons Attribution–NonCommercial–NoDerivs 3.0. Its only executable target is `finestructure`. For this private academic validation, the unmodified code was built with GCC 13.3 and GNU Scientific Library 2.7. GCC required the standard POSIX declaration for `getopt`, supplied with `-include unistd.h`. All 110 C++ source and header files matched the original archive after compilation. The institutional server's 335,775-byte archive has SHA-256 `9a3780fd0ad5668324607d7706f46aebc7661f7293d4f925dc90decb39d480f6`. The build helper verifies the archive and license, and installs into a new private directory. Use the binary produced on your own system as `LEGACY_FS`. [Original source](https://people.maths.bris.ac.uk/~madjl/finestructure-old/finestructure-0.0.2.tar.gz) · [Build helper](../../../tools/literature/finestructure/original_build_legacy.py)

Bristol's official site serves both historical ZIPs. The 4.0.1 distribution contains 83 members (7,900,694 bytes), and 4.1.1 contains 84 (9,031,156 bytes). Each contains its own `fs_linux_glibc2.3` and the same two historical license notices. The 2,700-byte `LICENSE-FS` names the University of Bristol. The 2,780-byte `LICENSE-CP` names the University of Oxford. Both specify noncommercial use, third-party indemnity and conditions on transfer. The source inspected for the contemporary output formulas is pinned separately from those binary distributions. [Original distributions](https://people.maths.bris.ac.uk/~madjl/finestructure/finestructure.html) · [4.0.1 archive](https://people.maths.bris.ac.uk/~madjl/finestructure/fs_4.0.1.zip) · [4.1.1 archive](https://people.maths.bris.ac.uk/~madjl/finestructure/fs_4.1.1.zip) · [Source repository](https://github.com/danjlawson/finestructure4/tree/8b307598144e532f822c2d8dbf86d6de3fd5d3a9)

## Standalone ChromoPainterV2 example

Hellenthal's group at University College London released a separate C program and two worked chromosome 22 examples. The source at commit `8431f656c9074459a6c5c51939b3b269887ace69` is byte-identical to the file added on November 18, 2021. The July 10, 2024 change removed the repository's compiled executable. We built the 86,508-byte C source privately using the authors' command and GCC 13.3. Its SHA-256 is `f5181e4827f3b9931f881bf13ae632ba7e41c664f7a24dadd079eff4ae7578d3`. The standalone repository supplies a Creative Commons Attribution–NonCommercial–NoDerivatives 4.0 licence. The runtime reports its flags with `-h` and returns exit status 1. [Pinned standalone source and licence](https://github.com/hellenthal-group-UCL/ChromoPainterV2/tree/8431f656c9074459a6c5c51939b3b269887ace69) · [Private build helper](../../../tools/literature/finestructure/original_build_chromopainter.py)

Section 7 of the original manual supplies 20 simulated recipients with 80% Brahui and 20% Yoruba ancestry 30 generations earlier, together with 1,446 empirical donor individuals from 93 populations. Both worked examples use the full set of 2,932 haplotypes and 6,811 SNPs. The first paints all 20 recipients. The second fits the recombination and mutation parameters in 10 EM iterations for recipient indices 2 through 10, then paints those nine people. The declared mixture proportions describe the simulation. The output tables quantify copying from the available donor groups. The authors distribute inputs, commands and expected dimensions. The two commands below reproduce their runs in separate new directories. [Original worked examples, section 7](https://github.com/hellenthal-group-UCL/ChromoPainterV2/blob/8431f656c9074459a6c5c51939b3b269887ace69/ChromoPainterv2Instructions.pdf) · [Generation and upstream restore information](ORIGINAL-CHROMOPAINTER-REFERENCES.json)

```bash
mkdir direct-default direct-em
cpv2="$CP_RUNTIME/bin/ChromoPainterv2"
phase="$EXAMPLES/BrahuiYorubaSimulationChrom22.haplotypes"
map="$EXAMPLES/BrahuiYorubaSimulationChrom22.recomrates"
ids="$EXAMPLES/BrahuiYorubaSimulation.idfile.txt"
groups="$EXAMPLES/BrahuiYorubaSimulation.poplist.txt"
"$cpv2" -g "$phase" -r "$map" -t "$ids" -f "$groups" 0 0 -o direct-default/paint
"$cpv2" -g "$phase" -r "$map" -t "$ids" -f "$groups" 2 10 -i 10 -in -iM -s 3 -o direct-em/paint
common=(--release chromopainterv2 --runtime-dir "$CP_RUNTIME" --phase "$phase" --recomb "$map"
        --ids "$ids" --populations "$groups" --timeout-seconds 14400)
java -jar "$JAR" finestructure paint-original "${common[@]}" --samples 10 --out packaged-default
java -jar "$JAR" finestructure paint-original "${common[@]}" --recipient-first 2 --recipient-last 10 \
    --em-iterations 10 --estimate-ne true --estimate-mutation true --samples 3 --out packaged-em
python3 tools/literature/finestructure/original_chromopainter_compare.py --examples "$EXAMPLES" \
    --direct-root . --packaged-root . --jar "$JAR" --runtime "$CP_RUNTIME" --out worked-examples.json
```

The four original files and their checksums are recorded in the reference receipt. The population table and genetic map have verified GCS generations. The haplotypes and individual ID file remain recoverable from the original authors' pinned deposit and are retained on the authorized host. [Original example data](https://github.com/hellenthal-group-UCL/ChromoPainterV2/tree/8431f656c9074459a6c5c51939b3b269887ace69/example) · [Reference receipt](ORIGINAL-CHROMOPAINTER-REFERENCES.json)

**Measured output.** On the final packaged client, all six 20 × 93 donor matrices and the 20 EM summary rows matched the direct executable byte for byte. The ten-iteration example likewise matched across six 9 × 93 matrices, 18 regional counters and 99 EM rows containing 198 haplotype log likelihoods. Its mean final switch and emission parameters were 377.8456281 and 0.00057766549. In both cases, each recipient's summed copying lengths agreed within 0.0000064 cM with the independently integrated diploid map length of 145.4404434 cM. All 454 sampled paths in each execution covered the 6,811 markers and used valid donor codes. Independent runs drew different paths from the original clock-seeded sampler. [Full comparison](ORIGINAL-CHROMOPAINTER.json)

The manual's second example predicts changes in the prior-proportions file. For the nine shared recipients, the printed priors stayed identical in all 837 cells and matched the 93 groups' donor-count fractions to the displayed precision. The specified command enables switch and global mutation estimation. Updating prior copying proportions also requires `-ip`. All 837 donor cells changed in each of the five other matrices. [Original C implementation](https://github.com/hellenthal-group-UCL/ChromoPainterV2/blob/8431f656c9074459a6c5c51939b3b269887ace69/ChromoPainterv2.c#L978) · [Observed changes by output](ORIGINAL-CHROMOPAINTER.json)

The authors' GLOBETROTTER repository supplies a historical chromosome 22 sampled painting with a byte-identical genetic map and ID file. Its 400 paths over the same 20 recipients and 6,811 markers contain 92,516 donor-code changes between consecutive markers. This particular fresh default realization contained 71,699. All 2,892 possible donor haplotypes occurred in both. The historical header specifies a switch parameter of 380.340948, whereas the worked default emitted 138.3125864454. Both sampling randomness and the parameter settings matter when comparing these counts. The original historical phased input is named by an internal path in the deposited header. [Deposited simulation](https://github.com/hellenthal-group-UCL/GLOBETROTTER/tree/c9a8bab6ade623c6cbfb98f79c541fefb3e9a185/example) · [Archived-output comparison](ORIGINAL-DEPOSITED-PAINT.json)
