# P242 · Fast Marginal Epistasis test (FAME)

Run the [Java fit](NATIVE.md) or the [original FAME executable](ORIGINAL.md). For an ID-keyed annotation table, use the [bin preparation guide](ANNOTATIONS.md).

P242 used FAME as a comparator for timing, simulation calibration, statistical power and selected UK Biobank signals. The authors identify the exact upstream commit, `cfdd03f241400ff9dc045370540204013d65fb99`, and include it in their Zenodo release. The program estimates signed additive variance components, one interaction variance for the focal SNP and selected partner bin, and residual variance. Its result file contains the estimates and analytic standard errors. An independent audit of all 250 frozen papers found one applied FAME use. P033 uses the acronym for familial adult myoclonic epilepsy. P197 cites a researcher surnamed Fame. [P242 article](https://doi.org/10.1016/j.ajhg.2025.07.004) · [Study archive](https://doi.org/10.5281/zenodo.15733563) · [Frozen source-role audit](STUDY-SOURCE-ROLES.json)

## What the authors reported

Table S12 reports FAME results for 11 trait–locus comparisons selected by the authors' SME scans in 349,411 UK Biobank participants. Ten FAME P values were finite. The smallest was **1.49 × 10⁻⁷** at MCH rs198834. None crossed 5 × 10⁻⁸. **MCV rs9276 has a missing FAME P value.** The supplement attributes this to a missing interaction-variance estimate. The 10,000-person subsample applies to the separate MAPIT column. The eight released genome-wide CSVs contain SME statistics. The historical UK Biobank participant genotypes, traits, complete FAME output and run seeds were unavailable for this reconstruction. [All 11 printed FAME results](STUDY-REPORTED.json)

The simulation methods generally used 100 stochastic vectors. The stated 100-SNP blocks and sharing across 25 loci describe SME. Table 1 reports 100 randomized null replicates per scenario. At nominal α = 0.001, FAME’s measured type I error was 0.0022 at 20,000 samples, 0.0053 at 50,000, and 0.0241 at 100,000 (SD 0.0133 for the last estimate). The authors ran the 300,000-sample Table 1 null scenario with SME alone. Figure 4 separately compares detection power for simulated traits under interaction effects. Figure 2 projects total runtimes from single-core per-SNP timing. The text reports 38.4 days for FAME, and the figure caption also specifies a 960-CPU cluster for calculating total time. [Transcribed Table 1 and timing basis](STUDY-REPORTED.json)

## Public numerical controls

The deposited FAME example's BED, BIM, FAM and phenotype are byte-identical to the simulated fixture in the companion SME package. We compared the 200-person, 100-SNP panel against both original text genotype representations and verified sample order by unique FID. The phenotype encodes FID as IID, and the FAM file has constant IID 1. Use `--sample-key fid` for this fixture. The primary one-bin scan tests all 100 SNPs. Each of ten preselected focal SNPs was also tested against each of the two annotation bins in the FAME release. [Input digests, annotation counts and all case flags](STUDY-PANELS.json)

The independent measured control uses the public heterogeneous-stock mouse panel and its recorded basal hematology MCV residual. The same 1,457 mice and 78 complete chr19 markers used for the earlier SME comparison were restored, with every genotype and the FID/IID pairing verified. Ten evenly spaced focal SNPs were tested against all partners and against both halves of the ordered 78-marker panel. The halves serve as reproducible numerical controls. The data are distributed by Richard Mott and colleagues under CC BY-SA 4.0. [Public UCL dataset](https://doi.org/10.5522/04/24114471.v1) · [Mouse panel selection](../sme/STUDY-MOUSE-PANEL.json)

**The historical binary seeds its Gaussian projections from the clock**, and the deposit omits the seconds used for its two archived example outputs. Both examples were rerun using their exact flags, including 10 probes, 10 blocks, and focal SNP 10. The archived and newly generated values are retained side by side. For direct numerical comparison we set a clock for the original process only, then supplied Java with the identical Boost MT19937 normal draws in FAM order. A separate direct run used the ordinary clock. On the measured mouse panel, changing only the validation seed changed the first focal SNP’s interaction variance from 0.0179061 to 0.0220062. None of these public panel results recovers the historical UK Biobank analysis. [Study era source](https://github.com/sriramlab/FAME/tree/cfdd03f241400ff9dc045370540204013d65fb99)

Across both panels, the 154 deterministic cases yielded 503 component rows. All 1,006 native values (VC and SE) agreed with the historical executable to its six-significant-digit output precision. All 154 raw outputs written by the packaged original adapter were byte-identical to the direct outputs. Sixty-seven signed variance estimates were negative and were retained. The original executable writes no per-locus P value in these analyses. [Qualification and source-example differences](STUDY-QUALIFICATION.json) · [All component estimates](STUDY-COMPONENTS.tsv)

## Reproduction

Restore the four generation-pinned references and use the local filenames in the reference receipt. Build the original binary from the P242 commit. Install the test clock in a private directory. The binary basename must be `GENIE_GxG` for the process-only clock filter. Set `REPO`, `STAGE`, `BINARY`, `CLOCK`, `JAR` and `JAR_SHA` to your checkout, staging directory, original executable, private libfaketime library, packaged JAR and its SHA-256. [Reference generations and restore commands](STUDY-REFERENCES.json) · [Original runtime instructions](ORIGINAL.md)

```bash
set -eu
cd "$STAGE"
S="$REPO/tools/literature/fame"
SME="$REPO/tools/literature/sme"
python3 "$SME/study_prepare.py" --archive archive.zip --out fixture
python3 "$SME/study_mouse.py" --bundle mouse.zip --out mouse
g++ -O2 -std=c++17 "$SME/trace_vectors.cpp" -o trace_vectors
python3 "$S/study_prepare.py" --stage . --trace-exporter "$STAGE/trace_vectors"
python3 "$S/study_run.py" direct --stage . --out direct --binary "$BINARY" --clock "$CLOCK"
for mode in native adapter; do
  python3 "$S/study_run.py" "$mode" --stage . --out "$mode" --binary "$BINARY" \
    --clock "$CLOCK" --jar "$JAR" --jar-sha256 "$JAR_SHA"
done
python3 "$S/study_compare.py" --stage . --direct direct --native native --adapter adapter \
  --out STUDY-QUALIFICATION.json --table STUDY-COMPONENTS.tsv
```

The paper-only extraction requires PyMuPDF 1.26.4. Run `study_reported.py --xml paper.xml --pdf supplement.pdf --archive archive.zip --out STUDY-REPORTED.json` to regenerate published comparison values independently of either executable.
