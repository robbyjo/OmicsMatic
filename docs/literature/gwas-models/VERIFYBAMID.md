# VerifyBamID and VerifyBamID2 for human sequencing QC

**Use raw FREEMIX and the comparison operator specified in the paper.** In the NanoSeq study, a score exactly equal to 0.005 fails. In INTERVAL, a score exactly equal to 0.03 passes the contamination filter. Passing one filter says nothing about the other exclusion criteria.

**Check process status before opening an estimate.** The official VerifyBamID2 2.0.1 Linux binary can crash after writing complete-looking tables. A failed execution supplies no admissible estimate. Keep the run private, read `WARNINGS.md` and use a fresh output directory for any retry. Never feed a failed run's partial files to the filter.

| Study | What the authors did | What can be checked publicly |
| --- | --- | --- |
| [P111, normal esophagus](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649571/) | Retained NanoSeq samples only if VerifyBamID FREEMIX was **< 0.005**. No version given. | The [supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649571.1/41588_2026_2738_MOESM4_ESM.xlsx) lists 70 patients in Table 2 and 69 with numeric burdens in Table 3. A failed germline library explains the missing patient. Individual contamination estimates are unavailable. |
| [P212, FUSION](https://pmc.ncbi.nlm.nih.gov/articles/PMC12614742/) | Used VerifyBamID 1.1.1 to compare WGS with 2.5M exome-chip genotypes after SAMtools QC. The authors obtained sequence data for 326 participants. | [Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12614742.2/mmc2.xlsx) describes 296 participants in the analysis. The [association releases](https://zenodo.org/records/16647432) provide no donor-level concordance checks. The difference in counts cannot be attributed to VerifyBamID. |
| [P227, INTERVAL](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339615/) | Excluded samples whose VerifyBamID2 FREEMIX was **> 0.03**. No version given. | Of 12,354 WGS samples, 118 were over the limit. The eight exclusion counts sum to 668 memberships across 491 excluded people, leaving 11,863. Overlap prevents determining how many people failed only FREEMIX. |

**Skipped for all three papers.** Participant-level estimates require approved sequence alignments or original output files, the original software and reference choices, and for P212 the matching chip calls and sample correspondence. See [P111 access](https://ega-archive.org/datasets/EGAD00001011183), the P212 dbGaP accessions in Methods and [P227 access](https://ega-archive.org/datasets/EGAD00001008661). The external controls below test software behavior on other human datasets.

The P111 and P212 workbook summaries can be recomputed with `p111_data` and `p212_data` from the [worksheet reader](../../../tools/literature/verifybamid_public_papers.py). These functions take a workbook path and the corresponding EGA or Zenodo metadata object. The standalone historical batch script also expects a fourth study outside the current catalog. For INTERVAL, see the [WGS count audit](../../../tools/literature/verifybamid2_p227.py), which also checks public deposit metadata. The paper counts come from Methods.

## Choose the command

- **First generation.** Use `verifybamid estimate` for Java or `estimate-original` for the [statgen Linux releases](https://github.com/statgen/verifyBamID/releases). Supply a coordinate-sorted BAM, adjacent BAI and matching VCF on the same assembly, with identical contig and allele conventions. For `site` include ALT frequencies. For `self` supply the expected donor's measured genotypes. For `best` include all candidate donors. Interpret CHIPMIX with the expected genotype match. A pure sample from the wrong person may have low FREEMIX.
- **Second generation.** Use `verifybamid2 estimate-original` for the joint ancestry and contamination fit with [VerifyBamID2](https://github.com/Griffan/VerifyBamID/tree/83a1c936ef2e1a8c9e78ed2d2e2d328adf0c6447). Supply matching FASTA, index and SVD `.bed`, `.UD` and `.mu` files. Use Java `likelihood` for a conditional evaluation with known ancestry coordinates on the panel scale. It cannot infer those coordinates. For an existing `.selfSM` table, `filter` uses strict decimal comparison and preserves missing or failed estimates as unavailable.

### Installation and examples

Use a permitted Linux x86-64 host for the binaries. Run the installers from the checkout root. The installation scripts check upstream hashes. Set `RT` to a private runtime directory and `JAR` to the executable package. Provide a new, unused path for each installation and each analysis.

```sh
python3 tools/literature/verifybamid_original_install.py --runtime-version 1.1.1 --prefix "$RT/verifybamid/1.1.1"
python3 tools/literature/verifybamid_original_install.py --runtime-version 1.1.3 --prefix "$RT/verifybamid/1.1.3"
python3 tools/literature/verifybamid2_original_install.py --prefix "$RT/verifybamid2/2.0.1"
java -jar "$JAR" verifybamid estimate --mode site --bam sample.bam --vcf population.vcf.gz --out sample-qc
java -jar "$JAR" verifybamid estimate-original --mode self --runtime-version 1.1.1 \
  --executable "$RT/verifybamid/1.1.1/bin/verifyBamID" --bam sample.bam --vcf chip.vcf --out chip-qc
java -jar "$JAR" verifybamid2 estimate-original --bam sample.bam --reference reference.fa \
  --svd-prefix panel.dat --output-pileup true --threads 1 --seed 12345 \
  --executable "$RT/verifybamid2/2.0.1-system-htslib/bin/VerifyBamID" --out fit
java -jar "$JAR" verifybamid2 likelihood --pileup fit/result.Pileup --sites-bed panel.dat.bed \
  --sites-ud panel.dat.UD --sites-mu panel.dat.mu --intended-pcs 0,0 --contaminant-pcs 0.012,-0.016 \
  --alpha 0.13 --depth-policy source --out conditional
java -jar "$JAR" verifybamid2 filter --input fit/result.selfSM --threshold 0.03 --out decisions
```

The example PCs illustrate the argument order. Replace them with appropriate coordinates. **The system-HTSlib build needs a separate compilation** as described below. The binary installer installs only the official asset. For P111 apply a strict less-than comparison to a valid, informative first-generation result in `selfSM.tsv`. The second-generation greater-than exclusion rule would incorrectly retain a score equal to the P111 boundary.

| Status | Required action |
| --- | --- |
| **SKIP3** | Restore the missing input, index, reference or executable. When installation is prohibited, leave that analysis skipped. |
| **FAIL2** | Check the diagnostic and original exit code. Correct duplicate identifiers, invalid parameters, uninformative data or the failed runtime before retrying. |
| **Success with warnings** | Inspect `WARNINGS.md`. Check the depth and likelihoods. Zero reads or two zero likelihood fields do not demonstrate a clean sample. A high-depth numerical underflow can suppress the conditional fitted fraction. Retain the warning. |

## External benchmark results

The [source manifest](VERIFYBAMID-SOURCES.json) lists the public files and their SHA-256 digests. The packaged replay uses the [offline comparison script](../../../tools/literature/gwas_models/verifybamid_check.py) with Python 3.11+, Java 17+ and SAMtools. Keep alignments, donor-level results, logs and command lines private.

| Comparison | Results and interpretation |
| --- | --- |
| NA12878 exome and directly observed Omni genotypes | Both 1.1.1 and 1.1.3 were run directly and via the original adapter and Java. All 28 packaged tables matched the direct tables byte for byte across site, self and best modes. Of 8,687 candidate markers, best mode used 7,390 after recalculating frequencies from the four candidates. NA12878 ranked first. Chromosome 22 lacked coverage. |
| Two public exomes, five nominal donor fractions | The 38 direct-versus-Java checks matched all 912 displayed fields and 4,718 depth rows. The added donor contributed a nominal 0%, 10%, 25%, 50% or 100% of sampled read templates. Marker depth and filtering affect the actual proportions. In the complete swap, the sequence alone looked pure and the external genotype comparison found the mismatch. |
| Empty samples | Both original 1.x binaries printed a zero FREEMIX on zero reads. Java returned **FAIL2** and withheld the table. |
| HG00098, upstream chromosome 20 example | The separately compiled source build completed three direct and three adapter runs per JAR. The official prebuilt executable was unstable. The upstream example explicitly disables the sanity check. Do not treat its sparse output as a cohort QC decision. |
| NA12878, fixed ancestry | Four conditional profiles on 2,613 chromosome 20 loci compared 204 grid points and eight fixed/null values with an archived original C++ calculation. The maximum absolute difference in negative log likelihood was below 10⁻¹¹. |
| HGDP downsampled genomes | Of ten official binary runs, four completed and six exited on signal 11 after writing files. All products from the failed runs were rejected. With the separately compiled version, all ten direct and ten adapter runs completed for each final JAR. All 30 tables per JAR matched exactly, with 135,030 observations. Eight scores exceeded 0.03 and two passed this filter. The true contamination fractions are unknown. |
| Strict-decimal filter and errors | A five-row fixture checked values below, at and above 0.03 plus missing or failed likelihoods. Three missing input or executable checks returned 3. A repeated identifier returned 2. |

### Rebuild the checks

1. Set `W` to a private working directory and `BAM` to the path for the marker BAM prepared in step 3. Only the controls branch reads that BAM. Put the six assembly and 100k panel files in `$W/reference`. Keep the original FASTA, dictionary and SVD names. The two additional marker inputs for exome work are the calling interval list and the IGSR exome. Use the checked public metadata in [VERIFYBAMID-SOURCES.json](VERIFYBAMID-SOURCES.json). The 2.0.1 upstream source was pinned to [83a1c93](https://github.com/Griffan/VerifyBamID/tree/83a1c936ef2e1a8c9e78ed2d2e2d328adf0c6447). Build from an unmodified copy with the release-compatible shared HTSlib, zlib, bzip2, LZMA and libcurl. On the test host HTSlib was 1.19 and GCC was 13.3. Set `VERIFY2_SOURCE` to the tagged source directory containing `ContaminationEstimator.cpp`.

```sh
export VERIFY2_SOURCE VERIFY2_HTS_INCLUDE=/usr/include
cmake -S "$VERIFY2_SOURCE" -B "$W/build" -DCMAKE_BUILD_TYPE=Release \
  -DHTS_INCLUDE_DIRS="$VERIFY2_HTS_INCLUDE" -DHTS_LIBRARIES=/usr/lib/x86_64-linux-gnu/libhts.so.3 \
  -DCURLLIB=/usr/lib/x86_64-linux-gnu/libcurl.so.4
cmake --build "$W/build" --target VerifyBamID --parallel 4
cmake -S tools/literature/verifybamid2-fixed-reference -B "$W/fixed-reference"
cmake --build "$W/fixed-reference" --parallel 4
```

   Place the resulting VerifyBamID program at the system-HTSlib location shown above. For the exact comparison, the verifier enforces four executable digests. Different compilers and libraries can yield a new binary. Record any such build as a separate validation. The regular CLI checks the requested version and records the actual program used.

2. For the HGDP replay, place the 20 alignment and index files in `$W/input` and the collection README in `$W` according to the [public collection](https://github.com/CERC-Genomic-Medicine/skills_test_3/tree/15264cf5d1816d1a1ef8f135ab14e1c4d46de980). Save the manifest's `HGDP` object as `$W/hgdp-inputs.json`. [The direct script](../../../tools/literature/verifybamid2_hgdp.py) verifies sample names, file digests and 3,366 reference sequences, then decodes the CRAMs and records each exit status. The [source comparison](../../../tools/literature/verifybamid2_hgdp_source.py) refits each BAM independently with the second build and checks packaged tables and raw threshold decisions. A failed original asset run contributes no estimate to a filter.

```sh
S=tools/literature
python3 "$S/verifybamid2_hgdp.py" --stage "$W" --stock "$RT/verifybamid2/2.0.1/bin/VerifyBamID"
python3 "$S/gwas_models/verifybamid_check.py" --stage hgdp --work "$W" --bam "$BAM" \
  --runtime "$RT" --jar "$JAR" --out "$W/new-hgdp"
```

3. For the exome replay, set `BAM` to the indexed NA12878 exome marker BAM. Select the 10,094 loci within the Broad exome calling intervals from the GRCh38 100k panel. Include all 650,712 records overlapping those loci from the indexed IGSR exome. Keep one copy per alignment and retain coordinate order. Store the four original chip resources and two build-matching references in `$W/omni` as `omni37.vcf.gz`, its `.tbi`, `omni-samples.panel`, `omni-readme.txt`, `hg38-omni-sites.vcf.gz` and `hg19ToHg38.over.chain.gz`. Write the manifest's `omni.chip_sources` array to `$W/omni/sources.json`. The [panel builder](../../../tools/literature/verifybamid_array_panel.py) requires bcftools and SAMtools. Run the panel builder and then keep the first direct outputs under `$W/omni/stock/VERSION/MODE/verify.*` for both 1.x releases and each of `site`, `self`, `best`, with `--noPhoneHome --ignoreRG`, using the command in the [comparison script](../../../tools/literature/gwas_models/verifybamid_check.py). The script checks these against fresh direct executions before checking the packaged tables.

```sh
python3 "$S/verifybamid_array_panel.py" --stage "$W/omni" --bam "$BAM"
for edition in 1.1.1 1.1.3
do
  for mode in site self best
  do
    prefix="$W/omni/stock/$edition/$mode"
    mkdir -p "$prefix"
    "$RT/verifybamid/$edition/bin/verifyBamID" --noPhoneHome --ignoreRG "--$mode" \
      --vcf "$W/omni/NA12878-omni-exome.vcf" --bam "$BAM" --out "$prefix/verify"
  done
done
```


4. Prepare the two-exome inputs with [the native benchmark](../../../tools/literature/verifybamid_native_controls.py). Provide `$W/mixtures/NATIVE-REFERENCES.json` with a `generation` field naming the version of the prepared inputs. Place the nine [upstream example files](https://github.com/Griffan/VerifyBamID/tree/83a1c936ef2e1a8c9e78ed2d2e2d328adf0c6447/resource/test) in `$W/example` and verify their digests.

5. For the conditional profiles use `$W/fixed/wes/sites.{bed,UD,mu}`. Restrict the 100k BED to chr20, retaining the corresponding UD and mu rows by ordinal. Generate `$W/fixed/wes/stock.Pileup` with the original 2.0.1 model and NA12878 chromosome 20 BAM using `--NumPC 2 --NumThread 1 --Seed 157 --WithinAncestry --FixPC 0:0 --DisableSanityCheck --OutputPileup`. For each case in the comparison script run the [C++ reference driver](../../../tools/literature/verifybamid2_fixed_reference.cpp) with BED, UD, mu, pileup, depth policy, contaminant PCs, intended PCs and output path, in that order. Store each grid at `$W/fixed/qualification-final/WES-chr20-CASE/source.tsv`. Check the grid digests in the manifest.

```sh
python3 "$S/verifybamid_native_controls.py" prepare --work "$W/mixtures" --bam "$BAM" \
  --vcf "$W/omni/NA12878-omni-exome.vcf" --fasta "$W/reference/Homo_sapiens_assembly38.fasta"
python3 "$S/verifybamid_native_controls.py" mix --work "$W/mixtures"
python3 "$S/gwas_models/verifybamid_check.py" --stage controls --work "$W" --bam "$BAM" \
  --runtime "$RT" --jar "$JAR" --out "$W/new-controls"
```

Read the aggregate receipt in each new output directory. Preserve per-run warnings and reject failed or incomplete fits before comparing estimates.
