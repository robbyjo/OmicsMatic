# Original STAAR qualification

Sixteen packaged runs reproduced 32 original STAAR result lists exactly across the paper-cited release 0.9.6 and release 0.9.8.2. The comparison checked 1,100 numbers in the result objects and 223,760 null-model values, including fitted probabilities, residuals and mixed-model covariance terms. All matched exactly. The exported tables covered 1,992 variant memberships, 972 component rows and 3,124 numeric cells. Their maximum absolute difference from the R originals was 5.00 × 10⁻¹⁶. [Full comparison](ORIGINAL-COMPARISON.json) · [Source-level research results](ORIGINAL-SCIENCE.json)

## Published source vignette

The authors simulated genotypes for 10,000 people, selected a 5 kb region, generated ten PHRED-scaled annotation columns and simulated a quantitative trait conditional on the region. With seed 600 and the historical R sampling algorithm, the region contained the published 145 variants. The 0.9.6 runtime reproduced all **154 printed numbers** from the unrelated and sparse-pedigree examples within the precision of the published HTML. These include the omnibus P values, the individual SKAT, burden and ACAT-V results, and their annotation-weighted combinations. [Archived source vignette](https://github.com/li-lab-genetics/STAAR/blob/2f67fafec591a45e81a54eca24564b09ce90e252/docs/STAAR_vignette.html) · [Comparison harness](../../../tools/literature/staar/original_vignette.R)

| Original quantitative fit | Participants | Eligible variants | STAAR-O P |
|---|---:|---:|---:|
| Unrelated, MAF below 5% | 10,000 | 145 | 6.43859654 × 10⁻⁹ |
| Related, sparse kinship, MAF below 5% | 10,000 | 145 | 1.78778981 × 10⁻⁸ |
| Unrelated, P154 frequency threshold below 0.1% | 10,000 | 114 | 0.0911145 |

**Use the historical sampling convention for the published simulation.** The same seed with R 4.6.2's default sampling algorithm selected 163 variants and produced an unrelated omnibus P of 0.0232616. The harness records the two realizations separately. The packaged comparisons also tested the first 100 complete four-person pedigrees, using the simulated related quantitative trait and a binary indicator derived by splitting that trait at its median. Both original releases fitted both families with the same sparse kinship matrix. [Scientific results](ORIGINAL-SCIENCE.json)

## Independent measured human data

The Bioconductor GEUVADIS release contains chromosome 19 transcript counts and genotypes from 91 CEU lymphoblastoid-cell-line donors. A fixed genomic-order rule selected the first expressed gene with complete variable genotypes satisfying the documented frequency, panel-size and detection criteria. Gene ENSG00000141933.6 had 52 qualifying variants over GRCh37 positions 507,498–519,653. Transcript ENST00000359315.4 exceeded one estimated count in 61 of 91 donors. The quantitative response was the logarithm of one plus the summed gene count. Both models controlled for log total chromosome 19 transcript counts. The annotation measured each position’s distance from the gene midpoint and its PHRED-transformed centrality rank. It is a geometric covariate. [Public data package](https://bioconductor.org/packages/3.23/data/experiment/html/GeuvadisTranscriptExpr.html) · [Exact input construction](../../../tools/literature/staar/original_geuvadis.py)

| Full gene-span analysis | Eligible variants | Cumulative minor allele count | STAAR-O P |
|---|---:|---:|---:|
| Quantitative expression, MAF below 12% | 52 | 317 | 0.705771 |
| Expression detection, MAF below 12% | 52 | 317 | 0.599793 |
| Quantitative expression, MAF below 5% | 45 | 187 | 0.587730 |
| Expression detection, MAF below 12%, annotation omitted | 52 | 317 | 0.547418 |

The 12% sensitivity threshold exercises both individual-marker and low-count burden components of ACAT-V in this small sample. The 5% analysis exercises a set entirely below MAC 10. These software comparisons also cover each gene half. The P154 UK Biobank study applied a distinct 0.1% threshold and different traits, cohorts and annotations. Its reported findings and available evidence are documented separately. [Direct STAAR model calls](../../../tools/literature/staar/original_direct.R) · [P154](PAPERS.md)

## Runtime and compatibility

Both STAAR releases declare GPL-3. The tested Linux runtime used R 4.6.2, GMMAT 1.4.2 and GENESIS 2.42.0. The release check compares all original R functions and scientific C++ files against the pinned archives, fingerprints the installed libraries and records linked R packages. [Source versions, licenses and installed fingerprints](ORIGINAL-RUNTIME.json)

| Release | Author commit | Compatibility needed on this host |
|---|---|---|
| 0.9.6, specified by P154 | [2f67faf](https://github.com/li-lab-genetics/STAAR/tree/2f67fafec591a45e81a54eca24564b09ce90e252) | Current R headers require `PI=M_PI`. Seven generated Rcpp exception handlers require a fixed format string to compile with the host’s format-security checks. The installer applies these diagnostic-only edits to a separate build copy and verifies the other 23 R and C++ source files byte for byte. |
| 0.9.8.2 | [74fb0ee](https://github.com/li-lab-genetics/STAAR/tree/74fb0ee7003f42f7a5d45987efdb4857c8e26ae5) | The tagged release compiled directly. Its 50 R and C++ source files and its generated wrapper matched the archive. |

For raw genotype matrices under R 4.6, the source accepts a `dgCMatrix`. For related fits, use a sample-indexed symmetric sparse matrix and pass a family object such as `gaussian()` or `binomial()` to `fit_null_glmmkin`. The packaged command supplies these objects. [Adapter interface and diagnostics](ADAPTER.md)

## Restoration and replay

The five immutable GCS generations contain both original STAAR source archives, GMMAT, rje and the GEUVADIS experiment package. Each generation was read back and checked by SHA-256, totaling 13,129,578 bytes. The private scientific archive retains the original null models, full per-set objects and summaries from the eight measured-cohort fits. Its 24 members were individually verified. [Generation-specific restore commands](ORIGINAL-REFERENCES.json) · [Private archive checksum and size](ORIGINAL-SCIENCE.json)

Use Linux with the R prerequisites in the runtime receipt, Python 3.12 with requests, a C++ compiler and the packaged OmicsMatic JAR. Set `WORK` to a new directory, `TOOLS` to the checkout’s `tools/literature/staar`, `REFS` to the absolute path of `ORIGINAL-REFERENCES.json`, `STAAR_HOME` to the intended private runtime directory, and `JAR` to the packaged executable.

```sh
mkdir -p "$WORK/refs"
cd "$WORK"
python3 - "$REFS" <<'PY'
import hashlib, json, pathlib, subprocess, sys
for row in json.loads(pathlib.Path(sys.argv[1]).read_text())["files"]:
    subprocess.run(row["restore"], check=True)
    data = pathlib.Path(row["path"]).read_bytes()
    if len(data) != row["bytes"] or hashlib.sha256(data).hexdigest() != row["sha256"]:
        raise ValueError(row["path"])
PY
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 "$TOOLS/original_runtime.py" --root "$WORK" --prefix "$STAAR_HOME" --out runtime.json
python3 "$TOOLS/original_geuvadis.py" --root "$WORK"
export R_LIBS_USER="$STAAR_HOME/0.9.6/library"
Rscript --vanilla "$TOOLS/original_vignette.R" "$WORK" current
Rscript --vanilla "$TOOLS/original_vignette.R" "$WORK" legacy-rng
Rscript --vanilla "$TOOLS/original_pedigree.R" "$WORK"
for version in 0.9.6 0.9.8.2
do
  export R_LIBS_USER="$STAAR_HOME/$version/library"
  for profile in geuvadis-gaussian geuvadis-binomial geuvadis-all-low-MAC geuvadis-no-annotations \
    vignette-unrelated vignette-paper-filter pedigree-related pedigree-binomial
  do
    Rscript --vanilla "$TOOLS/original_direct.R" "$WORK" "$version" "$profile" || exit 1
  done
done
python3 "$TOOLS/original_audit.py" --root "$WORK" --retained "$WORK/measured-fits" --out science.json
python3 "$TOOLS/original_package.py" --root "$WORK" --jar "$JAR" --prefix "$STAAR_HOME" --out "$WORK/packaged"
for version in 0.9.6 0.9.8.2
do
  R_LIBS_USER="$STAAR_HOME/$version/library" Rscript --vanilla "$TOOLS/original_compare.R" \
    "$WORK" "$WORK/packaged" "$version" "$WORK/final-$version.json" || exit 1
done
python3 "$TOOLS/original_audit.py" --root "$WORK" --comparisons packaged --out comparison.json
```
