# CheckM2 1.0.2 quality scores

The [P054 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823411/) used CheckM2 to estimate genome completeness and contamination. The original caller runs under Linux x86-64. The Java report reader and reference comparison are portable.

**Warning.** P054 used completeness greater than 90% and contamination below 5% for one comparative analysis. This command tests that numerical pair on the reported values. It does not assign a quality class, establish taxonomic identity or reproduce the paper's other selection steps.

## Requirements

* For `report`, use Java 17 or newer and an existing **default nucleotide** `quality_report.tsv` from CheckM2 1.0.2. Keep all 14 columns. The input can be gzipped. Gene-only, forced-model, debug, resume and all-model reports are outside this comparison. Verify completion, sample membership, settings and version from the original logs yourself when importing.
* For `run`, use Linux x86-64, the [pinned CPU environment](checkm2/linux-64.lock), writable private temporary space in `/tmp` for Python worker sockets and the original uncompressed database. Use trusted installations only. For setup use Python 3.10 or later and micromamba (tested with 2.10.0). The caller itself runs in a separate Python 3.8 environment with TensorFlow 2.4.0 and DIAMOND 2.0.4. Keep this legacy runtime isolated. [Upstream release notes](https://github.com/chklovski/CheckM2/releases) explain the database and model changes in newer releases.
* **SKIP3 · analysis skipped.** Check file access, installation permissions and the named dependencies. When downloads are prohibited, use a populated `MAMBA_ROOT_PREFIX` cache without `--allow-download` and a locally supplied database. Otherwise leave the run skipped. The report reader can still check previously generated outputs.
* **FAIL2 · no estimates admitted.** Check `WARNINGS.md`, `analysis-status.json` and the original `checkm2.log` when present. Resolve the reported mismatch or timeout before rerunning into a new folder. Invalid commands and existing output locations can fail before any files are written.

### Install where permitted

The installer verifies 133 package identities, the three model fingerprints from the [1.0.2 metadata](https://github.com/chklovski/CheckM2/blob/1.0.2/checkm2/version/version_hashes_1.0.2.json) and runtime imports. Retain LF line endings in the package lock. The database comes from [Alex Chklovski’s CM2 Reference Database Uniref100/KO](https://doi.org/10.5281/zenodo.5571251), CC BY 4.0. Supply database **version 2**. Its filename includes a 1. See [source checksums](checkm2/sources.json).

```sh
set -eu
D=docs/literature/checkm2
python3 "$D/install.py" --out "$PWD/checkm2-env" --allow-download
curl -fL 'https://zenodo.org/records/5571251/files/checkm2_database.tar.gz?download=1' -o checkm2_database.tar.gz
echo "8b641b680015cfc24803fbcc0533b6ffca91719c7914a0f5ce06ec6662f97981  checkm2_database.tar.gz" | sha256sum -c -
tar -xzf checkm2_database.tar.gz CheckM2_database/uniref100.KO.1.dmnd
DB="$PWD/CheckM2_database/uniref100.KO.1.dmnd"
echo "aff3badcd2bd389539e833b5a0d446c13fb257d71abcb6c73fac38e8ab070acb  $DB" | sha256sum -c -
```

### Estimate scores and inspect existing reports

Use simple paths without spaces or shell metacharacters for the runtime, database and output. Put one assembly per file in a dedicated folder containing only regular `.fa`, `.fasta` or `.fna` files, optionally ending in `.gz`. Each file stem must be unique. Use distinct FASTA contig identifiers within each file. Java validates the records, preserves case and writes LF-terminated copies. The adapter invokes the [original caller](https://github.com/chklovski/CheckM2/tree/1.0.2) in default model-selection mode with one requested worker. `--timeout-seconds` defaults to 43,200. Keep batch membership fixed when comparing scores.

```sh
java -jar omicsmatic.jar checkm2 run --assemblies assemblies \
  --runtime "$PWD/checkm2-env" --database "$DB" --out run
java -jar omicsmatic.jar checkm2 report --input run/quality_report.tsv --out imported
```

Replace `omicsmatic.jar` with the path to your JAR. Inspect the original report and log in the run folder. The adapter checks the reported version and completion message, one record per assembly and the contig count, length, largest contig and upstream length-weighted median. It retains the raw scores, chosen model and low-confidence notes. Read `quality.tsv` and `summary.tsv` from either command. Completeness and contamination are percentage estimates. A reported 90% completeness or 5% contamination fails the strict pair. Thresholds operate on the rounded values from the caller. The coding density and GC columns are fractions.

Both commands accept `--reference published.tsv`. Provide a tab-delimited reference with unique `bin` identifiers and columns `Completeness_CheckM2`, `Contamination_CheckM2`, `Total_Contigs`, `Genome_Size`, `Contig_N50` and `Max_Contig_Length`. Names must match exactly unless an explicit two-column `--mapping mapping.tsv` with header `Name` and `bin` is supplied. Include exactly one mapping per input assembly. Additional published bins are allowed. Inspect `comparison.tsv` for observed minus published differences and `reference-summary.tsv` for the full reference totals and the matched subset. Agreement on four assembly statistics does not establish sequence identity.

## P054 verification

The [source manifest](checkm2/sources.json) identifies the exact [authors' table](https://zenodo.org/records/17162544), accession-to-bin mapping, original genomes and archived database. The same five archaeal accessions were used in the [P054 RNA comparison](archaeal-rna.md). The investigators did not publish a complete original CheckM2 command or batch list in the Methods. The verification uses a single batch of these five assemblies with the default nucleotide settings.

For a fresh check, obtain the five public compressed FASTA files from the manifest, verify SHA-256, and decompress each into `assemblies/ACCESSION.fna`. Extract the specified table as `published.tsv`. Create `mapping.tsv` with the exact name and bin pairs from the manifest. The following example generates that mapping, then runs a second copy of the profile in `reference-env` for comparison. Run the installer above a second time with a new `--out` path for this environment.

```sh
set -eu
python3 - "$D/sources.json" <<'PY'
import json, sys
with open(sys.argv[1]) as f:
    assemblies = json.load(f)["assemblies"]
with open("mapping.tsv", "x") as f:
    print("Name", "bin", sep="\t", file=f)
    for accession, metadata in sorted(assemblies.items()):
        print(accession, metadata["bin"], sep="\t", file=f)
PY
(
  export PATH="$PWD/reference-env/bin:$PATH"
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  export TF_NUM_INTRAOP_THREADS=1 TF_NUM_INTEROP_THREADS=1
  checkm2 predict --threads 1 --input assemblies -x fna --output-directory direct \
    --database_path "$DB" --remove_intermediates
)
java -jar omicsmatic.jar checkm2 run --assemblies assemblies --database "$DB" \
  --runtime "$PWD/checkm2-env" --out comparison --reference published.tsv --mapping mapping.tsv
python3 "$D/verify.py" --jar omicsmatic.jar --direct direct/quality_report.tsv \
  --assemblies assemblies --study published.tsv --run comparison --scratch audit --out comparison.json
```

The [verifier](checkm2/verify.py) checks each input hash and four assembly statistics, compares the original report fields by name, runs the Java importer again and independently recomputes the reference summaries with decimal arithmetic. It reports study differences separately from caller agreement. Without `--run` it verifies the import and published comparison only. Use fresh output directories for all checks.

### Results on the deposited assemblies

The table reports completeness and contamination as percentages. The last column compares total bases, contig count, the weighted median contig length and the largest contig. Use the original reported values for claims about the paper.

| Accession | New completeness | Published | New contamination | Published | Strict pair in both | Four assembly statistics agree |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| GCA_049276655.1 | 99.13 | 99.27 | 3.27 | 4.89 | Yes | No |
| GCA_049279315.1 | 99.13 | 99.13 | 0.72 | 0.72 | Yes | Yes |
| GCA_049280195.1 | 100.00 | 100.00 | 5.82 | 5.68 | No | Yes |
| GCA_049280955.1 | 92.12 | 92.00 | 0.16 | 0.16 | Yes | Yes |
| GCA_049281775.1 | 97.00 | 97.17 | 3.68 | 3.49 | Yes | No |

**Four score pairs differ from the publication.** The largest difference is 1.62 percentage points in contamination for GCA_049276655.1. Its deposited assembly has 15 contigs versus the reported 20. GCA_049281775.1 has 1,398 versus 1,399. Two other score pairs differ even though all four checked assembly statistics agree. The [upstream release notes](https://github.com/chklovski/CheckM2/releases/tag/1.1.0) describe possible batch effects in earlier releases. These observations do not establish the causes of the differences.

Four of five pass the two strict cutoffs in both sets. Across the full reference, 3,920 of 19,253 rows meet both numerical criteria. The paper used these cutoffs for a specific comparative analysis. Applying them to this table is a sensitivity check. It does not reconstruct that study subset, test other criteria or assign MIMAG status. Check the [separate RNA evidence](archaeal-rna.md) before interpreting quality.
