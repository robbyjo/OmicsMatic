# Archaeal RNA counts for P054

Use one archaeal assembly at a time. The [study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823411/) reports ribosomal RNA and transfer RNA counts as part of a larger genome assessment. These commands cover those counts only. The archaeal profile uses [barrnap 0.9](https://github.com/tseemann/barrnap/tree/0.9) and [tRNAscan-SE 2.0.9](https://github.com/UCSC-LoweLab/tRNAscan-SE/releases/tag/v2.0.9).

**Warning. RNA counts alone do not establish MIMAG quality.** Check the taxonomic domain, assembly provenance, completeness, contamination and original classification independently.

## Run or import

The importer only requires the OmicsMatic JAR and Java 17 or later. To run both original callers, use Linux x86-64, Python 3.10 or newer, micromamba (tested with 2.10.0) and a private path without spaces or shell metacharacters. Choose new output directories. The installers and runtime use the [same pinned packages](archaeal-rna/linux-64.lock). Keep that file in LF format.

```sh
D=docs/literature/archaeal-rna
python3 "$D/install.py" --out "$PWD/rna-env" --allow-download
java -jar omicsmatic.jar archaeal-rna run --runtime "$PWD/rna-env" \
  --genome assembly.fna.gz --out calls
java -jar omicsmatic.jar archaeal-rna count --genome assembly.fna.gz \
  --rrna calls/rrna.gff --trna calls/trna.tsv --out imported
```

Replace `omicsmatic.jar` with your JAR path. The installer downloads only with permission. For offline installation set `MAMBA_ROOT_PREFIX` to a populated cache and omit `--allow-download`. Use `--micromamba PATH` for a specific executable. Installation checks package identities, executable versions and model hashes. Run checks the local package record and binary/model inventory again. Use only an installation you trust.

**SKIP3 · analysis skipped.** If installation is unavailable or prohibited, leave execution skipped. Supply readable inputs or try `count` with existing original results and the matching genome. Review the upstream exit codes, logs, version and archaeal mode yourself for imported tables. An empty tRNA file by itself does not establish a completed no-hit search.

**FAIL2 · no counts admitted.** Check `WARNINGS.md`, `analysis-status.json` and any retained caller logs. Correct the assembly, table format, runtime, timeout or permissions and use a fresh output directory. An invalid invocation or a reused output path can fail before these files are created.

* Use `--tool barrnap` or `--tool trnascan-se` to run just one caller. Both use one thread. The shared caller timeout defaults to 43,200 seconds. Change it with `--timeout-seconds`.
* Supply DNA FASTA, plain or gzip, with distinct simple identifiers. Import the standard barrnap GFF3 or tRNAscan-SE tabular output (or both). Keep headers, tabs, original contig IDs and trailing empty fields. Coordinates are 1-based and inclusive. Strand is separate in the normalized output.
* Review `counts.tsv`, `rrna-hits.tsv`, `trna-hits.tsv` and `types.tsv`. Omitted callers give `NA` and no corresponding feature tables. A count of zero indicates an included table with no features of that category. Review partial calls and the original coordinates of overlapping introns. Each original tRNA prediction counts once.
* All predicted types remain in the type table. Distinct type counts are reported both with and without pseudo calls and with and without `Undet`. The separate non-pseudo amino-acid count merges `Ile2` into Ile and `iMet` or `fMet` into Met and excludes nonstandard or unknown types. This convention measures predicted coverage of the 20 standard amino acids.

## P054 comparison

The [source manifest](archaeal-rna/sources.json) records five short-read archaeal assemblies, the [authors’ accession metadata](https://raw.githubusercontent.com/cmc-aau/mfd_metadata/b1b17d4b4e8e289c4380d878c8bf1516eb107791/data/metadata/genome_accessions/short_read_mags_accessions.xlsx) and the [authors’ 19,253-row table](https://zenodo.org/records/17162544). These five accessions were selected previously for a separate GTDB-Tk comparison. The paper specifies versions and archaeal models. The commands below use default calling thresholds and one thread. The original filtering rules for `uniq_trna_arc` are uncertain.

| Accession | Observed 5S / 16S / 23S | Published 5S / 16S / 23S | tRNA calls | Pseudo | All types | Types excluding Undet | Published uniq_trna_arc | Non-pseudo amino acids |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| GCA_049276655.1 | 1 / 1 / 1 | 1 / 1 / 1 | 49 | 2 | 22 | 22 | 22 | 20 |
| GCA_049279315.1 | 1 / 1 / 1 | 1 / 1 / 1 | 45 | 0 | 21 | 20 | 20 | 18 |
| GCA_049280195.1 | 1 / 0 / 0 | 1 / 0 / 0 | 44 | 1 | 22 | 22 | 22 | 20 |
| GCA_049280955.1 | 1 / 1 / 1 | 1 / 1 / 1 | 44 | 0 | 22 | 21 | 21 | 19 |
| GCA_049281775.1 | 1 / 0 / 0 | 1 / 2 / 0 | 39 | 3 | 19 | 19 | 19 | 18 |

**Unresolved discrepancy.** For GCA_049281775.1 the deposited assembly has 1,398 contigs and 4,665,427 bases. The authors report 1,399 contigs and 4,672,471 bases. The difference does not establish why two 16S calls are absent. GCA_049276655.1 also differs in size and contig count. The other three assemblies match the four published assembly statistics checked. Excluding `Undet` gives the published tRNA totals on all five, whether or not pseudo calls are included. These observations cannot identify the exact original counting rule.

## Recheck

Obtain each compressed assembly from its source URL as `ACCESSION.fna.gz` and extract the specified table from the archive as `published.tsv`. Verify the checksums in the manifest. Install a second copy of the profile in `$PWD/reference-env` to run the callers independently. Use a fresh folder tree and stop on any failed command.

```sh
set -eu
export PATH="$PWD/reference-env/bin:$PATH"
mkdir direct runs
for a in GCA_049276655.1 GCA_049279315.1 GCA_049280195.1 GCA_049280955.1 GCA_049281775.1
do
  mkdir "direct/$a"
  gzip -dc "$a.fna.gz" >"direct/$a/input.fa"
  (
    cd "direct/$a"
    barrnap --kingdom arc --threads 1 input.fa >rrna.gff 2>barrnap.log
    tRNAscan-SE -A --thread 1 -o trna.tsv input.fa >tool.out 2>tRNAscan-SE.log
  )
  java -jar omicsmatic.jar archaeal-rna run --genome "direct/$a/input.fa" \
    --runtime "$PWD/rna-env" --out "runs/$a" --no-config --no-log
done
python3 "$D/verify.py" --jar omicsmatic.jar --direct direct --runs runs \
  --study published.tsv --scratch imports --out comparisons.json
```

The verifier checks raw caller tables byte for byte, reruns the Java importer, independently calculates feature rows and counts, and records discrepancies with the publication separately. Omitting `--runs` checks only table import and the study comparison. This validation covers the specified archaeal RNA counts. It does not repeat binning, whole-study analysis or quality classification.
