# InterProScan protein annotation

The `interproscan` command runs release-matched InterProScan 5 locally on protein FASTA files. It also reads existing InterProScan 5 match tables on Windows or Linux. The catalog links three crop studies. Millet used version 5.52-86.0 for gene annotation and GO/Pfam annotation of differentially expressed genes. Wheat used 5.73 for high-confidence gene annotation and protein domain prediction. Cucumber reported 5.59_91.0 for its initial domain-based annotation. [Millet methods](https://doi.org/10.1038/s41588-023-01571-z) · [Wheat methods](https://doi.org/10.1038/s41588-026-02678-9) · [Cucumber methods](https://doi.org/10.1038/s41588-026-02682-z)

## Run an original scan

Choose the 64-bit Linux release directory containing `interproscan.sh`, `interproscan-5.jar`, `interproscan.properties`, and the matching member databases under `data/`. The supported release identifiers are `5.52-86.0`, `5.59-91.0` and `5.73-104.0`. The upstream release notes publish archive checksums. Run the release’s indexer inside that directory before the first scan. Use `python3 initial_setup.py` when supplied by the historical release or `python3 setup.py -f interproscan.properties` when it supplies the newer setup script. The packaged CLI uses its usual Java runtime. The upstream process can use a separate Java installation. [Official releases](https://github.com/ebi-pf-team/interproscan/releases) · [Upstream installation](https://interproscan-docs.readthedocs.io/en/v5/HowToDownload.html)

The private project bucket holds the original distributions with their signature databases. To restore one on a Linux host with access, run the following from the project checkout. The target parent must have enough space for extraction and indexing. The archive checksum is verified before extraction. [Reference manifest and public source URLs](literature/interproscan/REFERENCE-GCS.json)

~~~sh
set -eu
version=5.73-104.0
archive="interproscan-$version-64-bit.tar.gz"
parent="$HOME/.local/opt/omicsmatic/interproscan"
mkdir -p "$parent"
test ! -e "$parent/$version"
manifest=docs/literature/interproscan/REFERENCE-GCS.json
uri=$(python3 -c 'import json,sys; r=json.load(open(sys.argv[1]))[sys.argv[2]]; print(r["uri"]+"#"+r["generation"])' "$manifest" "$archive")
expected=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))[sys.argv[2]]["sha256"])' "$manifest" "$archive")
gcloud storage cp "$uri" "$archive"
printf '%s  %s\n' "$expected" "$archive" | sha256sum -c -
mkdir "$parent/$version"
tar -xzf "$archive" --strip-components=1 -C "$parent/$version"
(
  cd "$parent/$version"
  if test -f setup.py; then python3 setup.py -f interproscan.properties; else python3 initial_setup.py; fi
)
~~~

On the project Linux host, release `5.73-104.0` is installed under this prefix. Restore `5.52-86.0` or `5.59-91.0` from the pinned archive when needed. Set `--home` to the release directory.

~~~sh
java -jar omicsmatic.jar interproscan --method scan \
  --edition 5.73-104.0 --home "$parent/$version" \
  --java-home /usr/lib/jvm/java-11-openjdk-amd64 \
  --fasta crop-proteins.faa.gz --cpu 2 --out crop-annotations
~~~

The command always runs protein analysis with network match lookup disabled (`-dp`) and requests InterPro entries (`-iprlookup`). GO terms and pathways are enabled by default. Switch them off individually with `--goterms false` or `--pathways false`. To run selected databases, supply, for example, `--applications Pfam,ProSiteProfiles`. Without this option the release selects its configured default applications. Keep the original `results/matches.tsv` for application-specific scores, pathway assignments and match-level detail. The execution log, version and input checksums accompany the results. [Upstream run options](https://interproscan-docs.readthedocs.io/en/v5/HowToRun.html)

## Summarize an existing table

~~~sh
java -jar omicsmatic.jar interproscan --method summarize \
  --matches matches.tsv.gz --fasta original-proteins.faa --out summaries
~~~

The Java command accepts the headerless upstream TSV, including 11-column basic output, 13-column InterPro output and optional GO and pathway columns. For a 14-column table containing pathways use `--extra-column pathways`. The original FASTA is optional. When supplied, its first whitespace-delimited identifier, sequence length and uppercase amino-acid MD5 must match every TSV row. Use the same protein sequences that were submitted to the scanner. [Upstream TSV format](https://interproscan-docs.readthedocs.io/en/v5/OutputFormats.html)

| Result | Contents |
|---|---|
| `proteins.tsv` | One line per protein, match count, applications, distinct signatures, InterPro entries and residues inside the union of reported match spans. |
| `pfam-domains.tsv` | Every Pfam occurrence, in input order, with one-based inclusive coordinates and the original score. |
| `protein-go.tsv` | One line per distinct protein and GO term. Source labels are retained when the scanner supplied them. |
| `wheat-example-go.tsv` | Optional, headerless reproduction of the wheat repository example’s one-row-per-protein selection. Enable it with `--wheat-selection true`. |

**The wheat example compares score strings.** Its Python script keeps one GO-bearing match per protein and retains the first row at a tie. On the authors’ released example, the Java command reproduced all 180 selected rows byte for byte. For 97 proteins that selection differed from the union of reported GO terms. The example table has 2,819 matches for 241 proteins and is dated 2023. Its inclusion in the authors’ repository establishes its role as a workflow example. [Authors’ code and example input](https://github.com/Lucio-Yang/Pan-genome/tree/18a837162977d7a331a702c5990df1bd8f29edee/05.Pan-syntenic_gene_analysis/2.Phylogenetic_analysis/GO_enrichment)

## Direct comparisons on public crop proteins

Every packaged match record agreed with a direct call to the same release, allowing for order and execution date. Millet used deposited BC264 coding sequences, wheat used high-confidence Kronos models, and cucumber used the 9930 RefSeq proteome. Each panel contained 12 proteins. [Qualification and selected member database versions](literature/interproscan/QUALIFICATION.json) · [Reproduction instructions](literature/interproscan/reproduce.md)

| Profile | Release | Proteins with hits / queries | Match records | Pfam occurrences | Protein–GO pairs |
|---|---|---:|---:|---:|---:|
| Millet, default applications | 5.52-86.0 | 12 / 12 | 118 | 16 | 11 |
| Millet, Pfam only | 5.52-86.0 | 8 / 12 | 16 | 16 | 6 |
| Wheat, default applications | 5.73-104.0 | 11 / 12 | 87 | 12 | 17 |
| Cucumber, default applications | 5.59-91.0 | 12 / 12 | 134 | 19 | GO disabled |

Both identifiers for one repeated sequence retained the same Pfam occurrence. A two-residue control remained in the protein summary with zero hits. Version 5.52 emits a work-directory retention warning. Check the upstream log for additional diagnostics. The CLI removes its own temporary working directory after the scan.

## Warnings and required actions

- **Exit 3** means the requested scanner or release configuration is unavailable. Install the matching release, databases and supported Java on an authorized Linux host. If installation is unavailable, skip the scan. Use the native summary command when an original TSV is available.
- **Exit 2** means a request, input, upstream run or output check failed. Read `WARNINGS.md` and `scan.log` if present. Check member-database setup, input protein IDs and sequence digests. Retry with a new output directory.
- **A match TSV omits proteins without hits.** Supply the original FASTA to recover the denominator. For a valid empty match table with a supplied FASTA, the protein report retains every query with zero matches.
- Every signature score has the semantics of its member database. The interval union counts residues inside the reported start-to-end spans. Biological interpretation of domain architecture, selection of resistance-gene models and downstream enrichment require the corresponding study definitions and inputs.
