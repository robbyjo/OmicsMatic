# Annotate GWAS variants with HaploReg

OmicsMatic queries the Broad Institute’s HaploReg v4.2 service for GRCh38 positions and alleles, population frequencies, GENCODE and RefSeq gene distances, Roadmap chromatin states, and population-specific linkage disequilibrium. A saved response can be replayed offline. The Java command needs no additional software installation. [HaploReg](https://pubs.broadinstitute.org/mammals/haploreg/haploreg.php) · [Database construction and LD window](https://pubs.broadinstitute.org/mammals/haploreg/documentation_v4.html)

### Annotate variants

```sh
java -jar omicsmatic-0.4.1.jar haploreg --ids rs6751481,rs74258942 \
  --allow-network true --out splicing-variants
```

The default queries annotations for the listed variants. Each live request sends one rsID to Broad. Use `--input ids.txt` to supply one identifier per line. To include tissue group, mnemonic and description in `chromatin.tsv`, supply `--epigenomes epigenomes.tsv`. The reference receipt gives the pinned GCS object, generation and SHA-256 for the 127-row key. [Reference recovery](literature/haploreg/REFERENCE-GCS.json)

### Look up an LD pair

```sh
java -jar omicsmatic-0.4.1.jar haploreg --ids rs10494217,rs61806199,rs4659153 \
  --population EUR --r2 0.8 --pairs rs10494217:rs61806199,rs10494217:rs4659153 \
  --allow-network true --out tbx15-ld
```

Supply the population explicitly for LD. HaploReg uses 1000 Genomes Phase 1 group codes AFR, AMR, ASN and EUR. The available minimum r² values are 0.2, 0.4, 0.6, 0.8 and 1. Records can recur for different query variants. The output keeps that relationship.

| Output | How to read it |
| --- | --- |
| `results.tsv` | One row per returned query variant or proxy. Annotation-only queries leave LD fields blank. |
| `pairs.tsv` | Requested pairs, population, threshold and returned LD. A blank r² means the service supplied no value for this request. |
| `genes.tsv` | Separate GENCODE and RefSeq records with the original ID, name, direction code and distance. In the source a direction and distance of zero denote a variant within the gene. |
| `chromatin.tsv` | One annotation per variant, epigenome and model. The core 15-state model, imputed 25-state model and histone marks have separate rows. |
| `queries.tsv` | Status and record count for each requested rsID, including missing identifiers. |
| `source/` | The exact provider text, including additional annotation fields, and a manifest binding each SHA-256 to its rsID, population, threshold and provider edition. |

To replay the LD lookup, substitute `--snapshot tbx15-ld/source` for `--allow-network true` and supply a fresh output directory. Keep the same population and threshold. Use `--snapshot-sha256` with a separately retained manifest digest to verify the identity of the snapshot. A subset of the saved rsIDs can be replayed.

**Warnings and required actions**

- **Unreported pair.** Leave r² and D′ missing. HaploReg documents a 250 kb LD calculation window and only returns records meeting the selected threshold. Obtain study-matched genotypes or another suitable LD reference when a numeric estimate is required.
- **Missing coordinates.** A returned variant can have valid LD and blank hg38 coordinates. Inspect `WARNINGS.md` before joining by position. Some Broad text exports add the literal `Array` before the chromosome field. The command records this and preserves the original bytes.
- **Unavailable provider or snapshot, exit 3.** Use a matching saved source directory, or enable network lookup where permitted. If neither is available, skip the analysis. An incompatible response, mismatched population, malformed input or failed checksum returns exit 2. Inspect the warning, correct the cause and rerun to a new output directory. Partial tables are retained under `partial/`.
- **Historical editions.** P169 used v4.1 gene distances for colorectal cancer gene prioritization. The source list and annotation choice remain unresolved, and this implementation qualifies v4.2. [P169](https://doi.org/10.1038/s41588-024-01900-w)

**Study checks.** In the core chromatin model, rs6751481 had transcription-start-site flanking states in five blood/T-cell epigenomes and enhancer states in five others. rs74258942 had an enhancer state in one such epigenome. The frequencies, tissue and model matter when interpreting P073’s promoter and enhancer descriptions. P192 reports r² of zero for rs10494217 and rs4659153 without identifying the HaploReg population. The v4.2 EUR query returned no pair. Their hg38 positions are 304,605 bp apart. [P073](https://doi.org/10.1038/s41588-024-02019-8) · [P192](https://doi.org/10.1016/j.ajhg.2024.10.001) · [Qualification results](literature/haploreg/QUALIFICATION.json)

The accompanying catalog audit also recovered two papers that spelled the Illumina converter `Bcl2fastq2`. The bcl2fastq runtime remains skipped pending an eligible installation and instrument-generated inputs. [Twelve paper records](literature/haploreg/BCL2FASTQ-SOURCE-ROLES.json) · [Required actions](literature/BCL2FASTQ_RUNTIME_STATUS.md)
