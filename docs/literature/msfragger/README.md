# MSFragger in three human proteomics studies

**Search status — skipped.** A licensed MSFragger installation was unavailable on the reviewed Windows workstation and authorized Linux host. The three papers used the search engine. Their released files support the comparisons below. The [Java fragment calculations](../human-fragments.md) now cover the published hyperscore, a TSV export audit and scoring supplied human candidates against one centroided mzML run. The original searches remain pending.

**Deposit check, 20 December 2026.** [P027 in PRIDE](https://www.ebi.ac.uk/pride/archive/projects/PXD068578) and [Supplementary Table 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC12779559.1/41586_2025_9853_MOESM6_ESM.xlsx) agree on all 20,410 cells across 2,041 proteins when joined by accession. No accession occupies the same row in both files. Control and CAAP1 totals are 2,778 and 5,884. These protein results cannot identify the individual peptide-spectrum matches. [P133 in PRIDE](https://www.ebi.ac.uk/pride/archive/projects/PXD066297) now lists nine files including a community SDRF annotation. Its purported FASTA still lacks protein sequences. RAW checks cover file size and the first 128 bytes. The [live verifier](verify_p027_deposit.py) checks the deposits separately from the earlier inventory below.

| Paper | Reported search | Recovered evidence and replay requirements |
| --- | --- | --- |
| [P027, CAAP1](https://doi.org/10.1038/s41586-025-09853-8) | The authors searched human SwissProt for proteins co-immunoprecipitating with 3×HA–CAAP1 in HEK293T cells. They used FragPipe 18.0, up to two missed tryptic cleavages, fixed carbamidomethyl-C, variable oxidized M with up to four variable modifications per peptide, 10 ppm precursor tolerance and 0.04 Da fragment tolerance. PeptideProphet filtered peptide hits at 1% FDR. | Supplementary Table 4 lists 2,041 proteins with distinct accessions and counts for the control and CAAP1 preparations. A search replay requires the original spectra, MSFragger version and database release. The published materials reviewed here supply the counts. |
| [P038, TM184C](https://doi.org/10.1038/s41586-026-10993-8) | The gel experiment used MSFragger to search collision-induced dissociation spectra against human SwissProt. Separately, the on-bead phosphopeptide experiment used Sequest within Proteome Discoverer 2.5. | The Figure 2 source workbook describes panel j as a phosphosite model. The three on-bead phosphosites come from the Sequest analysis. A replay of the gel experiment requires its spectra, database release and search configuration. No gel spectrum or peptide-spectrum match table was identified in the reviewed release. |
| [P133, PTGES3](https://doi.org/10.1038/s41588-025-02388-8) | The authors ran MSFragger inside a default FragPipe label-free quantification workflow using human UniProt plus contaminants and decoys. PeptideProphet and ProteinProphet validated peptide/protein identifications at 1% FDR. | PRIDE PXD066297 contains six Thermo RAW files, a protein report and one mislabeled database file. For an exact replay, obtain the original target/decoy/contaminant FASTA, search configuration and engine version. The paper does not specify the version. |

## Published counts

In P027, 1,154 proteins had nonzero control counts and 1,263 had nonzero CAAP1 counts. The values below come directly from the authors' peptide-count worksheet. [Supplementary Table 4](https://s3.amazonaws.com/pmc-oa-opendata/PMC12779559.1/41586_2025_9853_MOESM6_ESM.xlsx)

| Protein in paper | Accession | Control | 3×HA–CAAP1 |
| --- | --- | ---: | ---: |
| AKAP17A | Q02040 | 3 | 20 |
| MSUT2 (gene ZC3H14) | Q6PJT7 | 0 | 76 |
| RTCB | Q9Y3I0 | 3 | 39 |

In P133, summing the six sample columns reproduced every published combined value for spectral counts, unique spectral counts and total spectral counts across all 3,857 protein groups. Sixty groups listed indistinguishable accessions. A range read verified each RAW header and the announced file size, totaling 6,522,780,796 bytes across six files. This check covered 128 bytes per RAW file. The samples retain the authors' numeric labels. [Study output receipt](STUDY-OUTPUTS.json) · [PRIDE project](https://www.ebi.ac.uk/pride/archive/projects/PXD066297)

**P133 database error.** The 4,568-byte file named `2023-04-10-decoys-uniprot_hum_proteome.fasta` contains a 37-line PRIDE submission manifest describing a different study. There are zero FASTA headers and no protein sequences. Its SHA-256 is `237d5c0d23923b5ee8e57b1a2528d82f203be63f1b628b7d802bb1c8a1c50034`. The eight-file inventory contains no search-level pepXML, PSM table or engine log. [Deposited file](https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/08/PXD066297/2023-04-10-decoys-uniprot_hum_proteome.fasta) · [Eight-file inventory](PRIDE-FILES.json)

Original Philosopher 4.2.2 exited successfully and produced a serialized database for the submitted manifest, an empty file, a header-only file and a valid one-record fixture. Its FASTA parser accumulates lines under the current header, which initially contains an empty string. The audit checks the deposited file's contents independently. Recreate each test in a fresh working directory with `philosopher workspace --init` followed by `philosopher database --annotate /absolute/path/to/input`. The header-only control was `>sp|P04637|P53_HUMAN` with one LF. The valid control used that header plus ` Cellular tumor antigen p53 OS=Homo sapiens OX=9606 GN=TP53 PE=1 SV=4`, followed by a second line `MEEPQSDPSV` and a final LF. [Philosopher comparison](PROPHET-DATABASE-CHECK.json) · [Upstream FASTA parser](https://github.com/Nesvilab/philosopher/blob/77f1d5adf417ef796a8389639bb5500596158618/lib/fas/fas.go)

## Runtime and related project commands

The official release and registration form listed MSFragger 4.4.1 on 5 December 2026. Its public GitHub tree contains the documentation, change history and parameter templates. The separately distributed Java engine uses the University of Michigan proprietary academic license. It grants departmental academic research and education use and restricts commercial use and redistribution. The current form requires a name, academic email and institution, plus acceptance of the Michigan terms, Thermo RawFileReader agreement and Bruker SDK agreement. To run the engine, provide the path to an existing licensed private installation or complete the official registration through the institution. The current FragPipe release is 24.0. Its GUI Java source declares GPL-3.0-or-later and its distribution identifies terms per component. A current engine also requires qualification against the historical study version and inputs. [Official MSFragger form](https://msfragger-upgrader.nesvilab.org/upgrader/) · [Official FragPipe release](https://github.com/Nesvilab/FragPipe/releases/tag/24.0) · [Version and license records](RUNTIME-SOURCES.json)

The project's `prophet` command runs PeptideProphet and ProteinProphet on existing search outputs. Its independent human control PXD083610 starts with the deposited MSFragger 4.1 pepXML. The project's `metaboanalyst` command covers downstream proteomics operations including P133 comparisons. Neither qualification executed an MSFragger search. [Prophet qualification](../prophet-studies/QUALIFICATION.json) · [MetaboAnalyst qualification](../metaboanalyst-proteomics/QUALIFICATION.json)

## Native precursor search

Use [human-precursors](../human-precursors.md) for a Java search over tryptic peptide masses in a supplied human FASTA. It supports neutral-mass queries and checks an independent MSFragger 4.1 control against four combinations of database and mass rules. The controls recover all primary IDs under the documented alternative. They retain 659 alternate assignments that only agree after I/L equivalence. **Original spectrum search remains pending.** Keep this control distinct from P027, P038 and P133.

## Reproduction and storage

Run the following commands from the repository root with Python 3 and openpyxl. Supply the catalog's three original gzipped PMC XML files as `PMC12779559.xml.gz`, `PMC13581589.xml.gz` and `PMC12695660.xml.gz`. The study audit fetches the original public supplements, P133 report, submitted database and RAW headers. The runtime audit checks live upstream releases and reads public license documents.

```sh
python -B tools/literature/msfragger/study_audit.py /path/to/catalog/xml docs/literature/msfragger/PRIDE-FILES.json new-study-output.json
python -B tools/literature/msfragger/runtime_sources.py new-runtime-sources.json
```

The full P027 and P038 workbooks have verified GCS generations. The existing MetaboAnalyst archive holds the full P133 protein report and paper workbook. Each manifest includes its restore commands, original URLs, byte sizes and SHA-256. The scientific audit and its repeat run produced identical study-output JSON. [P027 and P038 references](REFERENCE-GCS.json) · [P133 references](../metaboanalyst-proteomics/REFERENCE-GCS.json)
