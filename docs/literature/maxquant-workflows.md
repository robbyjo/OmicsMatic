# MaxQuant experiment design and export checks

**Already have proteinGroups.txt?** [Extract peptide, coverage and intensity matrices](protein-groups-audit.md) with `protein-groups audit --format tsv`. Use `--format p014` for the published fossil workbook. Its acquisition mode remains unspecified.

**Licensed execution remains pending.** Use the native Java `inspect` and `prepare` actions to review existing files. Both run offline. The optional MaxQuantCmd bridge has process tests with a stand-in. It has not been validated with a licensed search. Supply your own licensed installation and eligible data. Never upload your installation, license, private paths or unredacted vendor logs.

## Check settings before combining measurements

The first command checks a P144 export directory. Substitute paths to the locally installed OmicsMatic JAR and the original files. Use a fresh output directory on each run. The XML alone is sufficient to inspect a design. Supplying an export enables the corresponding checks.

```text
java -jar omicsmatic.jar reporter-quant mqpar --mqpar mqpar.xml --parameters parameters.txt --summary summary.txt --out review --no-log --no-config
java -jar omicsmatic.jar reporter-quant mqpar --mqpar mqpar.xml --action prepare --raw-dir raw --fasta-dir databases --out prepared --no-log --no-config
```

**Read `WARNINGS.md` and `analysis-status.json` first.** `OFFLINE` confirms that no search ran. The command keeps the original settings and export files intact.

| File | What to review |
| --- | --- |
| `runs.tsv` | One row per input in original order. Check experiment, fraction, zero-based parameter group, PTM and reference channel. A fraction value of 32767 represents an unset fraction. Preserve blank experiment labels. |
| `groups.tsv` | Verify the acquisition type, LFQ mode, minimum ratio count, multiplicity, isobaric label count, enzymes and modifications. Multiplicity and the number of reporter channels are separate. |
| `settings.tsv` | Confirm the recorded MaxQuant version, threads, matching between runs, iBAQ, quantification mode, minimum peptide length and FDR settings. An absent charge normalization setting is unknown. |
| `files.tsv` | Review required basenames and the order of library files. Create the indicated directory structure before relocation. |
| `qc.tsv` | With a summary, compare raw-file identities and run-specific scan counts. Retain the difference between tandem spectra, submitted searches and identifications. The Total row is a cross-check and is excluded from sample rows. |
| `manifest.yaml` | Input digests, settings checked, software step and counts. Keep this private along with any relocated XML. |

When supplied, `parameters.txt` must agree with the version and key quantitative settings, including peptide ownership, iBAQ, matching, minimum length and FDR. The summary may omit a column when the corresponding design field is unset. The parser accepts both historical capitalizations of MS/MS identified. For absent scan fields keep `NA` as missing. Check the raw names and measurements before downstream [TMT](maxquant-tmt.md), [iBAQ](ibaq/evidence.md) or [MaxLFQ](maxlfq.md) analysis.

## Relocate inputs

Use `prepare` with `--raw-dir` and `--fasta-dir`. Keep all input basenames unchanged. Both Windows and Unix source paths are understood. Supply local files, including complete directories for raw `.d` bundles. Distinct files with the same basename in one input directory are ambiguous. Use the original unambiguous design or correct the source configuration in MaxQuant.

For MaxDIA designs with explicit peptide, evidence and MS/MS libraries, add `--library-dir libraries`. Follow the names under `files.tsv`. Group indices begin with zero and library numbers begin with one. For example, place the first triple in `libraries/group-0/library-1/` and the second in `libraries/group-0/library-2/`. A missing member stops preparation. Keep alternative library arrangements, plugins, additional search databases and unrecognized external paths in their original software until separately validated.

Preparation writes a new `mqpar.xml` and `inputs.tsv`. It checks file presence, hashes each input and reads back the rewritten design. Check the hashes against your reference records. Existence and checksums alone cannot establish that a spectrum belongs to an experiment. The prepared XML points to absolute local inputs. Existing combined and search location fields point into the new output. Use a new destination for subsequent runs.

## Optional private runtime

**Skip if installation is unavailable or unauthorized.** No runtime is bundled. Consult the [vendor instructions](https://www.maxquant.org/static/main/pdf/Linux_MQ_Installation.pdf#page=3) for the matching edition. The bridge accepts a user-selected `MaxQuantCmd.dll` with `--runner` pointing to dotnet, or `MaxQuantCmd.exe` with its compatible launcher. The executable must support `--version` and report the XML version. Confirm that the requested thread count and free disk space suit your machine.

```text
java -jar omicsmatic.jar reporter-quant mqpar --action dry-run --mqpar mqpar.xml --raw-dir raw --fasta-dir databases --program MaxQuantCmd.dll --runner dotnet --out jobs --no-config --no-log
```

The explicit dry run invokes the vendor's `--dryrun` option. Review the numbered steps in `jobs.log`. A job list does not establish that a search will succeed. For an authorized full run, change the action to `run` and choose a different output directory. The timeout defaults to 86,400 seconds. Both actions use temporary private copies of the material and need room for those copies plus search results. Use a trusted, version-matched XML. The workflow does not install software or accept license terms.

A full run requires the expected `combined/txt` layout and checks matching parameters, summary rows and nonempty evidence and protein-group outputs. Review the actual vendor results independently. Embedded vendor paths can refer to temporary copies. The original instrument data remain untouched. Test with a small authorized control first.

| Status | Action |
| --- | --- |
| **SKIP3** | Restore missing files or provide a compatible private installation. If unavailable, keep the search skipped and use `inspect` with existing exports. |
| **FAIL2** | Correct the indicated XML, path, setting or table mismatch. For runtime errors review the command message and check permissions, disk space and version. Choose a fresh directory. Failed runs discard staged products. |
| **EXPERIMENTAL** | The licensed bridge still requires independent validation with real input files and a licensed installation. Keep MaxQuant and MaxDIA pending. |

## Public evidence

[Four-paper mapping](maxquant-workflows.tsv) · [Exact controls and archive ranges](../../tools/literature/mqdesign/inputs.json) · [Independent comparison](../../tools/literature/mqdesign/compare.py)

The [P144 Nature Genetics deposit](https://www.ebi.ac.uk/pride/archive/projects/PXD057390) records 21 fractions in one MS2 TMT10plex design. All 21 raw-file assignments matched the summary, including 1,564,791 MS/MS spectra and 336,851 MS/MS identifications in total. Its parameters use unique peptides. See [Andromeda evidence](andromeda.md) for differences between the deposited settings and manuscript. This check does not rerun peptide identification.

The [P014 deposit](https://massive.ucsd.edu/ProteoSAFe/dataset_files.jsp?accession=MSV000097173) lists four DIA raw files and search outputs. Its original DDA and MaxDIA XML settings and complete input libraries were unavailable. [P032](https://www.ebi.ac.uk/pride/archive/projects/PXD056255) supplies interaction reports and raw files. [P230](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339613/) reports processed measurements. No original design was inferred for those studies.

Across 12 designs in eight versions, the comparison checks 148 file assignments and four library triples. Six matching summaries provide 67 rows of measured counts. Other public controls, including [two-group Galaxy examples](https://github.com/galaxyproteomics/tools-galaxyp/tree/37eb5474c2059e0923712ed954655dca1940fa56/tools/maxquant/test-data), [MaxDIA](https://www.ebi.ac.uk/pride/archive/projects/PXD046219) and [TIMS MaxDIA](https://www.ebi.ac.uk/pride/archive/projects/PXD022589), test interoperability independently of the catalog studies.

Use Python 3.11+ and Java 21 for the offline comparison. To retrieve only missing small public controls, add `--fetch`. It verifies the listed digests and uses exact ZIP ranges where necessary. Relocation tests use temporary placeholder files to verify every path, setting and XML element. They contain no measured spectra. The verifier never supplies a licensed executable.

```text
python -B tools/literature/mqdesign/compare.py --inputs reference --java JAVA --jar JAR --report comparison.json
```
