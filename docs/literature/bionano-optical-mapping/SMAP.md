# Review of human optical-map structural variants

`bionano smap-review` reads previously called optical-map variants. It preserves every SMAP input column and original call ID, evaluates available evidence, and accepts documented manual decisions. The command works with local text or gzip-compressed SMAP files.

```sh
java -jar omicsmatic.jar bionano smap-review --input calls.smap --out inventory
java -jar omicsmatic.jar bionano smap-review --profile absent-controls \
  --input annotated-high-confidence.smap --out unique
java -jar omicsmatic.jar bionano smap-review --profile p225 --reference-build GRCh38 \
  --input annotated.smap --mask-bed difficult-regions.bed --mask-mode span \
  --position-origin one --contig-key mapping.tsv --out reviewed
```

**Warnings and required action.** `SKIP3` means an input or required annotation is unavailable. A partial P225 audit can still show the evidence present for each call. Supply the matching mask and healthy-control annotation, then use a fresh output directory. For `absent-controls`, any independent call without a healthy-control percentage suppresses the entire selected export. The 48 ancillary inversion-detail rows marked −1.0 in the original HG008 file are retained as linked details in the audit. `FAIL2` means the input is invalid or conflicts with the requested build or review evidence. Inspect `WARNINGS.md`. A valid inventory can contain zero calls. The command does not run Bionano Solve, assemble molecules, infer disease relevance, or make clinical decisions.

## Available reviews

**Inventory.** `results/calls.tsv` contains the input SMAP columns and nine additional fields. Original numeric strings, query IDs, reference contigs, decimal coordinates, allele fractions and linkage IDs are preserved. `results/summary.tsv` counts rows by source type and review state. An `inversion_partial` row provides supporting information. Two `inversion_paired` rows may describe the same inversion. Use the original `LinkID` to follow a relationship; row counts cannot be interpreted as counts of independent events. P082 reports Solve 3.7 rare-variant mapping and fractional copy-number analysis and lists Access 1.7.1. Its report gives no Access filter configuration. Inventory is available for those kinds of SMAP exports. [P082 methods](https://doi.org/10.1038/s41588-024-01999-x), [Bionano SMAP format specification](https://bionano.com/wp-content/uploads/2025/08/CG-00045-OGM-File-Format-Specification-Sheet.pdf).

**Absent from annotated controls.** `--profile absent-controls` writes `results/selected.smap` with source SMAP headers, original columns, source row order and LF line endings. A call qualifies at exactly zero percent in the selected healthy-control annotation. Use a previously qualified, high-confidence input when repeating the HG008 selection. The HG008 deposit used Bionano Access 1.8 and Solve 3.8 on GRCh38. Its public README describes how the two original high-confidence exports differ. All 105 selected rows and all header bytes from 1,778 original high-confidence calls reproduced the authors’ 52,462-byte UniqueSVs.smap. [HG008 README](https://giab.s3.amazonaws.com/data_somatic/HG008/Liss_lab/analysis/Bionano_OpticalMapping-analysis_20231019/README_Bionano.md), [authors’ selected SMAP](https://giab.s3.amazonaws.com/data_somatic/HG008/Liss_lab/analysis/Bionano_OpticalMapping-analysis_20231019/MGH3066_RVA_400x_UniqueSVs.smap).

**P225 candidate review.** P225 reviewed optical brain maps in Access 1.6.1 after analysis in Solve 3.6.1. It removed difficult GRCh38 regions, retained calls with healthy-control prevalence below 1%, applied event-specific confidence thresholds and manually curated the remaining events. Exactly 1% is excluded. The paper gives score thresholds without an equality convention, so exact ties receive `BOUNDARY_REVIEW`. The command preserves the paper's distinction between the reported event classes. [P225 article](https://doi.org/10.1016/j.ajhg.2024.07.002), [Document S1, p. 15](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339625.1/mmc1.pdf#page=15).

| Event class | Reported confidence threshold | Native treatment |
| --- | ---: | --- |
| Insertions and deletions | 0 | Negative-one confidence means unavailable. Positive confidence exceeds the threshold. |
| Inversions | 0.7 | Recognized inversion and paired-breakpoint types retain the source linkage. Partial detail stays auxiliary. |
| Intrachromosomal fusion | 0.3 | Supply reviewed event-class evidence for a supported same-contig translocation row. |
| Intrachromosomal translocation | 0.65 | The supplement uses “intrachromosomal” for both categories. Supply reviewed evidence to distinguish them. Interchromosomal calls have no assigned cutoff. |
| Duplication | Unscored | The reported placeholder is −1. Other values require review. |

A definite frequency, score or mask exclusion is recorded even if another criterion remains unknown. Calls passing all applicable screens enter `QUEUE_FOR_MANUAL_REVIEW`. Unknown classes, incomplete breakpoints and boundary scores may remain unresolved. Every original row remains visible. Manual decisions come exclusively from analyst-supplied evidence and appear alongside the automated result.

## Reference and phenotype evidence

- The default healthy-control percentage field is `Present_in_%_of_BNG_control_samples`. Use `--control-column same-enzyme` to select the annotated same-enzyme percentage. Confirm the database version, reference build and sample denominator match the intended analysis. Within-specimen `SVfreq` and `VAF` remain separate original fields. [Bionano SMAP and SVfreq definitions](https://bionano.com/wp-content/uploads/2025/08/CG-00045-OGM-File-Format-Specification-Sheet.pdf).
- A tab-separated evidence file supplied with `--evidence` must contain `smap_sha256` and `SmapEntryID`. It may also contain `control_percent`, `event_class`, `manual_decision` and `manual_note`. Frequencies range from 0 to 100. Existing and supplied percentages must agree. Event-class values are `intrachromosomal_fusion` and `intrachromosomal_translocation`. Decisions are `retain`, `reject` or `pending`. A note is required for an explicit retain or reject.
- Provide a BED mask on the same build as the SMAP. For distinct contig namespaces, supply a two-column tab-delimited key headed `ref_id` and `bed_contig`. Source map IDs must be matched to their actual reference key. The command converts each nonmissing fractional map position to its containing base using the floor, then subtracts one if `--position-origin one` was specified. Choose the origin documented for your input. BED starts are included and ends are excluded.
- `--mask-mode breakpoints` tests each mapped endpoint. `--mask-mode span` also tests the interval between endpoints for same-contig non-translocation rows; translocations use only their endpoints. A known endpoint overlap can exclude a row with an unknown partner. Otherwise a missing breakpoint or mapping remains unresolved. P225 gives no original mask bytes, overlap formula or map-coordinate origin in the cited supplement. These are explicit analysis choices, recorded in the manifest.

## Public comparisons

The independent verifier reads complete human GRCh38 SMAPs from GIAB HG002 and the OMKar example, the paired GIAB HG008 exports, and six smaller preannotated hg19 human VAP excerpts from nanotatoR 1.20.1. The HG002/OMKar unannotated formats retain within-sample molecular frequencies. The annotated files supply actual original control percentages. The hg19 examples include overlapping demonstrations of the same families and sample IDs. [GIAB HG002 optical maps](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/analysis/Bionano_haplotype_SV_DLS_06172019/), [nanotatoR original version](https://github.com/VilainLab/nanotatoR/tree/8380b3e57d00270f79d5dac332ad6321e16a76aa/inst/extdata).

The GRCh38 HG008 P225-style screen explicitly substitutes the 829 genomic intervals in UCSC’s hg38 gap track. On the 1,778 high-confidence HG008 rows this excluded 1,596, queued 118 for manual review, retained 48 supporting inversion detail rows and left 16 unresolved. Seventy-four rows overlapped the supplied mask. These counts describe the independent HG008 sample. A separate GRCh37 inventory validates a genuine 2,322-interval vendor mask released with another human optical-map dataset, matched to the genome build of the NA12878 VAP file. Neither mask is authenticated as P225’s original resource. The published P225 manual decisions and the P082 molecular analysis remain unreplayed. [UCSC hg38 gap table](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/gap.txt.gz), [GRCh37 optical-map archive](https://zenodo.org/records/10422172).

`SMAP-REFERENCES.json` records sources, SHA-256, exact GCS generation and full readback for the annotation excerpts, HG008 files, license notice and UCSC gap table. Restore the separate `ORIGINAL-REFERENCES.json` bundle for the HG002, OMKar and GRCh37 inputs. Run the following from the project root.

```sh
python tools/literature/bionano-optical-mapping/smap_verify.py \
  --jar omicsmatic.jar --refs restored-smap-references --omkar restored/OMKar \
  --hg002 restored/GIAB-HG002 --hg19-mask restored/hiPSC-S21-7D/sv_mask.bed \
  --work new-check --receipt new-receipt.json
```

`SMAP-VALIDATION.json` identifies the exact packaged JAR, the number of original and derived cells compared, row counts and dispositions, and the content identity of the original versus generated HG008 selection.
