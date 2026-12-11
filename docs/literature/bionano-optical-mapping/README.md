# Human optical mapping with Bionano files

Run `bionano --help` in the OmicsMatic CLI. Each command writes a new result directory containing its status and a manifest of input and output hashes. Chromosome identifiers and assembly versions must agree between files.

| Command | Required inputs | Result |
| --- | --- | --- |
| `normalize-coverage` | A molecule-alignment reference CMAP with per-label `Coverage`, plus a text file listing comparable control CMAPs | Writes pooled control coverage, its ratio to the genome-wide median and normalized query depth for each matched label. It matches chromosome, site, channel, position and contig length, independent of row order. |
| `cnv-review` | A Solve `cnv_calls_exp.txt` table. Add the matched `cnv_rcmap_exp.txt` for label support | Retains the reported call, its type, fractional and integer copy numbers and mask annotation. Summarizes raw depth, normalized depth and fractional copy number across labels inside its inclusive endpoints. Optional confidence and mask filters record a decision on every source call. |
| `smap-review` | An original SMAP, plus the evidence required by the selected review profile | Reviews individual structural variants, records missing evidence and supports selection using source-reported population control frequencies. See the command help for the P225 evidence and coordinate options. |
| `smap-to-vcf` | A matched human SMAP, reference CMAP and XMAP, an assembly accession and a sample name | Runs Bionano’s original converter in a user-supplied Python 2.7 runtime and retains its VCF and log. |

## Copy-number coverage

```text
bionano normalize-coverage --input query_r.cmap --controls controls.txt --out normalized
bionano cnv-review --input cnv_calls_exp.txt --labels cnv_rcmap_exp.txt --out segment-evidence
```

List one control file per line in `controls.txt`. Relative paths resolve from that file’s directory. Choose molecule-alignment depth from the same enzyme and reference. A de novo assembly reference map can have the same chromosome positions but measure a different quantity. The median uses the sites with coverage observed in every control, including observed zeros. A missing query, missing control depth or zero denominator is reported per site. An overall zero median stops the analysis. Controls determine the interpretation of the resulting depths. Segmentation, baseline-ploidy estimation and variant calling require additional stages. [Bionano fractional CN method, pp. 17–25](https://bionano.com/wp-content/uploads/2023/01/30110_Rev.L_Bionano-Solve-Theory-of-Operation-Structural-Variant-Calling.pdf#page=17)

For segment review, the `labels` count includes every nonzero-channel site in the closed interval, including both endpoints. Each mean has a separate count of finite measurements. A label can support overlapping calls. The original integer copy-number field may be diploid for a reported fractional gain or loss. Use the source type when interpreting the original call.

## Original SMAP conversion

```text
bionano smap-to-vcf --input calls.smap --reference aligned_r.cmap --xmap aligned.xmap --sample HG002 --accession GCA_000001405.15 --python /path/to/python2.7 --script /path/to/smap_to_vcf_v2.py --out converted
```

The tested historical script is MIT licensed. Download the pinned file and supply an interpreter that can run Python 2.7 code. The command help also documents two environment variables for local configuration. Supply the accession for the assembly actually used to construct the reference map. The converter writes the supplied accession into the VCF. [Original Bionano converter](https://github.com/bionanogenomics/Smap2vcf/tree/19205ac675f08650c1c0358a246593442c9bf525)

## Public-data comparisons

| Public comparison | Observed result |
| --- | --- |
| GRCh37 human stem-cell query 10-C with WT LMNB1_RFP and PSEN1 +/+ as a two-line technical panel | Independent calculations matched all 571,843 label records. The median pooled depth was 163. The panel gave defined depths at 571,772 sites. The other 71 had undefined normalized depth. The mean absolute difference from the deposited Solve normalized depths was 9.345 coverage units with this different panel. |
| Three GRCh37 Solve 3.7 cell-line segment tables | Native review preserved 128, 120 and 143 calls. In each sample one source interval contained no observed labels. Its call remains in the output with zero contributing sites and missing means. |
| GRCh38 OMKar calls and label measurements | The native interval review preserved all 166 calls and matched 34,355 assignments of labels to intervals and all 498 interval means. |
| GIAB HG008 Access selection | Selecting calls absent from controls reproduced the deposited 105-record SMAP byte for byte from 1,778 high-confidence input records. |
| GIAB HG002 original converter | The packaged invocation matched all 8,091 directly converted records. The deposited VCF has 8,093 records, including 8,063 identical records. For 28 shared IDs the duplication class differs, and two deposited inversions have no record in the historical converter output. The deposited header states GCA_000001405.1 although the map is GRCh38. The replay specifies GCA_000001405.15. |

Restore inputs with [the source manifests](ORIGINAL-REFERENCES.json) and run the [packaged comparison](../../../tools/literature/bionano-optical-mapping/qualify.py). The [SMAP guide](SMAP.md) gives the separate replay of the original Access selection. [Copy-number and VCF results](COPY-NUMBER-VCF-VALIDATION.json) · [Original converter comparison](ORIGINAL-CONVERSION.json)

## Warnings and required actions

**SKIP3** means an input, a required annotation or an upstream runtime is unavailable. Supply the file named in `WARNINGS.md` or configure the interpreter and converter, then use a new output directory. **FAIL2** records malformed input, incompatible label identities or a failed upstream process. Check the cited row, assembly, enzyme and source-file pairing. The original converter can finish while warning about equal or reversed coordinates. The CLI reports the count on stderr, in its manifest and in WARNINGS.md. For converter failures, inspect `original.log`.

**The original P082 and P225 optical-mapping pipelines remain unverified.** Repeating their historical calls requires the study’s raw optical maps, the matching reference, control panel, mask and software editions. P225 also requires the manual review decisions. The catalog identifies the operations each paper actually reports. [Paper evidence](PAPERS.md)
