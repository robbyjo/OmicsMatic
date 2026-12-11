# Bionano original software and human optical maps

## Runtime coverage

**Skipped for P082 and P225.** Reproducing the original Bionano molecule alignment, de novo assembly, structural variant calls, copy-number calls and Access review requires the study data, the corresponding institutional Bionano installation and its references/parameters. Neither a configured Solve tool directory nor RefAligner was available on the authorized Linux host. Users who have these resources can run the study's original workflow and supply the resulting SMAP, XMAP, reference CMAP and CNV tables. Bionano publishes installation materials and a command-line guide. Its legal notice requires acceptance of any accompanying software agreement before download or installation. [Vendor downloads](https://bionano.com/software-downloads/) · [Legal notice](https://bionano.com/legal-notice/) · [Solve 3.7 command-line guide](https://bionano.com/wp-content/uploads/2023/01/30205-Guidelines-for-Running-Bionano-Solve-Pipeline-on-Command-Line.pdf)

The separate historical **SMAP-to-VCF converter** is the original 2016 MIT-licensed Bionano Python 2 program. Use the pinned official revision in the archive below. Solve 3.7 also documents a later converter that accepts optional CNV input and a mask switch. The historical version supports SMAP and its matching maps. [Historical Bionano source and license](https://github.com/bionanogenomics/smap2vcf/tree/19205ac675f08650c1c0358a246593442c9bf525) · [Solve 3.7 guide, page 24](https://bionano.com/wp-content/uploads/2023/01/30205-Guidelines-for-Running-Bionano-Solve-Pipeline-on-Command-Line.pdf#page=24)

## Original converter qualification

The GIAB Ashkenazim son HG002, also called GM24385, has complete public human DLE-1 optical maps. Its submitters report assembly with Solve 3.2.1 and calling with Solve 3.4. They provide the SMAP, matching XMAP and aligned reference CMAP, and a VCF made from these calls. The CMAP header identifies a consensus assembly as its input. Its coverage therefore measures consensus-map alignments. The GRCh38 chromosome 1 length is 248,956,422. The deposited VCF nevertheless records the older accession `GCA_000001405.1`. The qualification explicitly supplied the documented GRCh38 accession `GCA_000001405.15`. [GIAB source README](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/analysis/Bionano_haplotype_SV_DLS_06172019/Readme.txt)

Running the unmodified program under the official Linux PyPy 8.1.1 / Python 2.7.18 interpreter yielded 8,091 unique VCF IDs and 5,141 original warning lines. The deposited VCF has 8,093 IDs. All 8,091 shared IDs retained their order, coordinates, QUAL, FILTER and genotype. Of these, 8,063 records matched in all ten columns. The other 28 encode inverted duplications as `INVDUP` in the historical program and `DUP` in the deposit. The deposit also contains the chromosome 7 inversions `SMAP3197` and `SMAP3206`. These observed differences matter when choosing a converter or reproducing deposited calls. [Full record comparison, file digests and arguments](ORIGINAL-CONVERSION.json) · [Official PyPy distributions](https://downloads.python.org/pypy/)

From an extracted reference archive, run the following to generate the public control. Set `PYPY2` to an absolute path to the Python 2.7 interpreter. The converter writes `direct/calls.vcf`. The verifier accepts a fresh direct VCF, the deposited VCF and the original diagnostic log.

```sh
mkdir direct
"$PYPY2" Bionano-smap2vcf/smap_to_vcf_v2.py \
  -s GIAB-HG002/exp_refineFinal1_merged_filter_inversions_nmc.smap \
  -r GIAB-HG002/exp_refineFinal1_merged_r.cmap \
  -x GIAB-HG002/exp_refineFinal1_merged.xmap \
  -n HG002 -o direct/calls -a GCA_000001405.15 -b True -i 1 \
  > direct/converter.log 2>&1
python3 "$OMICS_ROOT/tools/literature/bionano-optical-mapping/original_compare.py" \
  direct/calls.vcf GIAB-HG002/exp_refineFinal1_merged_filter_inversions_nmc.vcf \
  direct/converter.log conversion-comparison.json
```

## Genuine human copy-number profiles

| Data | Assembly | Available original outputs |
| --- | --- | --- |
| OMKar public human test input | GRCh38 | 574,052 label rows, CNV segments, SMAP, XMAP and original report |
| S21-7D, 10-C | GRCh37 | 571,843 molecule-depth rows, CNV segments, SV and CNV masks, original run report |
| S21-6D, WT LMNB1_RFP | GRCh37 | 571,843 molecule-depth rows, CNV segments and original run report |
| S21-11D, PSEN1 +/+ | GRCh37 | 571,843 molecule-depth rows, CNV segments and original run report |

The three human iPSC profiles use exactly the same ordered chromosome, chromosome length, site ID, label channel and position tuples. They contain different raw depth measurements. Their archives place each coverage table under `alignmolvref/copynumber`, and each report identifies Solve 3.7, pipeline 12429 and RefAligner 12463. The authors' metadata supplies the sample identities and gives a separate raw-data access route. These availability and coordinate checks support technical normalization across the three released profiles. The vendor's original normative panel and its scaled/normalized results are separate from this new comparison. The GRCh37 masks go with these profiles. OMKar has 574,052 GRCh38 sites and is processed separately. [Full site hashes and counts](ORIGINAL-LABELS.json) · [OMKar public test files](https://github.com/siavashre/OMKar/tree/03ae3941b26c6c3e571d70f248790c4446f0736a/test_input) · [Gallego Villarejo et al., 2024 dataset](https://zenodo.org/records/10422172) · [Publication](https://doi.org/10.3390/cells13060507)

The GIAB HG008 tumor deposit also provides a small Access-exported CNV BED file. The accompanying public call-pair study makes a separate comparison of AllSVs and UniqueSVs. Neither of those exports contains raw molecule-level coverage. [GIAB HG008 analysis directory](https://giab.s3.amazonaws.com/data_somatic/HG008/Liss_lab/analysis/Bionano_OpticalMapping-analysis_20231019/README_Bionano.md) · [Native SMAP evidence](SMAP.md)

## Restore the reusable inputs

Use the generation-pinned `restore_argv` and `archive.sha256` in [ORIGINAL-REFERENCES.json](ORIGINAL-REFERENCES.json). Verify that digest before extracting `original-public-references-v1.tar.gz` in a fresh directory. The receipt lists each file's original URL or original ZIP member name, byte count and SHA-256. The Zenodo source archives were selectively range-read and each complete extracted member passed its ZIP CRC. Each complete GCS archive byte was independently read back from the recorded generation. The actual software test runs can then be regenerated with the command above.
