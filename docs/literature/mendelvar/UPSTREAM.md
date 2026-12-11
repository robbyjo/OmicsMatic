# Running the original MendelVar gene-overlap analysis

`mendelvar original-overlap` starts the unmodified, pinned `run_gene_overlaps` from the MendelVar standalone pipeline. It extends transcript coordinates in the supplied reference, builds a GIGGLE index, searches the prepared intervals and joins the overlapping HGNC genes to disease records and aliases. The output `disease_overlap.txt` retains the source’s 20-column format when supplied with the standard reference. This command covers the original gene-overlap stage. INRICH ontology enrichment, LDlink interval creation and ClinVar variant-overlap calculations are separate upstream operations. [Pinned module](https://github.com/MRCIEU/mendelvar_standalone/blob/3b06b9f957d319f6cf4cfdc8de13a505951e0de2/user_input/find_gene_overlaps.py) · [Original workflow](https://github.com/MRCIEU/mendelvar_standalone/blob/3b06b9f957d319f6cf4cfdc8de13a505951e0de2/user_input/run_mendelvar.py)

```sh
java -jar "$jar" mendelvar original-overlap \
  --intervals "/analysis/thyroid index intervals.tsv" \
  --reference "/references/private MendelVar" --assembly GRCh38 \
  --python "/opt/mendelvar/bin/python" --bin-dir "/opt/giggle/bin" \
  --gene-upstream 0 --gene-downstream 0 --out "/analysis/thyroid overlap"
```

Provide a headerless, tab-separated file with chromosome (`chr1` through `chr22`, `chrX` or `chrY`), integer start, integer end and index ID. The coordinates must already be on the selected assembly. Use the exact numeric search bounds you want to pass to GIGGLE. For the real CAMTA1 transcript, the verified original search includes both endpoints and a query consisting of a single coordinate. The command stages the input under a fixed filename and does not interpolate user paths into upstream shell commands.

The reference directory must contain the files below. The first path depends on the assembly. Use consistent gene definitions, HGNC identifiers and gene–disease records from your permitted data source. [Original reference setup](https://github.com/MRCIEU/mendelvar_standalone/blob/3b06b9f957d319f6cf4cfdc8de13a505951e0de2/mendelvar_initial_setup.md)

| Contents | Relative path |
|---|---|
| GRCh38 GENCODE/APPRIS transcripts | `genome/gencode.v31.annotation_filtered_transcript_appris_final.txt` |
| GRCh37 GENCODE/APPRIS transcripts | `genome/gencode.v19.annotation_filtered_transcript_appris_final.txt` |
| Integrated disease table | `disease/g_d_integrated_basic_desc_added2_hpo_removed.txt` |
| HGNC identifiers and aliases | `ontology/hgnc_complete_set.txt` |

**Exit 3 means the analysis was skipped.** Supply the original interval and annotation paths, or install the dependency named in `original.log`, then rerun into a fresh directory. The runtime requires Linux, Python with pandas, GIGGLE, bgzip, GNU sort and cat. The installation below reproduces the tested software versions. Environments with restricted software installation can retain the skip and its recorded reason.

**Exit 2 means a failure or original no-result condition.** Read `WARNINGS.md`, `original.log` and `upstream.log` where available. Empty gene overlap and empty disease overlap are genuine failures in the upstream program. Their original error messages identify which stage found no results. Check the assembly, supplied windows and reference coverage, then use a new output directory if rerunning. The output path must be fresh.

The data and source code have separate terms. The bundled overlap module carries MRC-IEU’s MIT license. Rebuilding its OMIM-backed reference requires registered personal OMIM access. Supply a permitted private reference and keep licensed output descriptions under the applicable source terms. [Software license](https://github.com/MRCIEU/mendelvar_standalone/blob/3b06b9f957d319f6cf4cfdc8de13a505951e0de2/LICENSE) · [OMIM access from its authors](https://academic.oup.com/nar/article/47/D1/D1038/5184722)

## Recreate the original runtime

The tested environment used Python 3.11.18, pandas 1.5.3 and bgzip 1.25. The two GIGGLE revisions examined both advertise version 0.6.3. Revision `6dbcf91793cc830dab2aa4b4c804de4c546887fc` from June 2020 ran the original pipeline. Revision `215bf202d8e766c40f49faaf7f18dc19226a6d63` rejected its index layout with the diagnostic `Input and output directories must have the same parent.` Use the verified revision for this run. The paper’s exact historical installed GIGGLE revision is unreported. [Verified 2020 GIGGLE source](https://github.com/ryanlayer/giggle/tree/6dbcf91793cc830dab2aa4b4c804de4c546887fc) · [Exact public package lock](UPSTREAM-ENVIRONMENT.lock)

From the project checkout, select a fresh private Linux x86_64 `work` directory. This build uses micromamba, curl, tar, system autoconf/automake, and the compiler in the lock.

```sh
micromamba create --yes -p "$work/env" --file docs/literature/mendelvar/UPSTREAM-ENVIRONMENT.lock
curl -fL https://codeload.github.com/ryanlayer/giggle/tar.gz/6dbcf91793cc830dab2aa4b4c804de4c546887fc -o "$work/giggle-2020.tar.gz"
printf '%s  %s\n' 7ca159b6fd57527a9bb2ac0d8176040a0ba47ec2c6d6392eda73b3aef612dc2a "$work/giggle-2020.tar.gz" | sha256sum -c -
mkdir "$work/giggle-2020"
tar -xf "$work/giggle-2020.tar.gz" -C "$work/giggle-2020" --strip-components=1
export PATH="$work/env/bin:$PATH" LIBRARY_PATH="$work/env/lib" LD_LIBRARY_PATH="$work/env/lib"
export CPPFLAGS="-I$work/env/include" LDFLAGS="-L$work/env/lib"
export CFLAGS="-O2 -fcommon -D_FILE_OFFSET_BITS=64 -DBLOCK_STORE"
export CC="$work/env/bin/x86_64-conda-linux-gnu-cc"
(cd "$work/giggle-2020/lib/htslib" && autoreconf --install && ./configure --host=x86_64-pc-linux-gnu --build=x86_64-pc-linux-gnu --disable-bz2 --disable-lzma --enable-libcurl && make --no-print-directory -j2 libhts.a)
mkdir -p "$work/giggle-2020/obj" "$work/giggle-2020/bin"
make --no-print-directory -C "$work/giggle-2020/src" -j2 CC="$CC" CFLAGS="$CFLAGS" ../bin/giggle
export PATH="$work/giggle-2020/bin:$PATH"
```

## Observed scientific scope

The packaged tool matched all 20 original fields row by row across 3,139 Yap study disease records, 981 P120 records and 14 records from the endpoint probe. Eight additional runs exercised missing dependencies or inputs, both original no-overlap conditions, malformed coordinates and an existing output directory. [Complete original and packaged comparisons](UPSTREAM-VALIDATION.json)

On the 350 independent P120 GRCh38 loci, the original program returned 981 disease records, representing 381 distinct locus–HGNC pairs, 360 genes and 129 index loci within this bounded reference. The MendelVar result reported by Rand and colleagues draws on its own historical disease database and keyword filter. Its full 278-gene result is a separate benchmark. [Published study](https://doi.org/10.1038/s41588-025-02410-z)

The direct zero-extension Yap run produced 3,139 disease records. Of those, 3,131 agree with the historical archive across all 20 fields. The archive has 56 additional records from 22 gene–locus pairs whose published coordinates are disjoint by 277–9,899 bases. The current source has eight additional records for six pairs across two low-coordinate loci, where the published preprocessing code clamps negative window starts to 1. The archive records zero transcript extension. The exact historical reference files behind it remain unavailable in this sample. [Bristol results archive](https://mendelvar.mrcieu.ac.uk/static/inrich_sample_yap2018.zip) · [Original interval preprocessing](https://github.com/MRCIEU/mendelvar_standalone/blob/3b06b9f957d319f6cf4cfdc8de13a505951e0de2/user_input/check_user_input.py#L131-L146)

## Recovery and control inputs

The Bristol sample ZIP supplies the authors’ baldness GWAS index file, logged parameters and disease overlap records. The separately downloadable GRCh38 position file has 617 nonempty input rows and one trailing empty record. The source log specifies ±500,000-base query windows and zero gene extensions. The private control preparation reconstructs the 858 observed gene coordinates and 2,134 distinct disease records visible in the archive. It does not recover historical annotations for genes outside that subset. [Original sample input](https://mendelvar.mrcieu.ac.uk/static/yap2018_baldness_grch38.tsv) · [Original sample output ZIP](https://mendelvar.mrcieu.ac.uk/static/inrich_sample_yap2018.zip)

```sh
curl -fL https://mendelvar.mrcieu.ac.uk/static/inrich_sample_yap2018.zip -o "$work/yap2018.zip"
printf '%s  %s\n' df3164472e0f2913489770f612767d943ddbe6097a77a5c44abda304e6202a1d "$work/yap2018.zip" | sha256sum -c -
python3 tools/literature/mendelvar/upstream_controls.py "$work/yap2018.zip" "$work/yap-projection" --thyroid "$work/ST7-grch38.tsv"
```

Restore the 350 P120 index positions from the authors’ Supplementary Table 7 (GRCh38, 319 direct GWAS loci plus 31 TSH-derived loci). Use the study importer’s five-column export with header `ID, chrom, position, source, build` in tab-separated format. A second, independent source invocation uses `upstream_direct.py`. Create the three original outputs in fresh paths named `direct-2020-yap`, `direct-2020-thyroid` and `direct-2020-boundary`, the three packaged outputs under `packaged/{yap,thyroid,boundary}`, then run `upstream_compare.py "$work/yap-expected.tsv" "$work" "$work/packaged"`. [Rand et al.](https://doi.org/10.1038/s41588-025-02410-z) · [Original supplement](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12695664/supplementaryFiles)
