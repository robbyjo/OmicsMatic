# DEPICT gene-set, tissue and cell-type enrichment

Run the original DEPICT v1 rel194 Java model on Linux using prepared human GWAS loci and a matching background. The gene-set command uses the full release matrix of 10,968 reconstituted sets. The tissue command uses all 209 MeSH tissue and cell-type terms. Both use 500 null draws and 50 FDR repetitions. [Original method](https://doi.org/10.1038/ncomms6890) · [Authors' software](https://github.com/perslab/DEPICT)

## Commands

```sh
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.DepictToolsCli --gene-sets RELEASE LOCI.tsv MATCHED_BACKGROUND THREADS NEW_OUTPUT
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.DepictToolsCli --tissues RELEASE LOCI.tsv MATCHED_BACKGROUND THREADS NEW_OUTPUT
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.DepictToolsCli --verify SAVED_OUTPUT
```

Supply the seven-column locus file produced by DEPICT and the background directory for the same number of loci, clumping settings, reference collection and ancestry. The original locus constructor, LD clumping and background generation are prerequisites when starting from raw GWAS summary statistics. The adapter captures the locus table and background files, verifies the release files and runs the original JAR. Allow a 16,000 MB Java heap plus memory for the operating system. Choose a worker count permitted on the execution host.

**Warnings and required actions**

| Outcome | What to do |
|---|---|
| Exit 3, prerequisite unavailable | Skip the dependent enrichment. Supply the permitted Linux runtime, release files and prepared inputs, then retry in a new output directory. |
| Exit 2, failed fit or verification | Read `FAILURE.json`, `stdout.txt` and `stderr.txt`. Correct the reported input, capacity, provider or integrity problem. Use a new output directory. |
| Exit 0, completed fit | Require `COMPLETED.json` and run `--verify` before using the table. The worker samples random background loci without an exposed seed. Fresh P values and FDR bands can differ. The provider rounds its printed nominal P values. |

The original release contains 495 of 500 numbered background files for its 49-locus LDL example. IDs 57, 69, 71, 171 and 182 are absent. The original driver accepts at least 90% availability. Preserve the observed files and their identities. Biological interpretation requires a background appropriate for the supplied GWAS.

**FDR calls varied between runs.** The direct original and packaged public LDL controls agreed on all 10,968 gene-set identities, annotations and reported gene scores. The direct run assigned 66 sets to the <1% FDR band, and the packaged run assigned zero. Across all bands, 10,775 sets kept the same classification. For tissue enrichment, 197 of 209 terms kept the same band. Retain the specific run used for reporting and examine the stability of conclusions that depend on a threshold. [Observed comparisons and checks](literature/depict-rel194/QUALIFICATION.json)

## Preparing or restoring the release

Download the authors' archive, then prepare the release in a new private directory. The preparation script checks the complete 8,849,063,455-byte input against SHA-256 `bd8794d1af98e4b4fa9b627167510fe7b098c14c71d1463e4f7d85aa36436040`. It selects the unmodified provider and its enrichment resources. The original Java dependencies remain private. [Author download instructions](https://github.com/perslab/DEPICT/blob/102029d7a68a/README.md) · [Release 194 archive](https://drive.google.com/file/d/0B3TrbUOwncN-NG9nTFdDbC1rNXc/view?resourcekey=0-Jts51YpkcZcGpvsOP29Kfw)

```sh
python3 tools/literature/depict/prepare_release.py DEPICT_v1_rel194.tar.gz /work/depict194
```

For the paper-independent LDL control, run the tissue model from the packaged JAR's directory. The same inputs support `--gene-sets` with a separate output directory.

```sh
release=/work/depict194
loci="$release/example/ldl_teslovich_nature2010_loci.txt"
background="$release/data/backgrounds/nloci49_nperm500_kb500_rsq0.1_mhc25000000-35000000_colld0.5-collection-1000genomespilot-depict-150429"
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.DepictToolsCli --tissues "$release" "$loci" "$background" 4 /work/ldl-tissues
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.DepictToolsCli --verify /work/ldl-tissues
```

The approved GCS bundle contains 510 reference files. Restore the generation in the receipt, verify its SHA-256, and check every extracted file against the included `reference-manifest.json`. The bundle preserves the release's relative `data/` paths. [GCS generation, hashes and restore instructions](literature/depict-rel194/REFERENCE-GCS.json)

For the retained private Linux runtime, first make sure the `data/` directory is absent. Run the following in a fresh working directory with sufficient space. Copy the verified `data/` tree beside the runtime's `src/` directory.

```sh
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/depict-v1-rel194/enrichment-ldl49-v1/references.tar.gz#1796225319899157' references.tar.gz
echo '8262cfdb8ec9166bdaf8cff3749576beb9ee816f41d2c67354d9278399ce5042  references.tar.gz' | sha256sum --check
mkdir restored && tar -xzf references.tar.gz -C restored
cd restored
python3 -c 'import json; m=json.load(open("reference-manifest.json")); print("\n".join(r["sha256"]+"  "+n for n,r in m["files"].items()))' | sha256sum --check --quiet
```

**Other locus counts and the GTEx profile.** Release 194 names 509 background directories. Two, for 7 and 757 loci, contain no prepared permutation tables. Six more contain fewer than the 450 required by the released configuration. Check the actual files for your locus count before fitting. The release also contains three absolute links to GTEx pilot files on the authors' filesystem. Supply the coexpression matrix, expression table and mapping table separately for workflows that require them. The validated 209-term MeSH workflow uses the included GPL570 files.

The additional GCS bundle holds 249,225 reference files, including prepared backgrounds for 506 other locus counts, null GWAS, genotype panels and the LD collection. To recover these data, copy generation `1796229264130548` using the versioned URI in the receipt, verify the bundle SHA-256, then check every extracted file against `reference-members.tsv`. The receipt lists the eight underfilled or empty directories and identifies the three external GTEx links. [Additional reference generation and member verification](literature/depict-rel194/ADDITIONAL-REFERENCE-GCS.json)

## How the papers used DEPICT

| Paper | Reviewed role |
|---|---|
| P035, psychiatric disorders | The stratified Genomic SEM analysis reused tissue-specific expression annotations derived from DEPICT and GTEx. The article describes annotation reuse. [Paper](https://doi.org/10.1038/s41586-025-09820-3) |
| P074, aortic stenosis | The authors used DEPICT v1 for gene-set enrichment and applied a nominal P threshold of 0.05 / 10,968. Their subsequent Jaccard similarity and affinity propagation used a separate R workflow. The release number is unreported. [Paper](https://doi.org/10.1038/s41588-025-02417-6) |
| P162, Hashimoto thyroiditis | The authors named release 194 for tissue and cell-type enrichment alongside MAGMA. Their individual GWAS preparation and enrichment results remain outside the software control. [Paper](https://doi.org/10.1038/s41588-026-02704-w) |

The saved article review records the primary paragraph locations, version evidence and annotation provenance for all three papers. [Source review](literature/depict-rel194/SOURCE-ROLES.json)
