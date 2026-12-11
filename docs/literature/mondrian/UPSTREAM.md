# Run the original Mondrian workflows

Mondrian v0.0.93 supplies two WDL 1.0 entry points for human single-cell whole-genome sequencing. The alignment workflow takes paired FASTQs and per-cell metadata. The breakpoint workflow starts with one tumour and one normal BAM, runs DeStruct jointly, applies the control-library somatic filter, computes cell-level support, builds an indexed VCF and records the output metadata. P011 describes Mondrian running within Isabl, followed by breakpoint analyses. The paper does not specify the exact WDL release. [P011 Methods](https://doi.org/10.1038/s41586-026-11048-8) · [Mondrian release](https://github.com/mondrian-scwgs/mondrian/tree/ee04cc070212faea9ea6b7b3f83cfa97bf7b66cb)

## Install or restore

Use Java, Cromwell 66, the WDL bundle and a backend that can run the software in the authors’ images. The two top-level release files import 12 distinct WDL files from the official ZIP. The full alignment dependency tree contains nine files and the breakpoint tree contains five. The restore command verifies the official ZIP, the entry points, each recursively imported WDL file and the GPL-3.0 license. The upstream quick start specifies Cromwell 66. Its JAR SHA-256 is `1040a08ec56e21af93f07ae28de7435846285fd97f8233e74d5d155e573f95ee`. [WDL source hashes](WDL-SOURCES.json) · [Cromwell 66 release](https://github.com/broadinstitute/cromwell/releases/tag/66) · [Author setup guide](https://github.com/mondrian-scwgs/mondrian/blob/ee04cc070212faea9ea6b7b3f83cfa97bf7b66cb/docs/quickstart/README.md)

```sh
python3 tools/literature/mondrian/restore_wdls.py --out mondrian-source
```

| Workflow | Qualified public image | Image digest |
|---|---|---|
| Breakpoint | `quay.io/mondrianscwgs/breakpoint_calling:v0.1.6` | `sha256:7af3525a764e25b36e6378cffd940b398f7f8b3286271b2437feb5a3f96f7cff` |
| Alignment | `quay.io/mondrianscwgs/alignment:v0.0.93` | `sha256:aa737da0940a8987ecc0440b465905b7d447d4119263b45a33df2017fc68cfba` |

The DeStruct image reports DeStruct 0.4.22+3.gfb57c62, Pypeliner 0.5.18 and MondrianUtils 0.1.6. Its bundled Blossom V library has separate noncommercial research terms. Supply an installation appropriate for your use. The two aligned BAMs, their indexes, sample name, metadata and 16 required reference files appear in the original release’s JSON test definition. Include both BAM index fields when adapting the quick-start example. Five BWA indexes and the two BAM indexes are required by input types. The joint DeStruct task reads the FASTA, FAI, GTF, Bowtie indexes, DGV and satellite-region files alongside the two BAMs. [Original input definition](https://github.com/mondrian-scwgs/mondrian/blob/ee04cc070212faea9ea6b7b3f83cfa97bf7b66cb/tests/breakpoint_calling_destruct.json) · [Original task WDL](https://github.com/mondrian-scwgs/mondrian_tasks/blob/fd483ac603a1a001cca8bf8be4d66ac2e9e2c962/mondrian_tasks/breakpoint_calling/destruct.wdl) · [Blossom V terms](https://github.com/amcpherson/blossomv/blob/v2.04_r4/LICENSE)

The task checkout inside the original imports ZIP and the current public task release have different Git commit identities. Their entire source tree is identical, including all 11 task files used by the two workflows. [Archived and public revisions with source hashes](IMPORTS-PROVENANCE.json)

## Unprivileged Linux backend

Cromwell can use the authors’ documented Docker or Singularity backends. The included PRoot configuration supports a host that permits userspace process tracing. Install PRoot and unpack the pinned OCI images with a tool such as `umoci unpack --rootless`. The verification used PRoot 5.1.0 and umoci 0.4.7. Obtain each image’s original OCI *image configuration blob* containing `config.Env`, and make an image map with the exact pinned repository names from the WDL input JSON. The config generator checks that each named root filesystem and image configuration exists. Use trusted WDL inputs with this local backend. [PRoot](https://proot-me.github.io/) · [umoci](https://umo.ci/) · [Backend configuration helper](../../../tools/literature/mondrian/proot_backend.py)

```json
{
  "quay.io/mondrianscwgs/breakpoint_calling@sha256:7af3525a764e25b36e6378cffd940b398f7f8b3286271b2437feb5a3f96f7cff": {
    "rootfs": "/analysis/images/breakpoint/rootfs",
    "config": "/analysis/images/breakpoint-image-config.json"
  }
}
```

```sh
python3 tools/literature/mondrian/proot_backend.py configure \
  --images images.json --proot /usr/bin/proot --out author-images.conf
```

Set the entry’s `docker_image` input to the exact key in this map. The public alignment control reached Picard’s insert-size metrics stage under PRoot, where the image’s R process exited 139. Use the verified host-native alignment backend for that control, including its system CA bundle for TSS enrichment. Executors mount the localized Cromwell call directory in the image, preserve its configured tool path and run the generated task shell. Set `--host-lib` only when your host PRoot installation needs its own shared-library directory. The local backend permits two concurrent tasks. CPU and memory scheduling depend on the host. [Original local backend example](https://github.com/mondrian-scwgs/mondrian/blob/ee04cc070212faea9ea6b7b3f83cfa97bf7b66cb/docs/quickstart/README.md) · [Successful alignment control](PAPERS.md#original-alignment-control) · [Alignment measurements](ALIGNMENT-CONTROL.json) · [Configure the alignment backend](../../../tools/literature/mondrian/configure_alignment_host.py)

## Execute the selected workflow

```sh
java -jar omicsmatic.jar mondrian run --workflow breakpoint \
  --source-dir mondrian-source --cromwell cromwell-66.jar \
  --backend-config author-images.conf --inputs joint-inputs.json --out joint-result
```

Use `--workflow alignment` with the alignment inputs. Read `products/outputs.json` to locate each delivered product relative to the products directory. The breakpoint entry point returns a somatic breakpoint table, somatic per-library table, full unfiltered read-support table, compressed VCF, tabix index and output-metadata YAML. It also generates the cell-count table and schema inside Cromwell. The original entry point exposes their names through the metadata YAML. The Java runner normally removes transient engine files after copying the six returned products. [Original entry point and declared outputs](https://github.com/mondrian-scwgs/mondrian/blob/ee04cc070212faea9ea6b7b3f83cfa97bf7b66cb/mondrian/breakpoint_calling_destruct.wdl)

For the qualified host-native breakpoint route, supply the unpacked, digest-verified original image and use the printed `host.conf` as the backend configuration. This creates small interpreter launchers for image scripts with fixed installation prefixes and configures Cromwell to run tasks at host-localized paths. DeStruct, Pypeliner, the C++ and Perl tools, and MondrianUtils still come from that image. The backend applies to the breakpoint workflow only. [Portable host-backend setup](../../../tools/literature/mondrian/host_breakpoint_backend.py)

```sh
python3 tools/literature/mondrian/host_breakpoint_backend.py \
  --rootfs /analysis/images/breakpoint/rootfs --out host-breakpoint
```

**Skipped analysis (exit 3).** Read the run warnings, restore the named input or install an available compatible runtime, then rerun with a fresh output directory. If installation is unavailable, preserve the skip record.

**Failed analysis (exit 2).** Read the Cromwell and task diagnostics. Check the original input types, declared output files, image and backend compatibility. The per-task standard error and exit status identify the failed tool when the engine starts it.

## Scientific control

The authors’ two-BAM quick-start fixture contains 99,995 mapped tumour reads and 19,995 mapped normal reads. Both BAM dictionaries cover chromosomes 20, 21 and 22. All mapped reads in the starting BAMs are on chromosome 20. The fixture includes deposited joint breakpoint, library and read tables. A separate expected-results archive contains 216 somatic calls for comparison. The fixture read comments resemble simulator output. It qualifies the public software control, and the [P011 study analysis](../destruct/PAPERS.md) covers the actual study data separately. [Original two-BAM fixture](https://mondriantestdata.s3.amazonaws.com/breakpoint_calling_testdata.tar.gz) · [Authors’ expected results](https://mondriantestdata.s3.amazonaws.com/result_reference.tar.gz) · [Reference and input validation](../destruct/ORIGINAL.md)

Replaying the original somatic filter directly on the deposited joint tables reproduced all 216 published oriented breakpoint pairs. Only three floating-point score columns differed, by at most 7.11 × 10⁻¹⁵. The original VCF conversion emitted 350 records for those events. Independent queries through the generated tabix index returned 264 records on chromosome 20, 86 on chromosome 21 and zero on chromosome 22. This check starts from deposited caller tables and isolates the downstream processing steps.

### Packaged BAM-to-breakpoint results

The packaged command completed all five original WDL tasks on the two BAMs. DeStruct ran 600 internal jobs, including clustering and prediction for each of 277 chromosome partitions. From Cromwell’s recorded start to completion the workflow took 24 min 29 s. Call caching was disabled. All six portable output copies matched their physical Cromwell outputs byte for byte. [Packaged original workflow receipt](UPSTREAM-VALIDATION.json)

| Stage | Independent comparison |
|---|---|
| Joint DeStruct calls | All 313 oriented breakpoints matched the deposited joint output. Three floating-point score columns showed differences. The 314 per-library rows were byte-identical. All 8,152 supporting read IDs, sequences, qualities and exclusion flags matched in source order. The original image appended the cell barcode to 8,120 tumour read comments. |
| Somatic calls and VCF | All 216 somatic calls matched the authors’ expected results in one byte-identical 151,143-byte file. The compressed VCF and its index matched an independent original conversion byte for byte. Each of the 350 indexed records agreed with sequential reading. |
| Cellular read support | Of 8,152 original read-end rows, 396 were filtered. A further 20 passing rows had no cell identifier. Deduplication of 7,736 tagged rows yielded 3,868 supporting reads across 313 prediction–cell groups for the fixture cell, SA123. Native Java, the original Mondrian cell file and an independent set counter agreed on all 313 groups in source order. |

The standard output manifest exposes the six top-level files. Qualification configured a separate temporary Cromwell execution root to inspect the raw call tables, split the results by original WDL task and verify the internal cell table. A second direct Cromwell run used PRoot with the same image. All four sampled FASTQs, both BAM statistics files, the complete normal calibration and the first 32 MiB of tumour scoring output matched the host-backed packaged run. The duplicate PRoot run was stopped after starting 69 caller jobs once the packaged workflow and independent result comparisons passed. [Output hashes, exact raw differences, status controls and partial-run record](UPSTREAM-VALIDATION.json)
