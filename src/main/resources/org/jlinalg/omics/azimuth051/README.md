# Original Azimuth RNA workflow

Successful installation and an independent Java score primitive do not alone
qualify Azimuth or reproduce a paper. Qualification is limited to the complete
controls and source profiles recorded in `docs/azimuth-tools.md`. Only a complete
outer result plus successful identical-JAR verification admits a scoped result.
Setup and individual component commands earn no independent catalog credit.
Use this standalone entry point; the common root dispatcher does not expose it.
No release or development literature Pages publication is implied.

```
java -cp omicsmatic.jar org.jlinalg.cli.AzimuthToolsCli --export-preparation NEW
java -cp omicsmatic.jar org.jlinalg.cli.AzimuthToolsCli --request request.json --python /usr/bin/python3.12 --out NEW
java -cp omicsmatic.jar org.jlinalg.cli.AzimuthToolsCli --verify SAVED
java -cp omicsmatic.jar org.jlinalg.cli.AzimuthToolsCli --replay-original SAVED --python /usr/bin/python3.12 --out NEW
```

Execution requires an existing permitted native Linux x86_64 host. Keep local
WSL disabled. Windows supports saved Java verification and setup export.
Analysis never installs software. The original method unconditionally reads
`https://seurat.nygenome.org/azimuth/references/homologs.rds`; explicitly permit
that capability with `allow_reference_network:true`. Its locked before/after
reads are integrity checks, not authentication of the intervening wire read.
No original namespace, function, hard-coded URL or edition is patched.

A complete trusted dgCMatrix count RDS with literal gene/cell names, or a complete
trusted Seurat RDS with exactly one RNA `counts` layer, is required. Every input
cell and the complete released reference are retained. The original
Seurat constructor is an explicit input profile: it changes underscores/pipes
in feature names to dashes. Capture every supplied and constructed gene name,
check every count/CSC slot unchanged and preserve the original warning. No
custom alias repair, row merging, cell filtering or identifier deduplication
occurs. Trusted Seurat objects bypass this constructor. The original
ConvertGeneNames stage can change gene populations; both count matrices and
axes are exported. Java checks all exported scores/projections, source class
order, first maximum, missing label weight and population closure. It does not
fit anchors, SCT, homology or UMAP. The anchor-to-reference binding is not
returned by the original method and is not invented. Class labels and sanitized
score-assay feature names remain separate. Zero scores still choose the first
class under the original rule; review confidence before biological inference.

Example request (replace every path; use NEW disjoint outputs):

```json
{
  "runtime": "/private/azimuth051",
  "runtime_binding": "/private/azimuth051/metadata/BOUND-RUNTIME.json",
  "query_rds": "/inputs/complete-counts.rds",
  "reference_dir": "/references/pbmc",
  "homolog_table_rds": "/references/homologs.rds",
  "input_profile": "counts-dgC-original-constructor",
  "random_seed": 20261202,
  "allow_reference_network": true,
  "limits": {"memory_gib": 64, "wall_seconds": 86400, "workspace_gib": 128, "file_gib": 32, "cpus": 2}
}
```

The private prepared provider uses R4.6.2, Azimuth0.5.1 at
ad5929686e005ae91d8452187a3a1d8c0563fdd5 and Seurat6.0.1 from the
2026-12-01 Posit CRAN snapshot, Bioconductor3.23, and GSL2.8. This is an explicit
new-analysis profile, not an author version inference. Original GPL source
dependencies: presto b5df6ee6097eb62522f2e557aa93ac21bab2d05f,
SeuratData3e51f44303069b64f5dc4d68e6a3d4a343f55c39,
SeuratDisk877d4e18ab38c686f5db54f8cd290274ccdbe295.

Setup export contains source helpers, not a turnkey installer or a runtime
payload. Separately create a NEW private root with `library`, `package-cache`,
`source-cache`, `source-descriptions` and `metadata`. Download the four pinned
GitHub archives, save each original DESCRIPTION under source-descriptions and
save archive bytes/SHA256/URL/commit in metadata/GITHUB-SOURCE-LOCKS.json.
Prepare unmodified GNU GSL2.8 privately using configure with
`--prefix=ROOT/native/gsl-2.8`, make, make check and make install; save its archive
URL/size/SHA256 in metadata/GSL-SOURCE-LOCK.json. Put that private bin directory
on PATH and lib directory on LD_LIBRARY_PATH. Use two package builders,
MAKEFLAGS=-j1, BLAS/OMP threads1 and nice15. Run the explicit
`prepare_runtime.R ROOT ALLOW_INSTALL_AND_DOWNLOAD` only after emitting and
reviewing the installation/resource plan. `resume_runtime.R` is the documented
continuation of the retained missing-GSL setup failure, not an automatic
version fallback. The original four archives are installed into the private
library; shared R libraries remain read-only dependencies.

After complete original namespace setup:

```
python3 -B bind_runtime.py --runtime ROOT --rscript /usr/bin/Rscript --out NEW_BINDING.json
```

This hashes effective original provider/library roots and loaded system
libraries and checks their complete inventories before and after mapping.
Binding adds no scientific credit. Do not refresh a binding while an analysis
uses it. No installed runtime payload is exported to GitHub or GCS.

`REFERENCES.json` selects full PBMC/liver1.0.0 Zenodo reference pairs, original
homology data, full PBMCsca3.0.0 and the complete pre-QC liver RNA count source.
The selected liver matrix has272867 cells,32738 genes and351710660 stored
entries. `prepare_queries.R` prepares whole published controls without the
author demo's QC or50000-cell sampling. It checks every literal axis; no
identifier repair occurs. Do not confuse these software controls with a paper
cohort or a validated study design. Original ADT inputs are outside this RNA
profile. Reusable references belong in the authorized GCS prefix with exact
generations/full SHA256/MD5/CRC readback before local retirement. Snapshot
marker panels remain a separate source role; no historical panel release is
inferred from the current portal.

Offline marker preparation and exact Java membership:

```
python3 -B marker_snapshot.py --source LOCKED_HTML_DIRECTORY --out NEW_PANEL
java -cp omicsmatic.jar org.jlinalg.cli.AzimuthMarkersCli --panel NEW_PANEL/markers.tsv --genes UNIQUE_GENES.txt --reference human_pbmc --level celltype.l2 --out NEW_RESULT
java -cp omicsmatic.jar org.jlinalg.cli.AzimuthMarkersCli --verify NEW_RESULT
```

The locked two-page snapshot contains125 classes/1246 marker rows across five
levels. Original PBMC L3 lists for B memory kappa, B naive kappa and CD8 TEM_1
contain9,9,8 markers; preserve these shorter lists. PBMC L2 contains300 ranked
rows/215 unique genes. Matching uses literal case-sensitive gene identifiers,
preserves nonmatches and repeats across source classes, and performs no
enrichment test or identifier correction. Source spelling, displayed headings,
class order and original ontology links are retained. That unique-gene count
does not establish identity with P213's historical panel. All source pages and
the reproducible extracted reference belong in the authorized GCS storage.

**Warnings and required actions:** missing/forbidden exact prerequisites or
network capability mean **SKIP3/exit3**, dependent analysis skipped. Invalid
data, changed identity, process, capacity or numerical failure means
**FAIL2/exit2**, no completed prefix. Read outer WARNINGS.md/FAILURE.json,
worker.stderr, session/original.stderr and all original warnings. Only the
outer COMPLETED.json plus successful identical-JAR verification admits the
scoped result. Preserve every source warning and nonfinite value; unexpected
nonfinite final scores/projections withhold completion. Resolve the stated
cause using NEW paths and whole-cohort resources. Never remove cells, repair
values, reduce reference dimensions or silently change provider versions to
pass. Replay compares every exported numeric entry/axis/label; source RDS
timestamps and serialized runtime pointers are retained but not compared as
scientific values. Retain the producing JAR with actual study outputs.

P123 reports reference-informed manual PBMC annotation; P187 liver annotation
transfer; P213 PBMC L1/L2 mapping and L2 marker-panel use. None establishes an
Azimuth edition or reference release. P213's Seurat4.4.0 remains separate.
Author QC, manual review, label merging, rare-cell exclusions, proportion and
marker-overlap tests, complete upstream functionality and biological
reproduction remain open.
