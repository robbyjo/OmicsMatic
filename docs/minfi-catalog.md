# minfi whole-cohort preprocessing and paper roles

The scoped minfi1.40 workflow adds one upstream family and three primary source-role
reviews after qualification. The frozen catalog then contains250 papers,
456 labels,495 providers,2751 observations,208 scoped families (38 native,
170 upstream),2100 reviewed uses,651 pending uses and229 missing labels.
Every2097 preceding review and all unrelated providers/uses are retained.
This is no whole-package or biological reproduction claim.

Use the standalone `org.jlinalg.cli.MinfiToolsCli` entry point and
[preprocessing guide](minfi-preprocessing.md). The
[qualification](literature/minfi140-runtime-validation/QUALIFICATION.json)
records24 original jobs,12 whole-cohort fresh replay pairs,628503570 scanned
assay cells and132308334 native accessor comparisons. All six450K arrays and
all threeEPIC arrays were included. Original EPIC genomic profiles output865859
probes from866836 raw probes through source mapping; those counts remain explicit.
The actual Windows/Linux producing development JAR is245707616 bytes,
SHAbb803103b13965660e0c9e6e1c6fecbd70a52c580b85af9041607f29681d82bb.
This development artifact is no release. Native Java audits source accessors,
axes and complete marker populations; it does not independently refit normalization
or decode raw IDAT probe mapping.

**Warnings and required actions:** original embedded-NUL IDAT and inferred-sex
warnings remain visible. Review the original warnings and per-assay NA/NaN/Inf
counts before inference; no source value is repaired. Upstream warns that
preprocessQuantile has only been tested with preprocessRaw. The explicit
Noob-to-quantile chain passed execution/replay but this does not validate its
statistical suitability or establish the unreported P086 chain. Review method
choice before use. The original threaded dependency failed; use the explicitly
qualified supported serial build of unchanged preprocessCore1.56.0, retaining
the failure record. Historical build flags are not inferred.

Missing/forbidden/unsupported prerequisites are SKIP3/exit3: skip dependent
analysis and separately supply the exact allowed Linux Docker/Python3.12 runtime,
or retain the skip. Invalid data, integrity, process, numerical or whole-cohort
capacity failures are FAIL2/exit2, with no completed prefix. Read outer
WARNINGS.md/FAILURE.json, ORIGINAL-WARNINGS.txt and original stderr; correct the
cause using NEW paths. Portable verification needs the identical producing JAR.
Keep local WSL disabled. Cell Ranger/ARC remain excluded; MaxQuant remains
skipped/pending. The development literature pages remain unpublished.

[P086](https://doi.org/10.1038/s41588-025-02419-4) reports minfi1.40.0/Noob
for its human reference. Its later quantile function/options and confounding-CpG
list are unreported. Cohort selection, exclusions, variability ranking and
cross-species mapping remain separate author-recipe steps.

[P173](https://doi.org/10.1016/j.ajhg.2024.11.012) reports450K background/control
normalization and separate EPIC intensity/detection and whole-cohort quantile
roles. Its minfi edition/functions/options are unreported. The reported HELIOS
detection rule is p<0.02 and exclusion at probe call rates<95%; ethnic subgroups
were not normalized separately. Author-specific full QC remains separate.

[P185](https://doi.org/10.1016/j.ajhg.2024.10.017) compares quantile and functional
normalization and selects functional normalization. Its edition, exact arguments
and control-PC choice are unreported. Preserve the literal low-detection-P removal
p<0.001 without reversing it. Other probe/sample exclusions and biological
interpretation remain separate. P092's minfi method citation supports the
separately named bumphunter1.36 matchGenes operation, earning no minfi use.

The [complete250-XML census](literature/minfi140-source-audit/SOURCE-REVIEW.json)
checks every frozen XML identity, four primary method paragraphs, four remaining
bibliographic text contexts and two bibliographic attributes. No label, provider,
observation or native/helper family is added by reviewing these three uses.
