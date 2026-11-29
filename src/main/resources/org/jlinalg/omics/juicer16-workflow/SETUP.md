# Juicer CPU1.6 setup and required actions

**Missing or forbidden prerequisite: SKIP3/exit3. Skip the dependent analysis.** If downloading/installing is not permitted on the operating environment, retain the warning and stop this analysis. Do not substitute another edition, edit source, remove an unrelated CUDA installation, subset inputs or refresh saved hashes.

This asset export performs no installation or analysis. It qualifies the complete unmodified CPU1.6 tree at revision `f866383d66f780d98de2c1267703b4d3473f6250`, original Juicer Tools1.19.02, Temurin8u514-b01, classic BWA0.7.17-r1188, a private en_US.UTF-8 locale and the named critical Linux x86_64 host files in LOCK.json. Another build or host needs its own complete-control qualification. A matching version banner alone is insufficient. Hashes check integrity; they do not attest execution history or establish a whole-host security guarantee.

The existing qualified workstation runtime is `/opt/omicsmatic-juicer16-runtime-20261129-1`, its locale is `/opt/omicsmatic-juicer16-locale-20261129-1`, and its unchanged BWA binary is `/opt/omicsmatic-wasp034-hornet-20261127-1/tools/bin/bwa`. These are required active runtimes; keep them. Never install into that prefix again or overwrite an old binding.

To bind the existing runtime, use an exported setup directory containing this file, LOCK.json and bind_runtime.py:

```sh
python3 bind_runtime.py \
  --runtime-home /opt/omicsmatic-juicer16-runtime-20261129-1 \
  --locale-home /opt/omicsmatic-juicer16-locale-20261129-1 \
  --bwa /opt/omicsmatic-wasp034-hornet-20261127-1/tools/bin/bwa \
  --out /absolute/path/NEW-juicer-binding
```

The binding must finish with `PASS_JUICER_RUNTIME_BINDING_ONLY`. Point `runtime_binding` in request-example.json to its runtime-binding.json. Keep all six version-probe logs beside that JSON. Binding does not run an analysis.

For permitted new installations, use **new isolated runtime and locale prefixes**, with the exact complete archives and layout below. Verify the byte sizes and SHA-256 values in LOCK.json before unpacking. Keep all upstream licenses and notices, including the complete Java archive's GPLv2, Classpath Exception and assembly notices. Do not redistribute private scientific inputs or substitute the current Juicebox application for the original Tools JAR.

* [Complete original Juicer source](https://codeload.github.com/aidenlab/juicer/tar.gz/f866383d66f780d98de2c1267703b4d3473f6250): 866584 bytes, SHA-256 `200711ae664298436502c92e81d7eba5829b82784e73c33d271d56d2dbef7b1b`.
* [Original Tools1.19.02 JAR](https://s3.amazonaws.com/hicfiles.tc4ga.com/public/juicer/juicer_tools_1.19.02.jar): 36139200 bytes, SHA-256 `6c39ff8c4b02d4b967ec5214b011b1584f1fed2725e1ff30d463d1a225ea8037`.
* [Complete Temurin8u514-b01 Linux x86_64 archive](https://github.com/adoptium/temurin8-binaries/releases/download/jdk8u514-b01/OpenJDK8U-jdk_x64_linux_hotspot_8u514b01.tar.gz): 103576533 bytes, SHA-256 `27eda854481d20806d918b30cdd417c6bed4fd15882e24f3595dc8ae7fb5d095`.
* Reuse the exact qualified classic BWA binary identified in LOCK.json. Its original source revision is `9f26bfcc7780753129b60717ecab0ebba6f04b7c` (BWA0.7.17). An arbitrary local rebuild, BWA-MEM2, or another binary with the same banner needs a new qualification; do not update the lock to accept it.

The closed runtime layout is:

```text
RUNTIME/source/juicer-f866383d66f780d98de2c1267703b4d3473f6250/  complete source
RUNTIME/java8/jdk8u514-b01/                                     complete Java archive
RUNTIME/application/scripts/                                  exact copy of original CPU subtree
RUNTIME/application/scripts/common/juicer_tools.jar             exact original Tools JAR
RUNTIME/application/scripts/juicer_tools -> common/juicer_tools
RUNTIME/application/scripts/juicer_tools.jar -> common/juicer_tools.jar
RUNTIME/bin/java -> RUNTIME/java8/jdk8u514-b01/bin/java           absolute deployment link
RUNTIME/bin/bwa -> canonical exact qualified BWA binary         absolute deployment link
LOCALE/en_US.UTF-8/                                             complete private locale
```

Use source-preserving archive extraction/copying and file modes. The binder checks all601 regular files, six links and the complete runtime directory population. It also checks all12 locale files and the113 critical host files. Generate a permitted private locale with `localedef --no-archive -i en_US -f UTF-8 LOCALE/en_US.UTF-8` in a new prefix; the bytes must match LOCK.json. Do not modify the system locale archive. The CPU profile requires `nvcc` absent from its original PATH; use a separate environment if the workstation has a CUDA toolkit there. Python3 runs the original restriction-site generator unchanged; its original escape-sequence SyntaxWarning is retained.

Choose the operation before the analysis. `FASTQ_TO_RAW_BP_MAPS` admits fully checked nonempty raw contact maps, as used in assembly workflows. `FASTQ_TO_NORMALIZED_BP_MAPS` additionally requires available original KR/VC/VC_SQRT/SCALE values on every active local grid. A raw result never certifies a failed normalization. Previous failed normalized attempts remain labelled and retained. Both operations run every original stage from BWA index and full paired FASTQs through source postprocessing; no early/stage-resume switch is exposed.

Declare every library and the whole FASTA/chromosome-size population. The original generator and this workflow support HindIII, DpnII and MboI. The CPU script has an NcoI ligation label but its bundled generator rejects NcoI; preserve that original source failure and skip a new NcoI request with SKIP3. No dictionary entry or substitute enzyme is inserted. Sau3AI/Arima/DNase and fragment maps need their separate complete-source contracts.

This qualified filename profile accepts unchanged `PREFIX_R1.fastq[.gz]` and `PREFIX_R2.fastq[.gz]`, with a distinct prefix per library and one compression convention. Reference filenames also need the original safe shell grammar. The source interprets restriction-site paths containing literal `none` as its no-fragment branch; this workflow skips such an output/genome path explicitly. Unsupported branches return SKIP3 without rewriting identifiers or silently dropping a requested operation. The reference must be plain FASTA for the original site generator.

Use Java21 for OmicsMatic. Its separate original Juicer subprocess uses the locked Java8. Set the OmicsMatic heap and explicit request capacities for **the entire** dataset; the raw-map audit retains complete sparse cell populations in memory. Capacity failures return FAIL2 with the complete attempt retained. Increase appropriate capacities/resources for a new run; never select a prefix or downsample to make this validation pass. The original CPU script sets `_JAVA_OPTIONS=-Xmx16384m`; that source behavior is preserved.

```sh
java -Xmx8g -jar /path/to/actual-omicsmatic.jar juicer-tools \
  --request /absolute/path/complete-request.json --out /absolute/path/NEW-analysis
```

**Check WARNINGS.md and analysis-status.json before using results.** Source exit0 alone is insufficient. Missing/all-NaN KR/VC/VC_SQRT/SCALE vectors on active grids prevent the normalized operation with FAIL2/exit2. In the explicit raw operation, those original fits remain FAIL2/unreportable, normalized views are not admitted, and dependent normalized analyses must be skipped; only independently checked nonempty raw maps can complete. A new raw analysis does not change the status or scope of an earlier failed normalized analysis. Raw original vectors, masks, expected curves and failed maps remain unchanged. Native checks do not refit normalization or independently prove convergence. Source Arrowhead can report a sparse map without domains. Default GPU HiCCUPS is explicitly SKIP3 in this CPU profile. Explicit CPU HiCCUPS and paper-specific SCALE Arrowhead/dump/Pearsons are pending separate qualifications; no paper-wide or biological QC result is implied.

For a completed bundle, retain the **identical actual producing JAR**, original runtimes and original inputs. The bundle keeps complete source outputs, logical links, process ledgers and native reports. Native verification on Windows/Linux uses the same producing JAR and a **new scratch directory**, and never reexecutes original Linux software:

```sh
java -Xmx8g -jar /path/to/actual-producing-omicsmatic.jar juicer-tools \
  --verify /path/to/analysis/bundle --scratch /path/to/NEW-verification
```

On any failure, preserve the full output tree, FAILURE.json, WARNINGS.md and every original log. Fix the named prerequisite or implementation cause, qualify changes using complete controls, and use a new output directory. An unavailable or nonreportable result remains labelled and retained.
