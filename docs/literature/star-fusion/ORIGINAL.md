# STAR-Fusion 1.10.1 and FusionInspector 2.6.0

`star-fusion original` runs the original STAR-Fusion Perl caller. With `--inspector`, STAR-Fusion invokes its bundled FusionInspector on the discovery candidates. The qualification used STAR 2.7.8a and the full March 2021 human GRCh37 GENCODE v19 CTAT library. The release archive embeds the matching submodules and publishes its example paired human cell-line reads. [STAR-Fusion 1.10.1 release](https://github.com/STAR-Fusion/STAR-Fusion/releases/tag/STAR-Fusion-v1.10.1) · [FusionInspector 2.6.0 source](https://github.com/FusionInspector/FusionInspector/tree/f8bb045adf188a0d9f800b5d6ee8df28e1027342) · [CTAT resources](https://data.broadinstitute.org/Trinity/CTAT_RESOURCE_LIB/__genome_libs_StarFv1.10/)

## Run from observed reads or existing junctions

Supply an empty output destination as a new path. The input genome library is the extracted `ctat_genome_lib_build_dir`, which contains the source FASTA, annotation databases and index. Paired FASTQ inputs must originate from the same observed library. The upstream `--max_sensitivity` preset modifies numerical thresholds internally. Check `caller.log` for the executed parameters.

```sh
java -jar omicsmatic-0.4.1.jar star-fusion original \
  --genome-lib "$CTAT" --left observed_1.fq.gz --right observed_2.fq.gz \
  --threads 2 --out run-discovery

java -jar omicsmatic-0.4.1.jar star-fusion original \
  --genome-lib "$CTAT" --junctions run-discovery/original/Chimeric.out.junction \
  --left observed_1.fq.gz --right observed_2.fq.gz --inspector validate \
  --threads 2 --out run-validation
```

For existing junctions, the complete STAR format-1 report must retain its last `# Nreads` line with a positive fragment total. Gzip input is supported. A junction-only discovery run can omit FASTQs. FusionInspector requires the matching reads. Its `validate` mode realigns all supplied reads against the human genome and candidate fusion contigs. Its `inspect` mode extracts implicated read names and realigns their observed reads at the candidates. The two modes have different alignment workloads. Use `--examine-coding-effect true` to request the upstream coding annotation and `star-fusion original --help` to see supported count, FFPM and alignment settings.

The wrapper preserves the caller tree below `original/`. Discovery produces `star-fusion.fusion_predictions.tsv` and `star-fusion.fusion_predictions.abridged.tsv`. Completed inspection produces `FusionInspector-{inspect,validate}/finspector.FusionInspector.fusions.tsv` and its abridged counterpart. `summary.tsv` gives the discovery count and separate inspection status and count. With zero discovery candidates, the qualified source exits gracefully before inspection. The wrapper records `no-input-candidates` and leaves the inspection count empty. A genuinely evaluated header-only pair of inspection tables records a count of zero. Source failure, missing output or mismatched extended/abridged counts are reported in the output status and diagnostics.

## Reproduce the environment

The install prefix defaults to `$HOME/.local/opt/omicsmatic/star-fusion/1.10.1`. On another installation pass the private launcher via `--star-fusion`. The launcher puts its own STAR binary and Python environment first and selects the private Perl modules. The qualification used Ubuntu, Perl 5.38.2, Python 3.12.3 and samtools 1.19.2. The original package archive SHA-256 is `536ffa2e40f9312c91945030407986dff64eb8061a2ab90ce3511cb6b56d5230`. Its release license is BSD-3-Clause. [Runtime and dependency versions](ORIGINAL-RUNTIME.json) · [Independent clean-prefix restoration](ORIGINAL-RESTORE.json)

Restore the two objects listed in the reference receipt with their exact `gcloud storage cp` argument vectors, then check their byte counts and SHA-256 values. Extract the CTAT tarball to a directory with room for the original index. For an upstream HTTP restore, the helper verifies Broad’s source MD5 against the whole CTAT archive. On an equivalent Ubuntu host the runtime helper installs into a new private prefix from the release bundle, static STAR archive, versioned Ubuntu Perl packages and pinned Python distributions. Install `python3-venv`, pip, samtools, bedtools, tabix/bgzip, GNU tar and Perl on the target environment as appropriate. [Generation-pinned references](ORIGINAL-REFERENCES.json) · [Reference acquisition](../../../tools/literature/star_fusion/original_ctat.py) · [Runtime installation helper](../../../tools/literature/star_fusion/original_runtime.py)

```sh
mkdir -p "$WORK"
python3 tools/literature/star_fusion/original_runtime.py "$WORK" \
  --prefix "$HOME/.local/opt/omicsmatic/star-fusion/1.10.1" \
  --restore docs/literature/star-fusion/ORIGINAL-RUNTIME.json

tar -xzf "$WORK/GRCh37_gencode_v19_CTAT_lib_Mar012021.plug-n-play.tar.gz" -C "$WORK"
export CTAT="$WORK/GRCh37_gencode_v19_CTAT_lib_Mar012021.plug-n-play/ctat_genome_lib_build_dir"
```

With igv-reports 1.17.0, the 2.6.0 source wrote the inspection tables and subsequently failed while rendering the HTML. The wrapper returned failure and preserved the caller diagnostic. Switching to igv-reports 1.0.2 in the isolated environment completed that same analysis. The source leaves this dependency unpinned. Its successful HTML rendering also reports an absent optional Trinity track when reconstruction is disabled. Requesting reconstruction requires a working Trinity installation and `TRINITY_HOME`. On the qualified host its absence produced status 3 with the original prerequisite message. [Failure and recovery controls](ORIGINAL-DIAGNOSTICS.json)

## Human data comparison

The four paired human RNA subsets in the upstream release supply 279 MCF7, 1,525 BT474, 601 K562 and 994 SKBR3 input fragments. Direct 1.10.1 discovery found 16, 37, 20 and 20 candidates, respectively. These selected subsets support software comparisons. Their FFPM estimates use the subsets’ fragment totals. The BT474 run also exercised original coding-effect annotation. MCF7 supplied independent junction-input replays, permissive annotation settings and a high-FFPM zero-candidate control. [Released input files](https://github.com/STAR-Fusion/STAR-Fusion/tree/bd4da24434697199c980e5736665dbb1ae525f01/testing/data) · [Profile runner](../../../tools/literature/star_fusion/original_profiles.py)

Direct FusionInspector retained 15 of the 16 MCF7 discovery candidates under each of its two modes. Each produces a separate read-supported table and HTML. The comparison checks every scientific table field, preserving the multiplicity of repeated rows and read identifiers. It accounts for the caller’s unspecified ordering of evidence names and annotation lists, and independently records raw byte equality. Original and packaged observations, alignments, reports and the per-member SHA-256 inventory are retained on the authorized host. [Direct and packaged scientific results](ORIGINAL-COMPARISON.json) · [Comparison procedure](../../../tools/literature/star_fusion/original_compare.py) · [Private restoration record](ORIGINAL-RETENTION.json)
