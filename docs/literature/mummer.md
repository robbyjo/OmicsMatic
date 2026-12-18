# Plant assembly comparisons with MUMmer 4

Use `mummer align` for one ordered reference and query pair. The command runs the original NUCmer program. Where specified below, it also runs delta-filter. Original alignments, selected alignments and coordinate tables stay separate. The Java checks cover FASTA identifiers and lengths, delta gaps and coordinates, and the row counts and orientations in the coordinate tables.

## Install where permitted

Use Java 17+, Linux, Python 3.8+, Perl, GNU make, a current GNU C++ toolchain with OpenMP, standard development headers and an executable workspace. The helper builds three local programs from the official release archives. It checks the archive and Artistic License 2.0 hashes and retains a receipt with executable digests. For the beta release the compiler supplies three standard headers required by modern GCC. No system installation is necessary.

```sh
python3 docs/literature/mummer/prepare.py --version 4.0.0beta2 --download --out runtime-beta
python3 docs/literature/mummer/prepare.py --version 4.0.0 --download --out runtime-stable
```

For offline builds replace `--download` with `--local ARCHIVE LICENSE_FILE`. Use the named tarball from [4.0.0beta2](https://github.com/mummer4/mummer/releases/tag/v4.0.0beta2) with its [license](https://raw.githubusercontent.com/mummer4/mummer/d4e2e99703c5921f1c975297e968fbaf85d844a5/LICENSE.md), or [4.0.0](https://github.com/mummer4/mummer/releases/tag/v4.0.0) with its [license](https://raw.githubusercontent.com/mummer4/mummer/8b73265e8cfd5516eabc19f07e6d90f2a54505ca/LICENSE.md). Keep `runtime.tsv`, `LICENSE.md` and the three binaries together. Use only trusted local installations. The receipt checks consistency and cannot authenticate a third-party binary.

**If software is missing and installation is disallowed, skip the analysis.** Exit 3 (`SKIP3`) indicates an unavailable prerequisite. Check the named files and permissions. Prepare the matching version only where allowed. For exit 2 (`FAIL2`), check the input layout, options, digests and step logs. Fix the problem and retry in a new directory. Check stderr for argument or destination problems that prevent creation of the result directory.

## Run

```sh
java -jar omicsmatic-0.4.1.jar mummer align --profile p102-paper \
  --reference ZS11.fa --query accession.fa.gz --runtime runtime-beta \
  --out accession-comparison --threads 1 --no-config
```

Use distinct plain or gzip FASTA files. Supply ungapped IUPAC DNA with a unique name in the first token of each header. Use separate output directories per pair. Choose an output **parent without whitespace** because the delta header is space-delimited. The command stages copies with LF endings, records the original SHA-256 hashes and removes the copies at the end. The absolute paths in the raw delta headers refer to those temporary copies. If another consumer reopens the assemblies, provide the original matching inputs explicitly. Allow sufficient disk for the expanded inputs and results.

The default is one thread and 86,400 seconds per process. Use `--threads` (1–128) and `--timeout` (seconds) within available resources. The archived example scripts request 50 threads for P102 and 40 for P248. A different thread count can change output ordering.

## Choose the profile and report the assumptions

| Profile | Reference and query | NUCmer options | delta-filter |
| --- | --- | --- | --- |
| `p102-anchor` | ZS11 and ZY821 scaffolds | defaults | none |
| `p102-collinearity` | ZY821 and either ZS11 or Darmor-bzh v5 | `-c 100 -L 1000` | none |
| `p102-centromere` | ZY821 and the study's centromeric repeats | defaults | none |
| `p102-paper` | ZS11 and an accession assembly | `--mum --noextend -L 1000` | `-1 -l 50 -i 95` |
| `p102-script` | Same contig comparison | `--mum --noextend -L 1000` | `-1 -i 95` |
| `p248` | Consistent cucumber reference and accession pair | `--mum -c 100 -l 50 -g 500` | `-1` |

**P102.** Only [scaffold anchoring](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549052/#Par35) explicitly identifies 4.0.0beta2. Using that build for the other P102 comparisons is an assumption. The article gives no detailed flags for anchoring or repeat localization. The two profiles therefore run the same default command with different intended inputs. They do not name chromosomes or infer centromere boundaries.

The [P102 contig method](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549052/#Par38) includes a minimum alignment length in delta-filter that the [archived shell script](https://github.com/zhiquanyang/BnaSV_NG2024/blob/69ebe18046928f82e5d179e00f770104ad3d708d/1.SV_identifying/mummer_mum.sh#L7-L12) omits. Report which profile you selected. Preserve the distinction between NUCmer `-L` (minimum alignment length), NUCmer `-l` (minimum anchor match length) and delta-filter `-l` (filter on aligned lengths). NucDiff is a separate downstream step.

**P248.** The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447089/#Par52) identifies MUMmer 4.0 without a patch release. The profile uses 4.0.0. It retains the full alignment and follows the [authors' optional filtering and coordinate commands](https://github.com/xiagjt/Cucumber.Pangenome/blob/6f3dab9c6c770d0a83ec4a6dbc82a39032ceb1aa/SV%20Calling%20and%20graph-Pangenome.md#L362-L417). Their examples switch assembly names. This command keeps one pair throughout.

## Review outputs

**Read WARNINGS.md and analysis-status.json first.** Exit 0 with `NO_RESULT` means no selected alignments. Inspect the raw and selected counts in `summary.tsv`, assembly direction and thresholds before interpreting an empty table. Use `manifest.yaml` to check arguments and file hashes.

- `alignments.delta` contains raw NUCmer alignments. `selected.delta` exists only for a filtered profile. Coordinates are computed from the selected file when present.
- `alignments.coords` is the headerless 11-column output of `show-coords -THrd`, sorted by reference. The fields are reference start/end, query start/end, both aligned lengths, percent identity, both directions and both sequence names. Coordinates are one-based and inclusive. Reverse query intervals run from high to low.
- P248 also produces `guide.coords` using `-T -H`. These nine columns omit both direction fields. The [SyRI 1.6.3 table reader](https://github.com/schneebergerlab/syri/blob/ebd0f832e0df33398306f1b65f86801090c1ed49/syri/pyxFiles/synsearchFunctions.pyx#L263-L308) expects eleven fields. The existing OmicsMatic `syri --alignment` option accepts EQX SAM/BAM only. Do not supply either coordinate table to that option.
- Alignment length is different from structural variant length. Do not apply the study's 20 kb variant cutoff to these intervals. This command does not call or filter structural variants.

## Verification

Run `python3 docs/literature/mummer/verify.py --help` for a comparison with independently compiled original binaries. Point the direct directories at builds of the same release archives containing `nucmer`, `delta-filter` and `show-coords`. The test uses deterministic synthetic input, including reverse orientation, gaps, short matches and no matches. It checks original delta content apart from the verified temporary path prefixes and compares coordinate outputs byte for byte. No study assemblies or cohort conclusions were reproduced.
