# FragPipe original runtime checks

## Spectrum centroid check

```sh
omicsmatic fragpipe check-centroid-original --input run.mzML \
  --fragpipe-dir /opt/fragpipe-24.0 --threads 2 --out run-centroid
```

Provide an unmodified FragPipe **24.0** installation containing `lib/fragpipe-24.0.jar` and `tools/batmass-io-1.36.5.jar`. OmicsMatic verifies both file hashes, then invokes the same Java worker that FragPipe uses to check its first spectrum file. Run the command once per input file you want checked. The worker accepts uncompressed mzML and mzXML. FragPipe identifies its wrapper as GPL and permits academic and commercial use of its closed-source Batmass-IO reader. [Release](https://github.com/Nesvilab/FragPipe/releases/tag/24.0) · [Component terms](https://github.com/Nesvilab/FragPipe/blob/24.0/FRAGPIPE-THIRD-PARTY-LICENSES.txt) · [Original workflow invocation](https://github.com/Nesvilab/FragPipe/blob/24.0/FragPipe-GUI/src/main/java/org/nesvilab/fragpipe/cmd/CmdCheckCentroid.java)

Read `centroid.tsv` and `original.log`. **`profile_detected`** means the original checker detected non-centroid data. Review acquisition metadata and apply the appropriate peak-picking conversion before using a workflow that requires centroid spectra. **`upstream_pass`** means the original checker accepted the file. It trusts explicit scan flags, skips empty spectra, and uses an m/z-spacing heuristic when flags are absent. After filtering intensities at or below 0.0001, the upper median m/z spacing must exceed 100 ppm if more than one peak remains. The adapter reports the number of scan elements and declared empty scans. A file with no scan elements or with every scan declared empty fails validation. [Original decision rule](https://github.com/Nesvilab/FragPipe/blob/24.0/FragPipe-GUI/src/main/java/org/nesvilab/fragpipe/util/CheckCentroid.java)

The packaged CLI and the original worker agreed on seven inputs, including a pinned HUPO-PSI mzML example. Six generated mzXML controls cover explicit profile and centroid flags, dense and widely spaced peaks, the low-intensity filter, and a one-peak scan. Five inputs passed the original check. Two produced a profile finding and an actionable warning. The worker returned 1 for both genuine profile findings. The adapter records that exit code and saves a completed quality-control result. [Per-input comparison and component digests](ORIGINAL-CENTROID.json) · [Public input restoration](ORIGINAL-REFERENCES.json)

## Original headless LFQ analysis

**Study searches skipped.** The licensed MSFragger runtime was unavailable. On both tested editions, an original LFQ invocation and an original LFQ dry run exited with status 1. Each packaged invocation retained the original diagnostic and issued SKIP3. None produced a protein report. FragPipe 18.0 was specified for P027. P133 described a default label-free workflow without reporting its version. Reproducing an exact study search also requires matching spectra, workflow settings and the original target/decoy database. [Command setup](README.md) · [Paper-specific data](PAPERS.md)

The Windows checks used the original distribution launchers for FragPipe 18.0 and 24.0, the distributed LFQ-MBR template, a public technical mzML and a small human albumin FASTA. The upstream `--help` invocation printed its supported switches and exited 1 in both versions. The 18.0 application reported that MSFragger was required. Version 24.0 reported a missing MSFragger path or version. The selectively staged 24.0 distribution also reported absent optional components. The 18.0 Linux launcher independently produced the MSFragger error in both modes on the public fixture with a technical target/decoy FASTA. [Windows results](ORIGINAL-HEADLESS.json) · [Linux results](ORIGINAL-LINUX.json)

## Repeat the independent comparisons

Restore the two public files by exact generation using the commands in the reference manifest. Point `--fragpipe-dir` or `--install` to the distribution's top-level directory. Each command creates a new output directory. The LFQ diagnostic comparison expects an installation with no licensed MSFragger engine configured. [Reference manifest](ORIGINAL-REFERENCES.json)

```sh
python -B tools/literature/fragpipe/centroid_reference.py --java /opt/jdk/bin/java \
  --fragpipe-dir /opt/fragpipe-24.0 --example tiny.pwiz.1.1.mzML \
  --jar /path/to/omicsmatic.jar --out centroid-comparison
python -B tools/literature/fragpipe/headless_reference.py --java-home /opt/jdk \
  --install /opt/fragpipe-18.0 --example tiny.pwiz.1.1.mzML --fasta P02768.fasta \
  --jar /path/to/omicsmatic.jar --out headless-18
```
