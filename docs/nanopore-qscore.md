# Select nanopore reads by reported quality

`nanopore-qscore` filters reads that have already been basecalled. It compares the reported `mean_qscore_template` directly with a decimal cutoff. The human structural-variation paper excluded mean Q below 7, so use `ge`. The direct-RNA paper specified Q above 7, so use `gt`. The summary may contain rounded scores. Replaying it uses the precision present in that file. [Human study](https://doi.org/10.1038/s41586-023-06842-7) · [Direct-RNA study](https://doi.org/10.1038/s41586-023-06821-y) · [Oxford Nanopore summary fields](https://nanoporetech.com/document/Guppy-protocol)

```sh
java -jar omicsmatic-0.4.1.jar nanopore-qscore \
  --summary sequencing_summary.txt.gz --min-q 7 --comparison ge \
  --fastq-list fastq-paths.txt --out selected-dna
```

Supply an unquoted tab-delimited summary with unique `read_id`, `sequence_length_template` and `mean_qscore_template` columns. Column order is free. Each read ID must occur once. The command preserves summary column values and row order in `selected.tsv` and `rejected.tsv`. Read and base totals, including the number of reads exactly at the cutoff, are in `counts.tsv`. Previously assigned vendor pass flags and per-base FASTQ qualities remain available in the output. The selection uses the summary score.

Supply either `--fastq reads.fq.gz` or a list with one FASTQ path per line. Relative paths resolve from the list directory. A complete join requires one FASTQ record per summary read. For a deliberate subset, such as one pass shard of a larger run, add `--fastq-coverage subset`. Both modes check each supplied read ID and length. Selected FASTQ output preserves the input shard and record order, sequence, full header and quality, with canonical four-line formatting. Omit FASTQ options to select summary rows alone. The read-ID index uses memory proportional to the number of summary reads. Each run needs a new output directory.

**Errors and required actions**

- A repeated or absent ID, malformed score, mismatched length or incomplete requested join returns exit code 2. Correct the specified input or select subset coverage if the omitted shards are intentional. An unsuccessful analysis publishes no partial table or FASTQ.
- **Guppy basecalling is skipped.** Its research license includes device and software-development restrictions. This project has no established authorization for running its validation with the proprietary caller. To reproduce basecalling, obtain Oxford Nanopore authorization covering the intended use, matching raw signal and the version and model reported by the paper. The vendor lists Guppy as unsupported. [Vendor download and support status](https://nanoporetech.com/software/other/guppy) · [Guppy 6.5.7 bundled agreement, sections 1–2](https://mitra.stanford.edu/kundaje/marinovg/oak/programs/ont-guppy_6.5.7_linux64/bin/Guppy%20End%20User%20License%20Agreement%2017Feb22.pdf#page=2)

## Paper uses

| Paper | Guppy operation | Version reported |
| --- | --- | --- |
| [P033](https://doi.org/10.1038/s41586-023-06842-7) | High-accuracy human DNA calling via Buttery-eel, followed by exclusion below Q7 | 6.0.1 |
| [P050](https://doi.org/10.1038/s41586-023-06821-y) | High-accuracy direct-RNA calling with Q strictly above 7 | Greater than 5.0.1 |
| [P054](https://doi.org/10.1038/s41586-025-09794-2) | Super-accurate environmental 16S amplicon calls before UMI consensus analysis | 5.0.11 |
| [P110](https://doi.org/10.1038/s41588-025-02409-6) | Modified-base calling with Rerio and reference alignment. Conventional super-accurate calls also supplied two assemblies | 6.5.7 for the Rerio workflow |
| [P223](https://doi.org/10.1016/j.ajhg.2024.06.018) | Super-accurate human amplicon calls inside MinKNOW 23.07.12 | 7.1.4 |

## Validation and reproduction

On released Guppy 2.1.3 output the packaged command reproduced every vendor pass/fail decision and complete output row in two independent 10,000-read summaries. It retained 9,065 DNA reads and 8,222 RNA reads. Neither run contained a read exactly at Q7. An Oxford Nanopore FAST5 containing Guppy 3.3.2 calls supplied an authentic 287-base FASTQ and an exactly representable cutoff for checking equality, preserved FASTQ content, and incomplete-file rejection. The original five study cohorts have not been reprocessed. [Results](literature/guppy-studies/QUALIFICATION.json) · [Source paragraphs](literature/guppy-studies/SOURCE-ROLES.json)

To reproduce on Linux, build the executable JAR and restore the three objects in `REFERENCE-GCS.json` into one directory using `gcloud storage cp 'URI#GENERATION' DIRECTORY/` for each entry. Put the manifest in the same directory. The verifier needs Python 3.11 or later, h5py and Java on PATH. It checks the input hashes before invoking the packaged CLI. The comparison output directory must be new. [Reference versions and checksums](literature/guppy-studies/REFERENCE-GCS.json) · [Public summary source](https://github.com/a-slide/pycoQC/tree/8370debb544477825958b364fcde8f3937701573/docs/pycoQC/data) · [Vendor FAST5 source](https://github.com/nanoporetech/ont_fast5_api/tree/bbabb444a80e8dad7996aff47c782e3d45423ff5/test/data/multi_read_analyses)

```sh
python3 tools/literature/guppy_qscore_qualify.py build/cli/omicsmatic-0.4.1.jar \
  /path/to/restored/REFERENCE-GCS.json /path/to/new-comparison
```
