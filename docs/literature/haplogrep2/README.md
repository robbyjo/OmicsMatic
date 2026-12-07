# Human mitochondrial haplogroup classification with HaploGrep 2

OmicsMatic runs the original HaploGrep 2 classifier on a human mitochondrial HSD, VCF or FASTA file. Select the release and phylogenetic tree used by the study. The southern African study specified 2.1.16 and PhyloTree Build 17. The Shimao study specified Build 17 and identified the software as HaploGrep2. [Paper evidence](SOURCE-ROLES.json)

```sh
java -jar omicsmatic.jar haplogrep classify-original \
  --input samples.hsd --format hsd --release 2.1.16 --phylotree 17 \
  --haplogrep-jar /path/to/2.1.16/haplogrep.jar --out calls
```

Open `calls/classifications.tsv` for the unmodified original output. Preserve complete haplogroup labels, including punctuation and back-mutation annotations. Record the version, named tree and metric when comparing results. A score's meaning and range depend on the metric and release. [Command, supported settings and output columns](ADAPTER.md)

**If the run is skipped or fails**, read `WARNINGS.md` and `runtime.log` when present. Exit 3 identifies a missing input, a missing or incorrect release JAR, or an unavailable native FASTA alignment library. Restore the exact JAR from the source manifest. Run FASTA on a supported x86-64 Linux/macOS JVM. Windows users can run HSD and VCF locally. Exit 2 identifies invalid inputs or a failed classification. Correct the reported issue and retry in a fresh output directory. [Release checksums and restoration](REFERENCES.json) · [Packaged diagnostics](ADAPTER-DIAGNOSTICS.json)

The implementation has been compared with original releases 2.1.16, 2.1.25 and 2.4.0 on public human data. For six deposited southern African samples, both independent consensus settings reproduced all six author calls. For Shimao, 204 published assignments could be linked unambiguously to a deposited sequence, and the three releases reproduced 184 to 185 literal labels. Both published Armenian comparator calls were also recovered. [Study comparison](PAPERS.md) · [Original software and reference comparisons](ORIGINAL.md)
