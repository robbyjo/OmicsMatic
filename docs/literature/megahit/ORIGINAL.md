# Two historical MEGAHIT releases on freshwater reads

P037 reports MEGAHIT 1.1.4 for 118 separate within-participant coassemblies. P054 reports 1.2.9 for Danish environmental assemblies. Its example workflow specifies k values 27, 43, 71, 99 and 127 and a minimum contig length of 1,000 bp. The validation here uses two independently deposited wild-type freshwater sequencing runs with complete reference genomes. [P037](https://doi.org/10.1038/s41586-023-06838-3) · [P054](https://doi.org/10.1038/s41586-025-09794-2) · [P054 workflow](https://github.com/cmc-aau/mfd_sr_mags/blob/957591d4104462ec6e52ab58d85a69798057e582/scripts/mag_recovery.md)

## Original executables

The 1.1.4 release tag resolves to commit `b70d24b8d719af9161e5329005bc41111110dc18`. Its original Linux CPU archive and tagged source report **v1.1.3**. An identically named development branch resolves to `17a357712ef3c6935b6048b199bfd399093ed6a9`, three commits later, with a v1.1.4.1 source version. We checked the tag reference, exact source archive, release asset and all installed executable hashes. The publisher's release asset supplies the qualified runtime. A separate unmodified source build with system GCC 13 stopped at a packed-field reference in `kmer.h`. P037 gives the release label and supplies no executable checksum. [1.1.4 tag object](https://api.github.com/repos/voutcn/megahit/git/ref/tags/v1.1.4) · [1.1.4 asset](https://github.com/voutcn/megahit/releases/tag/v1.1.4) · [Tagged version definition](https://github.com/voutcn/megahit/blob/b70d24b8d719af9161e5329005bc41111110dc18/definitions.h) · [Development branch](https://api.github.com/repos/voutcn/megahit/git/ref/heads/v1.1.4)

Release 1.2.9 resolves to commit `d729cca1e201ca16749b67f750b0bc5465c9a990`. Its original static Linux package reports v1.2.9. Both releases carry GPL licensing. The restore helper verifies the SHA-256 of each archive before installing the original Linux x86-64 programs and accompanying source notices into a user-owned prefix. Each release gets its own `bin/python` pointing to the tested system Python 3 for its original launcher. [1.2.9 release](https://github.com/voutcn/megahit/releases/tag/v1.2.9) · [Licensing terms](https://github.com/voutcn/megahit/blob/d729cca1e201ca16749b67f750b0bc5465c9a990/LICENSE) · [Checked binary and source hashes](ORIGINAL-RUNTIME.json)

## Observed reads and checks

We used the first 250,000 pairs from *Synechococcus elongatus* PCC 7942 WGS (74,439,216 bases) and all 169,627 pairs from *Synechocystis* sp. PCC 6803 WGS (84,927,869 bases). The deterministic input contains 839,254 reads and 159,367,085 bases. Each original assembler received the same unmodified read bases and qualities, one thread, a 4,000,000,000-byte memory setting, a 200-bp minimum contig length and its release-default k series. The reference comparison includes both chromosomes and all plasmids in the two reference assemblies. [PCC 7942 reads](https://www.ebi.ac.uk/ena/browser/view/SRR21512102) · [PCC 6803 reads](https://www.ebi.ac.uk/ena/browser/view/SRR9843033) · [PCC 7942 reference](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000012525.1/) · [PCC 6803 reference](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000009725.1/)

The comparator reads both full assemblies, compares their complete ordered FASTAs and strand-independent sequence multisets, then independently runs the release's own `filterbylen` on its saved intermediate contigs. The Java `finalize` command consumes the same original per-k files. Each release's original `readstat` and Java `read-stat` process both full FASTQs. Independent MUMmer 3.23 alignment uses `nucmer --maxmatch`, `delta-filter -1` and `show-coords -THrcl`. Reported reference coverage is the union of aligned intervals across each strain's replicons. Percent identity is the source's rounded alignment percent weighted by alignment length. [Scientific comparison](ORIGINAL-COMPARISON.json) · [MUMmer](https://mummer.sourceforge.net/)

The matched-input P054 sensitivity changes the 1.2.9 k series to 27, 43, 71, 99 and 127 and the final minimum contig length to 1,000 bp. The same public freshwater reads, one thread and explicit 4 GB memory setting isolate the joint effect of those two assembly options. The authors' shell example uses 10 threads and 70% of available memory on Danish environmental reads. [Danish study workflow](https://github.com/cmc-aau/mfd_sr_mags/blob/957591d4104462ec6e52ab58d85a69798057e582/scripts/mag_recovery.md)

| Direct source run | Final contigs | Total bp | Longest bp | N50 bp |
| --- | ---: | ---: | ---: | ---: |
| 1.1.4 release defaults, 200 bp | 432 | 6,750,834 | 948,451 | 158,874 |
| 1.2.9 release defaults, 200 bp | 550 | 6,799,675 | 948,451 | 156,320 |
| 1.2.9 P054 options, 1,000 bp | 125 | 6,613,160 | 948,423 | 215,962 |

All three full direct assemblies and packaged runs produced byte-identical FASTAs. Each of the six native finalizations reproduced its own original assembly and the entire original summary text. The independent read statistics were exact in every case, including the 32-base minimum and 251-base maximum. The older release covered 2,733,737 of 2,742,269 reference bases in PCC 7942 and 3,873,388 of 3,947,019 in PCC 6803. [Sequence digests and per-reference results](ORIGINAL-COMPARISON.json)

With the P054 option set, N50 increased by 59,642 bp relative to the 1.2.9 default run. The number of contigs fell from 550 to 125. One-to-one reference coverage decreased from 99.70% to 99.61% for PCC 7942 and from 98.29% to 97.73% for PCC 6803. Both the k series and the contig cutoff changed in this comparison. [Complete denominators, alignment and sequence checks](ORIGINAL-COMPARISON.json)

## Restore and reproduce

The manifest's `files` map contains the four original source and binary archives. Its `metadata.reused_complete_generation_inputs` maps the eight original read metadata, FASTQs and reference assembly files to their existing immutable generations. For each file use `gcloud storage cp "URI#GENERATION" inputs/FILENAME` and verify the complete payload SHA-256 against its entry. [Twelve verified inputs](ORIGINAL-REFERENCES.json) · [Freshwater source receipt](../metabat2/ORIGINAL-REFERENCES.json)

```sh
# From the repository root with the twelve verified original files in inputs/.
scripts=tools/literature/megahit
prefix="$HOME/.local/opt/omicsmatic/megahit"
for release in 1.1.4 1.2.9; do
  python3 "$scripts/original_install.py" --release "$release" --inputs inputs --prefix "$prefix/$release"
done
python3 "$scripts/original_inputs.py" --inputs inputs --references docs/literature/metabat2/ORIGINAL-REFERENCES.json --out data
python3 "$scripts/original_assemblies.py" --data data --runtime-root "$prefix" --out direct
python3 "$scripts/original_assemblies.py" --data data --runtime-root "$prefix" --jar "$JAR" --expected-jar-sha256 "$SHA256" --out packaged
for release in 1.1.4 1.2.9; do
  python3 "$scripts/original_compare.py" --release "$release" --direct "direct/$release" --packaged "packaged/$release" \
    --data data --runtime "$prefix/$release" --mummer "$MUMMER3_BIN" --jar "$JAR" --expected-jar-sha256 "$SHA256" --out "compare-$release"
done
python3 "$scripts/original_assemblies.py" --data data --runtime-root "$prefix" --release 1.2.9 --k-list 27,43,71,99,127 --min-contig-len 1000 --out direct-p054
python3 "$scripts/original_assemblies.py" --data data --runtime-root "$prefix" --release 1.2.9 --k-list 27,43,71,99,127 --min-contig-len 1000 --jar "$JAR" --expected-jar-sha256 "$SHA256" --out packaged-p054
python3 "$scripts/original_compare.py" --release 1.2.9 --direct direct-p054/1.2.9 --packaged packaged-p054/1.2.9 --min-contig-len 1000 \
  --data data --runtime "$prefix/1.2.9" --mummer "$MUMMER3_BIN" --jar "$JAR" --expected-jar-sha256 "$SHA256" --out compare-p054
python3 "$scripts/original_report.py" compare-1.1.4/comparison.json compare-1.2.9/comparison.json --p054-controls compare-p054/comparison.json --out comparison.json
```

Set `JAR` and `SHA256` to the packaged producer and verified digest in the comparison receipt. Set `MUMMER3_BIN` to the directory containing the MUMmer 3.23 programs. The verification helpers require Python 3.11 or newer. [Per-command usage](ADAPTER.md) · [Java finalization and read statistics](NATIVE.md)
