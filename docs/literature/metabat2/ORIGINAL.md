# Original MetaBAT2 2.12.1 on freshwater cyanobacteria

Berkeley Lab's official `v2.12.1` tag resolves to commit `37db58fe3fda88f118dfdf18899d953eeac8e852` dated September 1, 2017. The original `metabat2 -h` reports version 2.12.1. The companion `jgi_summarize_bam_contig_depths` reports its options. Its identity can be verified by its SHA-256 and the original distribution containing both binaries. [Tagged source](https://bitbucket.org/berkeleylab/metabat/src/37db58fe3fda88f118dfdf18899d953eeac8e852/) · [Runtime record](ORIGINAL-RUNTIME.json)

The historical Bioconda build copied both already-compiled Berkeley Lab executables. Both are static Linux x86-64 ELF files. The original upstream binary download in the recipe returned HTTP 404 during qualification. The surviving Bioconda archive matched its published MD5, and its Perl aggregation script and licence matched the source tag byte for byte. The source licence permits redistribution with retained notices and contains an additional condition for voluntarily contributed enhancements. Its text and the separate Berkeley Lab legal notice are included in the restored installation. [Historical binary package](https://anaconda.org/bioconda/metabat2/files?version=2.12.1) · [Original licence](https://bitbucket.org/berkeleylab/metabat/src/37db58fe3fda88f118dfdf18899d953eeac8e852/license.txt) · [Installation and restore script](../../../tools/literature/metabat2/original_install.py)

## Empirical inputs

The measured-coverage control uses two independently sequenced freshwater isolates. Both public experiment titles identify the wild-type library. ENA supplied paired FASTQ checksums, and the original files were verified before alignment. [PCC 7942 whole-genome sequencing](https://www.ebi.ac.uk/ena/browser/view/SRR21512102) · [PCC 6803 whole-genome sequencing](https://www.ebi.ac.uk/ena/browser/view/SRR9843033)

The benchmark splits unchanged RefSeq replicons into consecutive 20,000-base pieces. It keeps the shorter final piece of every replicon and its reference coordinate. BWA 0.7.17-r1188 mapped paired reads to the combined PCC 7942 and PCC 6803 pieces. SAMtools 1.19.2 sorted the alignments by coordinate. These libraries came from separately sequenced isolates. Their combination supplies a controlled test of source assignment. The published soil metagenome is covered separately in the study evidence. [Four original reference assemblies](../drep/ORIGINAL-REFERENCES.json) · [Benchmark preparation](../../../tools/literature/metabat2/original_inputs.py)

Two additional controls include PCC 6301 and UTEX 2973, close relatives of PCC 7942. One uses only the nucleotide composition of all four complete fragmented assemblies. The other assigns each source a specified depth profile, with per-fragment means of 30 for its own simulated library and 2 in each of the other three libraries. Its synthetic variance equals the corresponding mean. These trials measure how the clustering behaves when closely related genomes have similar sequences and different abundance information.

## Measured results

The alignment used the first 250,000 PCC 7942 read pairs and all 169,627 PCC 6803 read pairs. There were 486,210 and 330,933 mapped primary read records, respectively. On these libraries, native Java and the original JGI program produced byte-identical default depth tables, including 338 contig lengths and all 1,690 numerical coverage fields. Each of the two alternative JGI settings changed values in all 338 rows. Direct and packaged execution of JGI matched byte for byte under each of the three settings. [Per-run matrices and input counts](ORIGINAL-COMPARISON.json)

| Trial | Input fragments | Assigned fragments | Assigned bases | Output bins | Bins with mixed source genomes |
| --- | ---: | ---: | ---: | ---: | ---: |
| Two reference genomes, measured WGS depth | 338 | 303 | 6,049,373 | 2 | 0 |
| Four reference genomes, composition only | 612 | 552 | 11,011,994 | 5 | 3 |
| Four reference genomes, simulated differential depth | 612 | 578 | 11,485,543 | 12 | 0 |

The measured-depth bins contained 174 fragments from PCC 6803 and 129 from PCC 7942. Thirty-five fragments remained unassigned. Simulating distinct depths separated the original sources but split four genomes into 12 bins. The three packaged runs reproduced every byte of the original cluster-assignment files, each emitted bin FASTA and each unbinned FASTA. Java also reproduced the original Perl length-weighted mean and standard deviation table byte for byte on the two measured bins and their unbinned FASTA. [Composition of every bin by bases and contigs](ORIGINAL-COMPARISON.json)

## Original commands

For the two measured libraries the historical depth program uses its defaults of 97% minimum end-to-end read identity, a minimum mapping quality of zero and exclusion of ends up to 75 bases. Two further tests explicitly include the edge bases or require 99% identity and minimum mapping quality 20. MetaBAT2 uses `-m 1500 -s 100000` for the empirical binning trials. A fixed seed of 31 and one worker make the original and packaged runs comparable. The executable's respective defaults are 2,500-base contigs, 200,000-base bins and a time-dependent seed. [Historical CLI and source](https://bitbucket.org/berkeleylab/metabat/src/37db58fe3fda88f118dfdf18899d953eeac8e852/README.md)

```bash
jgi_summarize_bam_contig_depths --outputDepth depth.tsv SRR21512102.bam SRR9843033.bam
metabat2 -i two.fa -a depth.tsv -o bins/bin -m 1500 -s 100000 -t 1 --seed 31 --saveCls --unbinned
```

## Reproduction

Restore the eight public software/read sources using the immutable URI and generation in the reference record. Restore the four reused assembly FASTAs from the corresponding dRep generations into the same `$INPUTS` directory. The scripts run with Python 3.11 or later. BAM file paths affect their headers and the tabular sources retain their filenames. Compare runs within a single verified preparation. [Immutable reference record](ORIGINAL-REFERENCES.json) · [Original and packaged comparison](ORIGINAL-COMPARISON.json)

```bash
python3 tools/literature/metabat2/original_install.py --inputs "$INPUTS" --prefix "$RUNTIME"
python3 tools/literature/metabat2/original_inputs.py --inputs "$INPUTS" \
  --freshwater-references docs/literature/drep/ORIGINAL-REFERENCES.json --out freshwater \
  --bwa "$BWA" --samtools "$SAMTOOLS"
python3 tools/literature/metabat2/original_compare.py --runtime "$RUNTIME" --data freshwater \
  --run-direct --direct original --jar "$JAR" --packaged replay
```
