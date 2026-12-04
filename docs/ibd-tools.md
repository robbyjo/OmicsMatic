# Detect and refine identity-by-descent segments

`ibd-tools detect` runs the Browning lab’s hap-ibd 1.0 (15Jun23.92f) on phased genotypes. It reports haplotype pairs shared between individuals (IBD) and within individuals (HBD). `ibd-tools refine` runs ibd-ends 1.1 (20May22.6cb) on one chromosome and estimates a probability distribution for each segment endpoint. Both programs run locally in Java. [hap-ibd documentation](https://github.com/browning-lab/hap-ibd/tree/a3fdd2d6294903387ee29d2f67ce6260593b681f) · [ibd-ends documentation](https://github.com/browning-lab/ibd-ends/tree/edd14a9d3ac5fb26cdc35f9840d2a396f64eca89)

## Install and run

Use Python 3.11 or newer to install the two checksum-pinned JARs in a private directory. On the project’s Windows workstation, the installed PowerShell path is `"$env:LOCALAPPDATA/OmicsMatic/runtimes/browning-ibd"`. Set `OMICSMATIC_IBD_HOME` or supply `--home` for each external analysis.

```sh
python tools/literature/install_ibd_tools.py --home /path/to/browning-ibd
java -jar omicsmatic.jar ibd-tools --method detect --home /path/to/browning-ibd \
  --vcf phased.vcf.gz --map genetic.map --out detected
java -jar omicsmatic.jar ibd-tools --method refine --home /path/to/browning-ibd \
  --vcf phased.vcf.gz --map genetic.map --segments detected/results/segments.ibd.gz \
  --chrom 22 --quantiles 0.5,0.95 --out refined
```

Use a PLINK-format map with chromosome, marker ID, cM and physical position in that order. Chromosome names, coordinates and assembly must match the VCF. The detection output has eight columns including both sample IDs, both haplotype numbers and length in cM. `segments.hbd.gz` reports within-individual sharing. Refinement outputs a header, a focal position and endpoint positions and lengths for each quantile. Use `--nsamples` and `--seed` to retain sampled endpoints. The manifest records input hashes, the runtime checksum, effective settings and counts. Each invocation needs a fresh output directory.

## Study settings

| Profile | Operation | Behavior |
| --- | --- | --- |
| `default` | Detect or refine | Use upstream analysis defaults with one worker thread. Override individual settings if needed. |
| `families-1`, `families-1-2`, `families-1-3`, `families-1-4`, `families-1-5` | Detect | Apply the five nested settings from the SCA4 family study’s Supplementary Table S1. The third and fourth use identical parameters on different family sets. Select the corresponding people in the input. |
| `ancient-comparison` | Detect | Use 0.1 cM seeds, 0.05 cM extensions and a 500,000 bp maximum gap. Supply the quality-filtered genotypes used for the comparison. The authors observed fragmented calls and low power on imputed ancient DNA. |
| `population-3cm` | Detect | Run detection, then keep between-individual segments with **reported length ≥3 cM** in `results/filtered.ibd.gz`. The original call tables remain available. |
| `ukbb` | Detect | Use 1.8 cM seeds and minimum output, 0.5 cM extensions and a 0.001 MAF threshold. |
| `ukbb`, `topmed`, `simulation-50k` | Refine | Set the mismatch probability to 0.0003 or 0.00015 for the respective cohort profiles, or effective population size to 50,000 for the simulation sensitivity analysis. |

The SCA4 study phased its family data with Beagle and compared affected and unaffected members. The population study passed retained segments to HapNe-IBD for demographic inference. The selection-scan study used distinct genetic maps and assemblies for TOPMed and UK Biobank. These upstream and downstream steps have separate data requirements. [SCA4 study](https://doi.org/10.1016/j.ajhg.2023.11.008) · [Ancient DNA benchmark](https://doi.org/10.1038/s41588-023-01582-w) · [Population study](https://doi.org/10.1016/j.ajhg.2024.10.022) · [Selection-scan study](https://doi.org/10.1016/j.ajhg.2025.09.004)

For diploid detection `--min-maf` applies to the analyzed sample set after exclusions. The adapter checks the retained GTs and converts the requested frequency to a count with `ceil(2 × samples × MAF)`. It uses the larger of that value and the supplied `--min-mac` (default 2). This preserves the upstream count filter. The minor allele at a multiallelic site is the second-most frequent allele. Use `--exclude-samples` for one excluded sample ID per line. Profiles accept explicit parameter overrides, recorded in the manifest.

### Filter existing segments in Java

```sh
java -jar omicsmatic.jar ibd-tools --method filter --segments input.ibd.gz \
  --min-reported-cm 3 --out at-least-three
```

This needs no external JAR. It accepts a plain or gzip-compressed eight-column segment file. Each retained line preserves the original sample IDs, haplotypes, coordinates and reported cM. Because the caller rounds the reported length, filtering this column can differ at a boundary from changing its internal detection threshold.

## Warnings and required actions

- **Exit 3 means the required external JAR is missing or its checksum differs.** Run the installer in a permitted directory and select that directory with `--home`. If installation is unavailable, skip external detection or refinement.
- **Inspect `WARNINGS.md` and the original log.** An empty IBD table is a valid outcome. Check sample selection, phasing, assembly, coverage, map and length thresholds before interpreting it. Any ibd-ends recommendation to rerun with an empirically estimated error probability is surfaced in the warning file. The supplied error rate is never silently changed.
- **Check the refined count against the input count.** Refinement handles one chromosome at a time. By default the first VCF chromosome is used. Sample exclusions and segments outside the mapped marker range can also reduce the number retained. Set `--chrom` explicitly for multi-chromosome input.
- **Exit 2 signals invalid input, failed upstream execution or inconsistent output.** Correct the cause shown in the log or warning and retry in a new directory. The final result directory is withheld on failure.
- **A parameter profile supplies settings only.** Reproducing a family’s shared interval or inferring past population sizes requires the corresponding phased pedigrees, phenotype comparisons or demographic model. HapNe-IBD inference is pending.

The independent comparison checks every IBD and HBD row, endpoint quantile and sampled endpoint against the original JARs. It also checks reported cM against interpolation of the genetic map and verifies the two expected haplotype pairs and endpoints in a planted control. Both upstream examples and public 1000 Genomes CEU data were used. [Comparison results](literature/ibd-tools/QUALIFICATION.json) · [Source and restore instructions](literature/ibd-tools/reproduce.md) · [Paper roles](literature/ibd-tools/SOURCE-ROLES.json)

In 99 public CEU samples, the UK Biobank detection settings and endpoint refinement each returned 638 records on the 20,115 chromosome 22 array markers. Both programs agreed on every row. The same settings produced zero between-person segments in a separate 4 Mb sequence window. Under the population profile, 30 of 433 array-marker segments reached 3 cM. These counts describe the public CEU controls. [Qualification](literature/ibd-tools/QUALIFICATION.json)
