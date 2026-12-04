# PeptideProphet and ProteinProphet

Use `prophet` to estimate peptide-spectrum match probabilities from existing search results. In protein mode the command also runs ProteinProphet inference. Both modes apply the original Philosopher identification filters and produce TSV reports.

P027 used PeptideProphet to filter the CAAP1 co-immunoprecipitation search at 1% FDR. P133 used PeptideProphet and ProteinProphet for its sgPTGES3 label-free proteomics analysis. The studies named the tools but did not deposit enough intermediate files and settings to reproduce their identification models. P027 Supplementary Table 4 contains 2,041 protein rows and the two reported columns total 2,778 (control) and 5,884 (3xHA-CAAP1). P133 deposited a combined table with 3,857 protein rows. [Source passages and study identifiers](literature/metaboanalyst-proteomics/SOURCE-ROLES.json)

## Runtime and inputs

Use the Linux x86-64 executable from the Philosopher 4.2.2 release. FragPipe 18.0 specifies this release as its minimum compatible Philosopher version. The original release archive includes a license and a checksums file is published separately. The extracted executable's SHA-256 is `8050961b457ea09b2ab0e4145f566a4237ce37bb77d4e2adaa8ffaf15fd31029`. On the project Linux host the executable is `$HOME/.local/opt/omicsmatic/philosopher/4.2.2/philosopher`. [Philosopher release](https://github.com/Nesvilab/philosopher/releases/tag/v4.2.2) · [FragPipe 18.0 release](https://github.com/Nesvilab/FragPipe/releases/tag/18.0)

Create a tab-separated file with a `pepxml` column and one unvalidated search pepXML per row. An optional `spectra` column supplies a matching mzML or mzXML. Paths are relative to the sheet or absolute. Each run needs a unique basename. Supply the same target-decoy FASTA used for searching, including contaminants, and the correct decoy prefix. The supported model uses accurate mass, ppm, expectation scores, a nonparametric fit and decoy probabilities. Qualification used MSFragger search scores.

```sh
java -jar omicsmatic.jar prophet --mode protein --pool separate \
  --inputs runs.tsv --database searched-target-decoy.fasta --decoy rev_ \
  --philosopher "$HOME/.local/opt/omicsmatic/philosopher/4.2.2/philosopher" \
  --psm-fdr 0.01 --peptide-fdr 0.01 --ion-fdr 0.01 --protein-fdr 0.01 \
  --sequential true --razor true --out protein-calls
```

Use `--mode peptide` for peptide-spectrum match, peptide and ion reports. Omit protein-specific flags in that mode. `--pool separate` fits one peptide model per search input. `--pool combined` fits them jointly. Record this choice alongside the FDR thresholds. In protein mode, sequential filtering and razor assignment are optional and default to false. Every stage writes its original log. The results contain the fitted pepXML files, a protXML in protein mode, identification reports, input mapping and model counts.

## Warnings and required actions

- **Missing installation** returns exit 3 and a warning with the required executable. **Failed analysis** returns exit 2. Check the named stage log, correct the input or installation and retry in a new output directory. A failed command withholds identification results.
- **Shared peptides can change leading protein or gene across repeats.** Review the full mapped-protein list before assigning a peptide to one gene. Inspect `logs/filter.log` for the achieved FDR. With a 1% target, the reference run reported 1.01% at the protein threshold.
- **Ion reports can vary across direct upstream repeats.** The same search and fitted XML yielded different expectation scores and, for some modified peptides, different reported modification positions. Use the underlying spectrum matches to assess site localization. The qualification record counts the differences by field.
- **Missing spectra** produce a prominent warning. The public comparison used deposited search summaries without converted spectra. Review `logs/peptide.log` for mass or retention-time lookup warnings. Supply the original matching spectra when those lookups matter. Original XML headers may retain temporary work paths. The input mapping gives the original search files.
- **MSFragger search and FragPipe workflow execution remain pending.** These commands begin with an existing search result. To run a new MSFragger search, obtain a licensed distribution through its official download process. [Academic download](https://msfragger-upgrader.nesvilab.org/msfragger/)

## What was validated

The two-control workflow matched every fitted spectrum record and inferred protein group, all 83,446 filtered spectrum matches, 42,439 peptide report rows and 3,866 protein report rows. Of 44,366 ion rows, 34,966 matched in every field. Each report contained 20 modified ion identifiers absent from the other. Among shared identifiers, 9,380 had different expectation scores. An independent repeat of the direct filter also produced both types of variation.

PXD083610 deposited genuine MSFragger 4.1 results for a human co-immunoprecipitation experiment. The two control searches C1 and C2 were fitted separately and passed through protein inference, sequential filtering and razor assignment. A second comparison fitted a pooled peptide model on every tenth observed query from each control. Direct commands used the identical FASTA reconstructed from the deposited human and contaminant references. Its exact bytes are available for replay. The deposit's own C1 postprocessing used Percolator. Its published results and these PeptideProphet results correspond to different analyses. [Public dataset](https://www.ebi.ac.uk/pride/archive/projects/PXD083610) · [Comparison by XML and report field](literature/prophet-studies/QUALIFICATION.json) · [Generation-pinned inputs and restore commands](literature/prophet-studies/REFERENCE-GCS.json) · [Replay commands](../tools/literature/prophet/reference.sh)
