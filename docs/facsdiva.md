# Analyze a saved FACSDiva experiment

Use an exported BD FACSDiva experiment XML with its original tube FCS files. The native Java commands read tube populations and recompute forward- and side-scatter gates. An optional CytoML replay also supports fluorescence gates, compensation and channel transformations. Seventeen catalog papers mention FACSDiva. Most used it for acquisition or sorting, two jointly attributed analysis to FACSDiva and FlowJo, and one listed the software without specifying an operation. [Reviewed paper roles](literature/facsdiva/SOURCE-ROLES.json) · [BD experiment export instructions](https://docs.flowjo.com/flowjo/workspaces-and-samples/diva-integration/)

```sh
java -jar omicsmatic.jar facsdiva --method counts --experiment PE_2.xml --out saved

java -jar omicsmatic.jar facsdiva --method scatter --experiment PE_2.xml \
  --specimen PE --tube _001 --fcs 124500.fcs --population 'All Events\P1\P2' \
  --scatter-order recorded --out scatter

java -jar omicsmatic.jar facsdiva --method replay --experiment PE_2.xml \
  --specimen PE --tube _001 --fcs 124500.fcs --scatter-order recorded --out full-replay
```

**Counts** writes every saved gate in each tube to `results/populations.tsv` with the classifier, enabled flag, saved count, percentage of parent and percentage of all events. A zero denominator gives `NA`. Disabled flags and saved counts are preserved together. Counts read the saved worksheet and can run without FCS files.

**Scatter** reads the complete FCS event stream and tests each event against the selected gate and its ancestors. It supports untransformed linear FSC/SSC area, height and width on unit-gain channels, rectangular and polygonal gates, and one-based event indices. The membership file lists each selected non-root gate and its matching events. Rectangle edges are inclusive. Names and counts refer to the tube in the XML. An identically repeated private `FCSversion` field is reported, and its two entries are retained.

**Replay** uses the original CytoML 2.22.0 importer on a single selected tube’s normal worksheet. The output includes all populations imported for that tube, saved and recomputed counts and percentages, signed differences, a one-based event membership table including the root, and package versions. Upstream support determines which gate types are executable. Select an R environment with `--rscript /path/to/bin/Rscript`. The project Linux installation is discovered automatically.

```sh
micromamba create -p "$HOME/.local/opt/omicsmatic/cytoml/2.22.0" \
  -c conda-forge -c bioconda --strict-channel-priority bioconductor-cytoml=2.22.0
```

## Warnings and required actions

- **Choose the scatter ordering explicitly.** Use `recorded` to use the FCS channel labels directly, or `swap-height-width` to exchange FSC-H/W and SSC-H/W. Consult the instrument export. On the public test tube the two choices retained 17,511 and 3,738 events after the second gate.
- **Saved and recomputed counts can differ.** The public export contains 19,090 events. FACSDiva saved 17,902 at P1 and 17,543 at P2. With recorded ordering, both Java and CytoML returned 17,870 and 17,511. All event indices agreed between the two implementations. Compare the reported columns before interpreting a discrepancy. [Full qualification](literature/facsdiva/QUALIFICATION.json)
- **Exit 3 skips optional replay** if Rscript, flowWorkspace or the qualified CytoML version is unavailable. Install the environment above and select its Rscript, or use a native method applicable to the available data. **Exit 2** indicates invalid input, unsupported gates or execution failure. Inspect `WARNINGS.md` and `external.log` if present. Check the exact experiment, specimen, tube, filename and scatter settings before retrying in a new directory.
- An instrument workstation is required to acquire events or physically sort cells. The public qualification covers an exported version 6.1.3 experiment. The catalog preserves the studies’ historical versions and software attributions. [Restore public inputs and reproduce the comparisons](literature/facsdiva/reproduce.md)
