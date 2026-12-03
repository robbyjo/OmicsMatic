# Reproduce FACSDiva export and event comparisons

Restore the four public reference files by exact GCS generation and verify their byte sizes and SHA-256. The version 6.1.3 PE_2 experiment has two specimens and thirteen tubes. Only the PE specimen’s first tube has a public FCS file. Build the executable with Gradle `executableJar` and install CytoML 2.22.0 as described in the command guide. [Reference files](REFERENCE-GCS.json) · [Public example source](https://github.com/RGLab/flowWorkspaceData/tree/cb0c7218b7259df031ba570621f2f3dca030a494/inst/extdata/diva) · [Command guide](../../facsdiva.md)

To restore the qualified 165-package Linux environment, use `micromamba create -p PREFIX -f cytoml-linux-64.lock`. The lock contains the exact package builds and checksums. [Linux environment](cytoml-linux-64.lock)

Run the three guide commands. Repeat scatter and replay with `--scatter-order swap-height-width`. Use fresh output directories. Replay tests all five non-root gates, including fluorescence polygons and an interval. For independent reference memberships, run the following R code with the same environment, first with recorded labels and then with swapped labels.

```r
library(CytoML)
library(flowWorkspace)
ws <- open_diva_xml("PE_2.xml")
for (prefix in c("direct", "swapped")) {
    swap <- if (prefix == "direct") FALSE else list(`FSC-H`="FSC-W", `SSC-H`="SSC-W")
    gs <- diva_to_gatingset(ws, name="PE", subset=1, swap_cols=swap)
    gh <- gs[[1]]
    print(gh_pop_compare_stats(gh))
    nodes <- gs_get_pop_paths(gs, path="full")
    for (i in seq_along(nodes)) {
        members <- which(gh_pop_get_indices(gh,nodes[i]))
        writeLines(as.character(members),sprintf("%s-%d.txt",prefix,i))
    }
}
```

The verifier independently reads all 58 saved counts and calculates the two percentages from the XML. It compares every replayed event index with the direct CytoML output and every native scatter assignment with the corresponding upstream membership. The comparison retains the differences from the original vendor worksheet and the choice of scatter orientation. Nine control tubes have a saved total of zero. [Comparison script](../../../tools/literature/facsdiva_compare.py) · [Results](QUALIFICATION.json)
