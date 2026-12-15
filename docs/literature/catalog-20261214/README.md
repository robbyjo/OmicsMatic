# Omics and GWAS methods in 250 papers

The bibliography contains 66 papers from *Nature*, 104 from *Nature Genetics* and 80 from the *American Journal of Human Genetics*. The selection window runs from 14 December 2023 through 14 December 2026. The selected papers’ first-publication dates range from 14 December 2023 through 2 October 2026. [Bibliography](papers.tsv)

The methods table links 3,725 observations to 250 papers, covering 905 distinct software, method and resource labels and 3,549 distinct paper–label pairs. Use `paper_id` to join the tables. A paper can contribute multiple rows for a tool when it reports different operations or editions. [Paper methods](tool-uses.tsv)

The `use_summary` column describes what the cited source establishes. Some studies analyze genotypes imputed before the study, and some list a package without describing a particular function. The evidence section and source URL locate the underlying article, supplement or publicly released analysis code. A blank primary version field means the observation did not establish an edition. A separate table contains 74 independent version citations from sources such as released code and reporting forms. Its `observation_row` is the one-based data row in the distributed methods table, excluding the header. [Additional version evidence](version-evidence.tsv)

The [implementation index](implementation-status.tsv) gives the catalog status, paper count and observation count for each label in the cumulative project checkout. A validated native subset covers named operations and can also have an upstream adapter. A validated family alias shares an implementation with another label. Missing and pending-review labels remain visible. [CCPlotR command guide](../../ccplotr.md)
