# Replaying the three saved ped-sim simulations

The published ancIBD run notebook preserves random seeds for a parent–offspring pair, full siblings and sixth-degree relatives connected through full siblings. We reconstructed the pedigree definitions from the printed generation, branch and individual IDs and founder counts. Both traceable executables produced byte-identical segment files for each seed. In the deposited Figure 3b workbook, all nine numerical fields matched for the 201 identified pairs across these three classes. Counts matched exactly. The absolute tolerance on lengths was 0.00001 cM. The other 700 deposited rows have no recovered seed. [Source notebook](https://github.com/hringbauer/ancIBD/blob/96cba990b29fde5b0e2a8275a05463a34e86e898/notebook/pedsim/run_pedsim.ipynb) · [Version 1.1.16 receipt](RUN-1116.json) · [Version 1.4 receipt](RUN-14.json) · [Numerical comparison](SEED-COMPARISON-HISTORICAL.json)

| Relationship | Recorded seed | Raw segment rows | Deposited pairs matched across nine fields | Pairs retained after marker filtering |
| --- | ---: | ---: | ---: | ---: |
| Parent and child | 3075670188 | 4,400 | 1 of 1 | 1 |
| Full siblings | 3038461378 | 11,638 | 100 of 100 | 100 |
| Sixth-degree relatives | 1933301268 | 703 | 100 of 100 | 99 |

The workbook reports 22 parent–child segments above 12 cM totaling 3,346.298892 cM. After applying the notebook’s density filter, the Java command and the independent checker both returned the saved notebook value of 20 segments totaling 3,174.062140 cM. For the distant-relative pair numbered 60, one raw segment of 4.837857 cM was long enough to retain the unfiltered pair. Its workbook maximum was zero because the maximum is taken over segments longer than 8 cM. [Numerical comparison](SEED-COMPARISON-HISTORICAL.json) · [Upstream summary source](https://github.com/hringbauer/ancIBD/blob/96cba990b29fde5b0e2a8275a05463a34e86e898/package/ancIBD/IO/ind_ibd.py)

## Marker coverage

The genetic map used for gene dropping is the Bhérer GRCh37 sex-specific map, with Campbell parameters for crossover interference. Marker filtering is a second operation. The authors’ 22 lists of requested positions contain 1,100,313 rows and reproduce 39 of the 44 saved HDF chromosome endpoints at their printed precision. The public v51.1 HDF allele-frequency exports preserve 1,094,857 marker rows, including 4,406 duplicate positions. Joining those positions in original row order to the AADR v54.1 map reproduces all 44 endpoints. The actual v54.1 HDF interiors remain unavailable for a byte-level comparison. [Genetic map](ORIGINAL-REFERENCES.json) · [Requested positions](MARKER-GRID.json) · [HDF-derived grid](ORIGINAL-MARKER-GRID.json)

Using this HDF-derived grid, Java and an independent Python implementation agreed on all nine fields for every one of the 200 retained study pairs. Both omitted the remaining distant-relative pair after the density filter. Relative to the raw workbook, all nine values remained equal for 54 distant-relative pairs. Every sibling pair changed in at least one field. The two sets of summaries support different uses of these simulations in P078 and P025. [Marker-filtered results](SEED-COMPARISON-HISTORICAL.json) · [Two-paper figure comparison](PAPERS.md)

Across the 200 pairs retained by both approaches, 133 changed in segment count or total cM above 12 cM after marker filtering. At a tolerance of half a PDF point, all 100 recovered filtered sibling coordinates and the filtered parent coordinate fall on blue marks in P078 Figure 3b. Only 17 of those 101 unfiltered workbook coordinates fall on blue marks. For the 99 retained distant relatives, both sets of coordinates fall on visible ink in a densely occupied area. [Seeded figure comparison](SEEDED-FIGURE.json)

The historical HDF5 writer stored genetic positions as single-precision numbers. Converting every reconstructed marker to IEEE 754 binary32 gave byte-identical Java summary tables for the three tested seeds. [Precision comparison](MARKER-PRECISION.json) · [Historical HDF5 writer](https://github.com/hringbauer/ancIBD/blob/96cba990b29fde5b0e2a8275a05463a34e86e898/package/ancIBD/IO/h5_modify.py)

The 22 HDF allele-frequency tables can also be restored from two verified cloud objects. Restore chromosome 3 and unpack the 21-chromosome ZIP into the same directory, retaining the original `data/afs/` layout. For this layout, pass that directory to `--source` and pass `--verified-receipt docs/literature/ped-sim/ORIGINAL-MARKER-GRID.json` when building the grid. [HDF table generations and restore commands](MARKER-AF-REFERENCES.json) · [AADR map and requested-position generations](MARKER-REFERENCES.json)

## Reproduction

Restore the public workbook and notebook specified in the P078 reference manifest, the genetic map and interference table specified in the original reference manifest, and the AADR map and HDF-derived position sources. Use the build receipt to identify the tested JAR and the original installation guide for either traceable upstream release. The study supplement also names version 1.0.6, whose source has not been identified. The original adapter reports SKIP3 when requested to run that version. [Study inputs](P078-REFERENCES.json) · [Original installation](ORIGINAL.md) · [Build receipt](BUILD.json)

Run the following from a checkout with the Python scripts on the command path or replace the script names with their paths under `tools/literature/ped-sim/`. The workbook export requires R and readxl.

```sh
python3 seeded_replay.py --exe /path/to/ped-sim --version 1.1.16 --map refined_mf.simmap --interference nu_p_campbell.tsv --out seeded
Rscript -e 'options(digits=17); x <- readxl::read_excel("41588_2023_1582_MOESM6_ESM.xlsx",sheet="Table2_3b"); write.table(x,"figure3-table2.tsv",sep="\t",quote=FALSE,row.names=FALSE)'
python3 original_historical_grid.py --aadr aadr_v54.1_1240K_public.snp --source public-vignette.zip --notebook process_pedsim.ipynb --output historical-grid.tsv --receipt grid-check.json
java -jar omicsmatic.jar ped-sim summarize --format original --markers historical-grid.tsv --segments seeded/parent.seg --out historical-parent
java -jar omicsmatic.jar ped-sim summarize --format original --markers historical-grid.tsv --segments seeded/sib.seg --merge-adjacent --out historical-sib
java -jar omicsmatic.jar ped-sim summarize --format original --markers historical-grid.tsv --segments seeded/av5.seg --out historical-av5
python3 seed_compare.py seeded figure3-table2.tsv historical-grid.tsv --package-prefix historical-
```
