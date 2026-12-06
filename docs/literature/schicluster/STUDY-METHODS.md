# scHiCluster imputation in two mammalian brain atlases

The comparison uses all qualifying contacts on the complete 61,431,566 bp chromosome 19 from each of two published mouse brain cells. Native Java and the original scHiCluster 1.3.2 chromosome pipeline both receive the same input Coolers. The two cells were chosen before inspecting imputed values.

| Paper | Named cell | Published annotation | Original whole-cell cis / trans | chr19 cis >2,500 bp | chr19 after coordinate deduplication |
| --- | --- | --- | ---: | ---: | ---: |
| P053, Zemke et al. | CEMBA3C_MOp2C_R1_P1-1-F3-A1 | Primary motor cortex, IT-L23 | 193,123 / 79,290 | 4,152 | 4,024 |
| P061, Liu et al. | 10E_HCV_3C_1-1-K6-A1 | Astro-TE NN | 54,285 / 56,485 | 929 | 825 |

P053's named cell also appears under the identical identifier and counts as L2/3 IT CTX Glut in P061 Supplementary Table 3. The P061 comparison uses a different cell. These represent two individual cells. They do not provide study-wide estimates. [P053 published methods](https://doi.org/10.1038/s41586-023-06819-6) · [P053 GEO supplementary files](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE240297) · [P061 published methods](https://doi.org/10.1038/s41586-023-06805-y) · [P061 Supplementary Table 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC10719113.1/41586_2023_6805_MOESM6_ESM.csv)

## Raw contact verification

Each original NeMO TAR contains a gzipped, eight-column Juicer-short contact table for one cell. The observed cis and trans record counts match the published whole-cell counts in both studies. A further strict cis separation filter greater than 2,500 bp gives 181,526 and 52,070 genome-wide cis contacts, respectively. The tagged `generate-scool` program retains trans contacts, removes duplicate coordinate tuples, and bins each one-based anchor using `(position - 1) // resolution`. Only cis contacts enter the chromosome imputation. The validation driver independently recomputes every raw chr19 pixel from the decompressed contacts and compares it with the upstream scool. The deposited file hashes and counts are in [STUDY-INPUTS.json](STUDY-INPUTS.json). [Original contact-matrix generation](https://github.com/zhoujt1994/scHiCluster/blob/300a134b8fb0b5a7ad2bf3d445908e9c388c3cb6/schicluster/cool/scool.py) · [Authors’ mm10 sizes](https://github.com/lhqing/wmb2023/blob/ba30726842f200bc320d7cca0417ebe2d96fba61/mapping_pipeline/snm3C_example/mm10.main.chrom.sizes)

## Imputation settings and independent comparisons

Both papers describe Gaussian convolution with pad 1 and random walk with restart. They give three output distances. The exact denoising window, stride and minimum retained value for each paper's run were unavailable. The table records the parameters of this reconstruction. At 100 kb and 25 kb the window spans the complete chromosome. At 10 kb the window and stride follow an upstream neural imputation example. The output distance limits which entries are retained. It has a separate role from the computational window.

| Intended use | Resolution | Bins on chr19 | Paper output distance | Reconstruction window / stride |
| --- | ---: | ---: | --- | --- |
| Compartments | 100 kb | 615 | Whole chromosome | 500 Mb / 500 Mb |
| Domain boundaries | 25 kb | 2,458 | 10.05 Mb | 500 Mb / 500 Mb |
| Loops or interactions | 10 kb | 6,144 | 5.05 Mb | 30 Mb / 10 Mb |

The comparison uses untransformed counts, standard deviation 1, restart probability 0.5, tolerance 0.01 and minimum retained value 0.00001, following the tagged pipeline's defaults for these options. The original comparator runs `hic-internal impute-chromosome` and `hic-internal aggregate-chromosomes` from version 1.3.2. The comparison checks chromosome length, every bin boundary, every reported pixel coordinate, and every matrix value on the union of the stored pixels. Absolute tolerance is 0.000002 with an additional relative tolerance of 0.00002. Any differing pixel support is recorded separately and fails this qualification. [Tagged pipeline](https://github.com/zhoujt1994/scHiCluster/blob/300a134b8fb0b5a7ad2bf3d445908e9c388c3cb6/schicluster/impute/snakemake.py) · [Upstream neural imputation example](https://github.com/zhoujt1994/scHiCluster/blob/master/doc/schicluster/Tan2021/imputation.md)

## Output availability

The authors describe individual imputed Coolers and aggregated CoolDS datasets. The public NeMO processed release examined contains 171,418 per-cell contact archives. We found the original contact inputs for both selected cells. The browser's download page supplies subclass-level imputed profiles at 10 kb and 100 kb. The three public archives in that directory are `Q.10K.tar.gz` (149,802,243,856 bytes), `Q.100K.tar.gz` (21,011,770,123 bytes), and `Raw.100K.tar.gz` (10,209,521,891 bytes). The smallest P061 subclass in Supplementary Table 3 contains 21 cells. A subclass profile therefore cannot serve as exact truth for an individual cell. The original-code replay provides the same-cell numerical comparator. The 25 kb output and matching individual imputed Coolers were unavailable in the examined releases. [NeMO processed release](https://assets.nemoarchive.org/dat-vaik5un) · [Authors’ download inventory](https://github.com/lhqing/wmb-browser/blob/0ecae1bd393e3a55a53bdf22e1c4a6288521c0c2/wmb_browser/assets/download_content.md) · [Subclass archive listing](https://data.nemoarchive.org/biccn/grant/u19_cemba/ecker/epigenome/cellgroup/m3C-seq/mouse/processed/counts/)

### Published P053 loop calls

Zemke et al. also applied scHiCluster's `call_loop` to cluster-level 10 kb matrices. Supplementary Tables 22–25 provide distinct union-loop identifiers, both genomic anchors and comma-separated cell-type annotations. The tables contain 515,049 human loops, 790,060 macaque loops, 640,388 marmoset loops and 449,128 mouse loops. The study table verifier reads the four individual ZIP entries with bounded HTTP ranges, checks the ZIP CRC and SHA-256 of each complete uncompressed table, and counts the union identifiers and cell-type assignments. [Published table receipt](STUDY-LOOP-TABLES.json) · [Original supplementary ZIP](https://pmc-oa-opendata.s3.amazonaws.com/PMC10719095.1/41586_2023_6819_MOESM3_ESM.zip) · [Authors’ downstream loop conservation scripts](https://github.com/ejarmand/comparative_epigenomic_motor_cortex/tree/main/04_boundary_and_loop/scripts/loop_levels)

**Study loop-caller replay remains pending.** The released tables describe called loops. The source data examined did not supply the matching cluster-level E, E2, T and T2 input matrices needed to regenerate these calls with the original caller. The single-cell comparison verifies imputation, an earlier step in that analysis.

## Rerun

Use a new private analysis directory, the pinned upstream environment and the tested project JAR. The preparation command downloads only the two selected source archives, the chromosome-size table and two metadata tables. The analysis writes derived matrices locally.

```sh
driver=tools/literature/schicluster/study_validate.py
py=/home/joehanesr/.local/opt/omicsmatic/schicluster/1.3.2/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
"$py" -B "$driver" prepare "$study_dir"
for paper in P053 P061; do
  for resolution in 100000 25000 10000; do
    "$py" -B "$driver" original "$study_dir" --paper "$paper" --resolution "$resolution"
    "$py" -B "$driver" compare "$study_dir" --paper "$paper" --resolution "$resolution" --jar "$jar"
  done
done
"$py" -B "$driver" summarize "$study_dir"
```
