# Spatial gene-expression concordance

`matplotlib spatial-concordance` draws one signed bar per gene and marks supplied adjusted P values. In Figure 3f of the human thymus atlas, bar height measures how similarly a gene varies along the cortex-to-medulla axis in fetal and paediatric tissue. The source table supplies the cosine and the Bonferroni-adjusted two-way ANOVA tests. A high positive cosine means the centered spatial profiles have similar shapes. A negative cosine means their directions oppose one another. [Yayon et al., Figure 3](https://www.nature.com/articles/s41586-024-07944-6/figures/3)

## Reproduce the published bars

Obtain the 225,960-byte Figure 3 source workbook and run the converter from the repository root. It verifies SHA-256 `715a0f0b6dfff06c5aeb102b349a4a9ffc251327ad163608006de5b42e341903` and exports the two Figure 3f worksheets. [Publisher source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11578893.1/41586_2024_7944_MOESM7_ESM.xlsx) · [Workbook converter](../../../tools/literature/matplotlib_r025.py)

```sh
python tools/literature/matplotlib_r025.py --workbook 41586_2024_7944_MOESM7_ESM.xlsx --out r025-input
java -jar omicsmatic.jar matplotlib spatial-concordance --summary r025-input/summary.tsv --out r025-figure3f
java -jar omicsmatic.jar matplotlib spatial-concordance --summary r025-input/summary.tsv --markers all --out r025-notebook
```

The summary accepts the published headers or `gene, cosine, interaction_p_adj, bin_p_adj, age_p_adj` as separate tab-delimited columns. The operation preserves the gene order and uses the adjusted P values directly. The default displays age-by-bin interaction markers at zero, as described in the caption. The notebook adds bin and age-group effects at −1.1 and −1.3. Select `--markers all` to draw these rows. Adjusted P values ≤0.001, ≤0.01 and ≤0.05 receive marker diameters of 10, √75 and √50 points, respectively, using the first threshold met. Larger P values leave no marker. Missing P values are reported separately. [Authors’ plotting function, cell 30](https://github.com/Teichlab/thymus_spatial_atlas/blob/24c1a479f19d3847e5c0a307d43fe8b051fd6817/manuscript/ManuscriptFigures/Figure3_4/Step_3_visium_Conise_and_anova_model-github.ipynb)

`spatial-concordance.svg` contains the bars and significance markers. `bars.tsv` gives heights, positions, widths and RGB colors. `markers.tsv` reports the disposition of every selected test. The native figure uses its own labels and layout. Published bar heights ranged from −0.82925355 to 0.99284744, with 60 of the 65 positive. Twenty genes received an interaction marker. The notebook setting added 56 bin and 50 age markers. All 65 data rows and eleven columns of the Figure 3f statistics matched Supplementary Table 5 cell for cell. [Supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC11578893.1/41586_2024_7944_MOESM4_ESM.zip)

## Compute concordance from measured profiles

Supply a long table with `gene, sample, group, bin, expression` and name the two groups. Provide expression in the intended analysis units. Multiple observations within a gene, sample, group and bin are averaged first. The command takes the median across sample means within each group and bin. It centers each profile on its group's mean of the observed bin medians, fills missing opposing bins with zero after centering, and computes the cosine. A zero-norm centered profile yields zero. The command warns about missing bins and zero-norm profiles. `profiles.tsv` shows sample counts, medians, centered values and filled bins. `bars.tsv` retains the published cosine alongside the recomputed height. The ANOVA results remain the supplied values. [Authors’ profile calculation, cells 21–25](https://github.com/Teichlab/thymus_spatial_atlas/blob/24c1a479f19d3847e5c0a307d43fe8b051fd6817/manuscript/ManuscriptFigures/Figure3_4/Step_3_visium_Conise_and_anova_model-github.ipynb)

```sh
java -jar omicsmatic.jar matplotlib spatial-concordance --summary r025-input/summary.tsv --profiles r025-input/aggregate-profiles.tsv --group-a fetal --group-b paediatric --markers all --out r025-aggregate-sensitivity
```

The released profile worksheet contains one aggregate value per gene, bin and group. The converter labels these rows `published_aggregate`. Using its 1,300 values gives a sensitivity analysis because the sample-level means used to compute the published bars are absent from this worksheet. The 65 aggregate-derived cosines correlated 0.88052 with the reported cosines. Two changed sign. The mean absolute difference was 0.12371 and the maximum was 0.73311.

## Numerical validation

The two original aggregate workbooks are retained as a source reference under generation `1797283421627684`. The 61,862-byte bundle has SHA-256 `b3617e90a6beebfc230579ef02060878ab28447045631127470345d1835e933f`. Both workbooks and the exact generation passed complete readback. The source gives credit to Yayon et al. under CC BY 4.0. [Article and license](https://www.nature.com/articles/s41586-024-07944-6)

The ordinary Java command, JAR SHA-256 `7383dca8551337120ecfdd7d2cce341e49fe47c64c98e4d904f1ed596483f0d8`, ran both published-summary settings and the aggregate-profile sensitivity. Against the authors’ actual bar and line objects in Matplotlib 3.8.4, all 195 bar positions, widths and bases agreed. All 272 displayed markers matched in position and diameter. The published heights agreed exactly. The largest difference in a recomputed height was 5.56 × 10⁻¹⁶, and the largest RGB-channel difference was 4.17 × 10⁻¹⁶. The unchanged plotting function constructed all bars and points, then raised a `ValueError` when attaching its colorbar without specifying an axes. The comparison used the objects already constructed. The native SVG rendered all three cases. The pinned notebook SHA-256 is `11a17a5cd858f5a9d9e001a639ea72488727f965475f3c3d1d8e8f6c3cc7869b`. [Matplotlib color normalization](https://matplotlib.org/3.8.4/api/_as_gen/matplotlib.colors.Normalize.html)
