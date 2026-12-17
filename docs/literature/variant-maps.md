# Maps of aggregate variant frequencies

`variant-maps` renders a supplied frequency for one variant and one allele per region.
It uses the original R packages `maps` for world outlines and `sf` for geometry.
Java checks membership and thresholds, runs R, checks the products and records hashes.

## Scope and paper

[R001, Oddsson et al.](https://doi.org/10.1038/s41588-024-01885-6) describe
regional grouping in [Methods, “Variant frequency map”](https://pmc.ncbi.nlm.nih.gov/articles/PMC11387189/).
They assessed ancestry and demographic representativeness and sought groups of
at least 200 people. They combined some small groups with neighboring populations.
[Supplementary Figure 7, PDF page 10](https://pmc-oa-opendata.s3.amazonaws.com/PMC11387189.1/41588_2024_1885_MOESM1_ESM.pdf)
shows global and European maps. It does not provide a numeric table of regional
sample sizes, frequencies and country assignments for reanalysis.

This adapter covers the mapping step. Supply previously reviewed aggregates and
the associated country assignments. Use only data authorized for geographic display.
Do not supply participant records. The command performs no ancestry assignment,
participant grouping, representativeness assessment, allele counting or pooling.
The default filter is an explicit display rule derived from the study's target.
It does not establish representativeness or meet any specific disclosure policy.
The maps have their own framing and color scale.

## Run

Install R with PNG support, [maps](https://cran.r-project.org/package=maps)
and [sf](https://r-spatial.github.io/sf/reference/st_as_sf.html) where permitted.
Use an existing R library or install in a writable library, for example with
`Rscript --vanilla -e "install.packages(c('maps','sf'), repos='https://cloud.r-project.org')"`.
Local builds of sf need its system dependencies including GEOS, GDAL and PROJ.
Set `R_LIBS_USER` before starting Java if using a private R library. Pass a full
path to `--rscript` or a command available on PATH. The adapter runs R with
`--vanilla` and makes no network calls to retrieve map data.

```sh
java -jar omicsmatic.jar variant-maps countries --rscript Rscript --out keys
java -jar omicsmatic.jar variant-maps plot --groups groups.tsv --areas areas.tsv \
  --rscript Rscript --min-n 200 --timeout 300 --out regional-map
```

Use fresh output directories. Prepare tab-delimited UTF-8 inputs. In this
**synthetic** example, the same reviewed northern aggregate covers three countries.

`groups.tsv`

```text
region	variant	people	af
North	rsDemo	1000	0.0125
Island	rsDemo	200	0.005
East	rsDemo	600	0
Pacific	rsDemo	250	0.002
Small	rsDemo	199	0.02
```

`areas.tsv`

```text
country	region
Sweden	North
Norway	North
Denmark	North
UK	Island
China	East
Fiji	Pacific
USA	Small
```

- Use a unique region name per aggregate and the same variant label throughout.
  Include the effect allele in the label if needed. Use unpadded labels of at most
  80 characters without control characters or double quotes.
- Enter `people` as a positive integer and `af` as a fraction between 0 and 1.
  For example, 0.0125 represents 1.25%. Regions with fewer than `--min-n` people
  are omitted with a warning. The minimum itself is included.
- Match country keys from `keys/countries.tsv` exactly, including case.
  Each country can occur once and each region requires at least one country.
  Keys follow the installed maps database and can include separately named territories.
  Choose assignments explicitly. Review the resulting boundaries for the intended use.

## Inspect results and warnings

`membership.tsv` repeats a region's **same aggregate** for each assigned country.
Do not sum its counts. `regions.geojson` has one feature per retained region.
The renderer converts outlines to longitude and latitude, wraps crossing geometries
at the antimeridian, repairs invalid selected polygons with sf and unions members
on the plotting plane. `repairs.txt` identifies repaired country keys when applicable.
Inspect those polygons before using the map.

`world.png` and `europe.png` use the same percentage scale, from zero to the
largest displayed value (0–100% for all-zero data). Gray denotes no mapped data.
`versions.tsv`, `manifest.yaml` and `backend.log` record the runtime and provenance.

**Read stderr, `analysis-status.json` and any `WARNINGS.md` before using results.**
Exit 0 can include omissions, repairs or R diagnostics. Review `backend.log` on success.
If installation is unavailable, leave the analysis skipped until a supported environment is available.

| Exit | Action |
|---|---|
| 3 (SKIP3) | Restore missing input files, point to Rscript and make both packages available to that R installation. Retry in a fresh output directory. |
| 2 (FAIL2) | Check frequency units, group sizes, country keys, assignments, geometry and output paths. Increase `--timeout` in seconds if the log reports a timeout. |

Neither skipped nor failed analyses publish partial maps.

## Verification

```sh
python -I -B docs/literature/variant-maps/verify.py --java /path/to/java \
  --jar /path/to/omicsmatic.jar --rscript /path/to/Rscript \
  --work fresh-validation --receipt new-receipt.json
```

Use Python 3.11 or newer. The verifier checks both PNG sizes, feature attributes,
country assignments, the 199/200-person boundary, zero frequency and failures for
missing R, repeated countries and unknown keys. A separate [R calculation](variant-maps/reference.R)
builds four regions directly from the packages and compares the exported polygons.
Relative symmetric difference on the plotting plane must be below 10⁻⁸ for each.
The comparison uses synthetic data. It does not verify the study's individual-level
analysis or reproduce the published regional estimates.
