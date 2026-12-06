# WashU Epigenome Browser

The project provides native regional queries, portable local data hubs and an adapter to the original WashU browser. The lymphoma paper reports WashU version 54.0.4. The type 2 diabetes paper identifies its Roadmap chromatin-state model and assembly. A separate cortical atlas uses the comparative browser to align tracks across species. [Lymphoma study](https://doi.org/10.1038/s41588-023-01561-1) · [Diabetes study](https://doi.org/10.1038/s41588-024-01947-9) · [Cortical atlas](https://doi.org/10.1038/s41586-023-06819-6)

A fourth study credits WashU and IGV for plotting a chromosome 2 chromatin profile and separately identifies WashU-hosted EpiMap as a source of ChIP-seq tracks. The developing-glia study shared its results through a saved WashU session. [Developing-glia study](https://doi.org/10.1038/s41586-026-10987-6) · [Chromatin-state study](https://doi.org/10.1038/s41586-025-09890-3) · [Source roles across the catalog](PAPERS-SOURCE-ROLES.json) · [Paper figures and comparisons](PAPERS.md)

### Coordinates and assemblies

The original parser treats a colon position such as `chr7:128323039-128323039` as one base, using one-based inclusive coordinates. Its equivalent BED interval is `chr7 128323038 128323039`. OmicsMatic accepts both conventions and writes zero-based, half-open intervals. Use the assembly and chromosome names of the selected track. For P126 the paper used the GRCh38 lift of the 12-mark, 25-state Roadmap data. P089's main GRCh38 contact figures and its GRCh37 4C-bait design data require separate coordinates. [Original position parser](https://github.com/lidaof/eg-react/blob/97a18543afb410c8b03785a37bd22c88082a45e9/frontend/src/model/interval/ChromosomeInterval.ts)

### Chromatin states and variants

```sh
java -jar omicsmatic.jar washu states --genome hg38 --tracks hub.config.json --region chr7:128323039-128323039 --out variant-state
java -jar omicsmatic.jar washu states --genome hg38 --tracks hub.config.json --loci windows.bed --markers variants.bed --out atlas
```

Open `view.html` locally to inspect the state bands, select a locus, zoom and filter tracks. Markers use their original BED coordinates. The visible-feature table reports the underlying intervals. `states.tsv` lists every overlapping input feature, its unmodified state code, configured label and color. `coverage.tsv` gives union coverage, summed overlap and gaps for every query and track. Repeated and overlapping annotations retain separate rows. When provided, `markers.tsv` also identifies markers without an annotation in the requested window. The native tables retain every overlap at the requested loci, including features too narrow to display individually at a given zoom.

The command accepts a single categorical `--bed` with optional `--categories` JSON, or a WashU local hub with `filename`, `name`, `type` and `options.category`. In a remote hub, `--track-root DIR` locates the local copy by URL basename. Restore uniquely named files or use explicit local filenames when sources have the same basename. A BGZF track with a sibling `.tbi` index is queried by chromosome and interval. Plain and gzip files are streamed. Numeric category keys remain strings. Unconfigured categories retain the original browser's blue fallback. [Track types](https://epigenome.readthedocs.io/en/latest/tracks.html) · [Data-hub syntax](https://epigenome.readthedocs.io/en/latest/datahub.html)

### Prepare a local hub

```sh
java -jar omicsmatic.jar washu prepare-hub --genome hg38 --bed states.bed --type categorical --name Islet --categories state-colors.json --out local-hub
```

The command sorts intervals, preserves duplicate records and original BED fields, and writes BGZF, a matching BED tabix index, and `hub.config.json`. Give it `--tracks HUB.json` to prepare multiple tracks together. It supports categorical, BED and long-range text tracks. Source/RGB category options and track order are retained. A WashU browser user can select the prepared folder with **Add Local Hub**. [Original local-hub instructions](https://epigenome.readthedocs.io/en/latest/local.html)

### Contact maps

```sh
java -jar omicsmatic.jar washu contacts --hic sample.hic --genome hg38 --region chr18:62993557-63447650 --bin-size 10000 --normalization KR --out bcl2
java -jar omicsmatic.jar washu longrange --bed loops.bed.gz --genome hg19 --region chr9:36800001-37000000 --out loops
```

To query an indexed long-range track from a saved remote session, also pass `--index loops.bed.gz.tbi`. That mode uses the first anchor’s interval overlap; at high density it applies the original browser’s 100,000-record selection before parsing mate positions. The plain-text mode reproduces the original text reader’s bin-based candidate selection. [Contact-query behavior](NATIVE-CONTACTS.md)

Inspect the reported resolution, normalization and assembly support in the manifest. The tabular contact scores are separate from graphical score limits such as the 10–200 color range in the lymphoma figures. Enter the normalization used for your comparison. A missing normalization vector is marked in the results according to the original reader's fallback.

### Compare genomes

```sh
java -jar omicsmatic.jar washu align-region --genome hg38 --query-genome rheMac10 --alignment hg38_rheMac10_axt.gz --region chr7:114100001-114150000 --width 1000 --out orthologous-region
```

Supply the original WashU BED4 genome-align track. `alignments.tsv` lists each overlapping alignment block, the primary interval clipped to the viewport, the projected query interval, strand and mode. The original fine mode counts ungapped query bases in the aligned slice. `fine.tsv` retains both gapped strings and their column bounds. Rough mode uses the original approximate offsets, including its endpoint behavior on reverse alignments. Auto mode switches to fine below 10 bases per drawable pixel. Set `--width` to the pixel width of the track area in the browser, excluding the legend, or select `--mode fine|rough` explicitly. The table projects individual blocks. The original browser also places and groups tracks for display. [Original alignment calculation](https://github.com/lidaof/eg-react/blob/97a18543afb410c8b03785a37bd22c88082a45e9/frontend/src/model/alignment/AlignmentSegment.ts)

### Verified results

The original-render adapter and an independent launch of WashU 54.0.4 produced the same track values, geometry and pixels for all 11 tested views. The comparison covers 16,828,000 pixels from the two runs of the software. Comparisons with published figures have their own coordinate, version and display-setting uncertainties. [Original browser comparison](ORIGINAL-COMPARISON.json) · [Verified runtime and independent rebuild](ORIGINAL-RUNTIME.json)

For the type 2 diabetes study, the native Java queries matched every interval, state label and color in 2,874 rows from three queries across 127 epigenomes. Rebuilding the track indexes preserved all 381 track-by-query results. The four tissues highlighted in the published inset also matched their source-state labels and colors in the offline viewer. [Hub, interval and interactive viewer checks](NATIVE-HUB-VIEW.json)

For the 4D Nucleome study, Java reproduced all 40 state intervals in the authors’ archived H1 SPIN track and their clipped coordinates across 37,704,121 bases. The historical state track agreed with 861 of 960 sampled columns in the printed figure. The alternative 4DN track agreed with 558. [Native comparison](NATIVE-H1-HISTORICAL.json) · [Historical source comparison](STUDY-H1-HISTORICAL.json)

### Original browser and recovery

```sh
java -jar omicsmatic.jar washu render-original --hub hub.config.json --genome hg38 --region chr7:128318039-128328039 --runtime-dir /path/to/washu-54.0.4 --out browser
java -jar omicsmatic.jar washu render-original --session saved-session.json --url-map tracks.tsv --runtime-dir /path/to/washu-54.0.4 --out restored
```

For a partially available hub or session, pass `--select-tracks selected.tsv`. Its single column `track_index` uses one-based positions in the saved track order. The renderer records omitted tracks. Use `--url-map tracks.tsv` to resolve saved URLs to restored files on the rendering host.

The original browser is separately provisioned on Linux. Installation and a generation-pinned restore of the public test inputs are available with the setup script and reference receipt. [Installation and render example](ORIGINAL.md) · [Reference restore commands](ORIGINAL-REFERENCES.json)

**Exit 3 means a prerequisite is unavailable.** Read `WARNINGS.md`, restore the named file, index or original runtime, and retry with a new output directory. **Exit 2 means the query or runtime failed.** Check the assembly and coordinate convention, selected track type and upstream diagnostics. Successful queries with partial coverage or upstream fallback retain their results and a warning. Existing output directories are preserved.

The published WashU validation recovered 48.54 GiB of measured free space across Windows and Linux. The per-host receipts identify the removed temporary files, verified reference generations and retained study outputs. [Cleanup and recovery record](CLEANUP.json)
