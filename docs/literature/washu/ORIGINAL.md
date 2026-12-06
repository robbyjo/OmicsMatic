# Original WashU browser 54.0.4

`washu render-original` runs the Washington University browser in local Chromium. The production Java application launches a separately installed, verified copy of the upstream frontend. Its ruler, genome navigator, track renderers, genomic file parsers and comparative layout run in the original application. The upstream software permits noncommercial use and requires its notices and citation. [Upstream source and license](https://github.com/lidaof/eg-react/tree/97a18543afb410c8b03785a37bd22c88082a45e9) · [Li et al., 2019](https://doi.org/10.1093/nar/gkz348)

## Restore and render

On Linux x86-64, restore the tagged source archive and Node.js 16.20.2 from the exact generations in [ORIGINAL-REFERENCES.json](ORIGINAL-REFERENCES.json). The installation uses Python 3.12, the source package lock, the separate compiler lock, and Playwright 1.55.0. It fetches the pinned npm/Python dependencies and Chromium headless shell. The installed browser renders track files offline. Choose empty build and runtime directories.

```sh
python3 tools/literature/washu/original_install.py \
  --source-archive eg-react-54.0.4.tar.gz \
  --node-archive node-v16.20.2-linux-x64.tar.xz \
  --release src/main/resources/org/jlinalg/washu/release.json \
  --work /tmp/washu-build --prefix "$HOME/.local/opt/omicsmatic/washu/54.0.4"
```

For the complete released chr22 control, restore `test_chr22.hic` from the reference manifest into the same directory as this `hub.json`.

```json
[
  {"type":"ruler","name":"Ruler"},
  {"type":"hic","name":"Released chr22","url":"test_chr22.hic","options":{"binSize":10000,"normalization":"NONE","displayMode":"heatmap","fetchViewWindowOnly":true}}
]
```

```sh
java -jar omicsmatic.jar washu render-original \
  --runtime-dir "$HOME/.local/opt/omicsmatic/washu/54.0.4" \
  --hub hub.json --genome hg19 --region chr22:22000001-23000000 --out chr22-view
```

This control returned 346 contacts and a rendered 10-kb heatmap. `browser.png` contains the original navigator and track rows. `rendered-tracks.tsv` gives each row's source record count, genomic overlap, size and rendering surface. `render-audit.json` also records actual source requests, genomic view, alignments and off-site requests the offline renderer blocked. `session.json` preserves the selected input configuration. Original genomic positions written as `chr:start-end` are 1-based closed. Whitespace-delimited BED coordinates are 0-based half-open. A query-genome signal track uses its source alignment's query interval. Counts for contact tracks require both anchors in the visible interval. The browser may fetch a larger window for smooth navigation.

Use `--session saved.json` to restore its assembly, navigation coordinates, track order and options. An explicitly supplied `--region` overrides its saved location through the original URL parameter. Supply `--url-map mapping.tsv` with the header `url<TAB>path` and files beneath `--track-root` for released remote tracks. Tabix-backed files need their original indexes. Select original 1-based row indices with `--select-tracks selection.tsv` and its single `track_index` header. The audit records omitted track names and reasons. An unavailable selected URL or original gene-annotation query identifies the missing resource with exit 3. For a gene API track, restore the exact upstream JSON response for the requested assembly, gene table and expanded interval under its full URL. The local renderer blocks automatic external requests. The optional hic-straw normalization-index service receives a local cache miss, which selects its own in-file index parser. Large hubs extend the requested screenshot height so the last visible row is included.

## What was reproduced

The final 11 original and packaged runs agreed on ordered source records, viewport coordinates, track geometry, resolutions and displayed alignment extents. All 16,828,000 decoded pixels agreed, and every paired PNG had the same checksum. Both drivers used the same verified Chromium version and local data bytes. A fresh installation rebuilt all 56 application and source-identity files and reproduced the chr22 original PNG. The scientific comparisons are against a direct execution of this browser version. Paper settings omitted by the publishers remain uncertain. [Scientific comparisons](ORIGINAL-COMPARISON.json) · [Runtime](ORIGINAL-RUNTIME.json) · [Failure and recovery controls](ORIGINAL-DIAGNOSTICS.json)

| Source | Validated original view |
| --- | --- |
| P003 | H1 chromosome-2 SPIN and signed PC1 tracks at Fig. 7f, with 25 state intervals and 1,509 PC1 rows overlapping the view. The authors credit WashU and IGV. |
| P046 | The deposited hg38 session's saved chr11 interval and four selected cell-type longrange tracks. The data sources returned 69, 66, 51 and 120 interactions. The saved session has 35 tracks. |
| P053 | Seven displayed macaque, marmoset and mouse alignment intervals across three genuine human windows. An additional ETV1 panel includes real human and macaque cortical ATAC signal, with 674,965 and 606,108 overlapping records on their respective axes. |
| P089 | The paper names v54.0.4. Its three printed GRCh38 windows on chromosomes 12, 18 and 9 had 1,596, 4,277 and 25,984 both-anchor contacts at the control's declared 5-kb resolution and NONE normalization. |
| P126 | All 127 released Roadmap categorical state tracks, plus ruler, at the stated GRCh38 window produced 7,636 source records and 2,473 in-view intervals. The 1400 × 3520 PNG includes all 128 rows. The paper does not state its browser release. |

The historical source uses a Webpack 4 worker plugin with a Webpack 5 Create React App compiler. The restore helper uses a separate compatible worker compiler and the locked Webpack 5 instance, restores browser polyfills, and serves the original worker's three relative script imports. The original frontend and genomic parsers are unchanged at the pinned revision. The installed browser occupies about 500 MiB. Its asset manifest and the Chromium binary were checked independently in two installations.
