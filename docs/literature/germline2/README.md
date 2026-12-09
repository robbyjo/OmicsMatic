# GERMLINE2 identity-by-descent segments

Use GERMLINE2 on a phased panel to find pairs of people or haplotypes sharing long matching segments. Both commands take one chromosome at a time. Supply an Oxford HAPS file, its matching two-header-row SAMPLE file, and a genetic map for the same chromosome and genome build. The map has physical position in column 1 and cumulative centimorgans in column 3.

```sh
omicsmatic germline2 call --haps chr22.haps --sample cohort.sample \
  --map chr22.map --min-cm 1 --gaps 1 --out java-segments

omicsmatic germline2 original --g2 /path/to/g2 \
  --haps chr22.haps --sample cohort.sample --map chr22.map \
  --min-cm 1 --gaps 1 --out upstream-segments
```

Choose a new output directory for each run. Read `segments.tsv` for the two IDs, physical endpoints, genetic length, number of words and gap count. The default mode allows a person's matching haplotype to change between 64-marker words. Set `--haploid true` to track individual haplotypes throughout each segment. [Native method, options and output conventions](NATIVE.md) · [Original v1.0 installation, binary format and validation](ORIGINAL.md)

**Warnings and recovery.** An empty result can be genuine. Check the phased sample order, retained marker count, map units, minimum segment length and warnings. The caller ignores the final incomplete 64-marker word. Diploid results can include a person's two homologues. An unsigned gap count can wrap at the chromosome end. Preserve those records and consult the run warnings before calculating gap statistics. An unavailable upstream executable produces a skip with installation instructions. [Native behavior and limitations](NATIVE.md) · [Original runtime setup](ORIGINAL.md)

The ancIBD study reported zero GERMLINE2 segments among four downsampled ancient samples. Its supplement describes classic GERMLINE separately. The authors’ public data let us test six other ancient individuals from Hazleton. At 4 cM and one allowed gap, both commands returned the same 24 between-person calls on the chromosome 20 target panel. All 24 were at least half covered by a same-pair ancIBD example interval, while they covered less than half of each of the seven long reference intervals. [Paper-specific results and unavailable benchmark inputs](PAPERS.md)

The public chromosome 22 controls below measure recoverability when a known modern human haplotype tract is copied and its phase labels are changed at specified intervals. [Study](https://doi.org/10.1038/s41588-023-01582-w) · [Supplementary Note 10](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/41588_2023_1582_MOESM1_ESM.pdf#page=27) · [Human transmission controls](CEU.md)
