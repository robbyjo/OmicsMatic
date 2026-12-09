# Native GERMLINE2 segment calls

`germline2 call` detects shared haplotype segments on one chromosome with the GERMLINE2 v1.0 seed-and-extend algorithm. The caller groups the retained markers into consecutive words of 64. Matching words seed or extend a candidate between two haplotypes. In the default diploid mode either person's matching haplotype may change between words within the segment. Haploid mode keeps the two haplotypes of each person separate. [Tagged algorithm](https://github.com/gusevlab/germline2/blob/502d2bde29a0f747ecee86d667cfa24c423043a1/g2.cpp) · [Original documentation](https://github.com/gusevlab/germline2/tree/v1.0)

```sh
omicsmatic germline2 call --haps chr1.haps --sample cohort.sample \
    --map chr1.map --min-cm 0.9 --out chr1-segments
```

Use one sorted Oxford HAPS file with chromosome, marker ID, position, two single-character allele labels and two phased 0/1 alleles per individual. The C++ input routine reads each allele label as a single character. Recode longer labels before replaying both callers, preserving every 0/1 genotype and its allele assignment. Provide the corresponding Oxford sample file with two header rows. The second ID field identifies each individual in the output. The map requires sorted nondecreasing physical positions in its first column and cumulative cM in its third. Additional fields are ignored. Coordinates between knots use linear interpolation. Coordinates outside the map use the nearest endpoint’s distance.

| Option | Default | Effect |
| --- | ---: | --- |
| `--min-cm` | 1 | Include segments at or above this genetic length. |
| `--gaps` | 1 | Keep a candidate alive through this many consecutive unextended words. |
| `--maf` | 0 | Keep markers in the inclusive allele-frequency interval from the threshold to one minus the threshold, then form words. |
| `--dynamic` | 0 | When positive, split a seed with more than this many haplotypes by the next buffered word. The buffer holds up to ten words. |
| `--skip` | 0 | Skip new seeding when distinct words divided by haplotypes is at or below this threshold. Extend active candidates to the current word. |
| `--haploid` | false | Keep labels such as `sample.0` and `sample.1` separate throughout each call. |

Frequency thresholds and minimum cM use single-precision settings as in the original executable. Segment length uses the genetic distance between the first and last retained markers of the interval. Text output reports six significant digits. `segments.match` contains the original seven data columns. `segments.tsv` adds a header naming both IDs, start bp, end bp, length cM, spanned words and gaps. Hash iteration can change record order between implementations. Compare complete multisets, including repeated records.

**Review the run manifest and warnings before interpreting the results.** A terminal incomplete word contributes no seeds or endpoint extension. Same-person matches between homologues can appear in diploid mode. At chromosome end, g2 subtracts the gap allowance from its unsigned gap counter even when the final run contains fewer gaps. The raw output can therefore contain 4,294,967,295 with the default gap allowance. Exclude wrapped gap counts from summaries and retain the reported endpoints. A valid panel with no qualifying intervals produces an empty match file and a warning.

Java uses collision-free 64-bit pair keys. The original executable's 32-bit pair encoding can overflow above 65,536 effective units. An effective unit is a person in diploid mode or a haplotype in haploid mode. Smaller panels are appropriate for direct cross-runtime comparisons. The manifest stores input hashes, settings, discarded terminal-marker counts, skipped words, segment counts, self matches and wrapped gaps. A missing input produces SKIP3. A malformed or unsorted panel produces FAIL2. Correct the indicated input and rerun into a fresh output directory.
