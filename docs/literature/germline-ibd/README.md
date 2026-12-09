# Classic GERMLINE identity-by-descent segments

Use classic GERMLINE 1.5.3 to find long shared segments between phased human genomes. Both commands take a single-chromosome PLINK PED with two phased alleles per marker and a four-column MAP in the same marker order. The MAP contains chromosome, marker ID, cumulative genetic distance in cM and base-pair position. Use one genome build for both files.

```sh
omicsmatic germline-ibd call --ped cohort.ped --map chr22.map \
    --extension haplotype --min-length 3 --out java-segments

omicsmatic germline-ibd original --germline /path/to/germline \
    --ped cohort.ped --map chr22.map --extension genotype \
    --bits 128 --err-hom 1 --err-het 0 --min-length 3 --out original-segments
```

Each run needs a fresh output directory. Read `segments.tsv` for family and sample IDs, physical endpoints and marker IDs, length, unit, marker and mismatch counts, and the two homozygosity flags. `segments.match` retains the original field layout. An exact matching haplotype slice seeds an interval. During extension, the haplotype comparison allows up to `--err-hom` mismatching alleles in a slice. Genotype extension can also bridge a slice if the count of opposing homozygotes is at most `--err-het`. [Native behavior](NATIVE.md) · [Original runtime and validation](ORIGINAL.md)

**Check the length unit on every row.** When either endpoint lacks a usable genetic coordinate, GERMLINE reports physical megabases (`MB`). Physical and genetic lengths can occur in the same file. For a cM analysis, supply the appropriate genetic map in the PED marker order, review the unit column and rerun. An empty match file can be a valid result. Check marker density, phasing, threshold and mismatch settings. An unavailable original executable produces a skip and setup instructions. [Installation and recovery](ORIGINAL.md)

The ancIBD paper reported zero classic GERMLINE segments between four downsampled Afanasievo individuals after trying genotype extension and mismatch allowances up to ten per slice. The full phased replicates and per-run settings were unavailable. Evidence from six other ancient individuals released by the authors and a modern human tract with controlled genotype disagreements is available separately. [Study results](PAPERS.md) · [Genotype discordance controls](CEU.md) · [Published study](https://doi.org/10.1038/s41588-023-01582-w)
