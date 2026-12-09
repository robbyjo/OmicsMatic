# Classic GERMLINE 1.5.3

The authors released a C++ program for detecting long pairwise shared segments from phased human genotypes. The archive README identifies the GPL. The pinned Linux executable in this adapter comes from that archive. The development repository identifies Apache 2.0 and includes subsequent changes to process exit codes. P078 lists classic GERMLINE 1.5.3 and GERMLINE2 1.0 separately. [Official 1.5.3 archive](https://gusevlab.org/projects/germline/release/germline-1-5-3.tar.gz) · [Development repository](https://github.com/gusevlab/germline) · [P078](https://doi.org/10.1038/s41588-023-01582-w)

## Run

On Linux x86-64, pass a new installation directory to the installer. It checks the exact archive, binary and README bytes and retains the upstream license statement alongside the executable.

```sh
python3 tools/literature/germline-ibd/install_original.py "$HOME/germline-1.5.3"
omicsmatic germline-ibd original --germline "$HOME/germline-1.5.3/germline" \
    --ped cohort.ped --map chromosome22.map --out segments-22 \
    --bits 128 --min-length 3 --err-hom 1 --err-het 0 --extension haplotype
```

Supply a single chromosome of complete, phased, biallelic PED genotypes with one character per allele. Keep marker order and allele phase when converting other formats. The adapter writes canonical single-space, LF-terminated genotype rows for the original program's fixed-width reads. The four MAP columns give chromosome, unique marker identifier, cumulative cM and physical bp. Use marker coordinates from the same genome build as the phased panel. The archived program reads its map from the PED/MAP input pair. To use a population-specific map, assign compatible cM coordinates to the typed markers first.

By default, a 128-marker slice seeds a match and the minimum length is 3. The program extends by haplotype and permits one homozygous and zero heterozygous errors per slice. Select `--extension genotype` to request the original `-g_extend`. The two error allowances apply per slice. `--haploid true` tracks the two phased copies of each person separately.

## Read results

The release writes the two family/sample pairs, chromosome, left/right physical positions, left/right marker IDs, marker count, length, unit, mismatch count, and two homozygosity flags to `segments.match`. The adapter preserves its bytes and writes the fifteen whitespace-delimited fields under named columns in `segments.tsv`. Inspect the unit column when summarizing lengths. Source-reported marker counts at the chromosome end can include padding of the final slice. Use named endpoint markers and the input MAP when calculating a count of real genotyped sites.

**Distance units can differ between rows.** Nonpositive cM values are treated as missing. The caller takes the nearest originally positive map coordinate strictly within 100,000 bp, breaking distance ties to the right. It prints the difference in cM if both endpoints have genetic coordinates. If either is unresolved, it prints physical length in megabases and labels the row `MB`. The original log prints its minimum as cM in all cases. Review every row's unit before applying a genetic length threshold.

**Warnings and recovery.** Missing files or an unavailable executable produce exit 3 and installation or input recovery instructions. Malformed inputs, an incompatible 1.5.3 completion log or failed execution produce exit 2. A successful archived executable exits with code 1. The adapter requires that return value, a complete run log and agreement between its reported count and the raw output before accepting the run. A successful OmicsMatic invocation exits 0. Empty results include a warning about input phase, marker density, map and thresholds.

## Public release comparison

The release includes 10 CEU people, 33,815 chromosome 22 SNPs and an expected output for 50-marker slices, minimum length 1, two homozygous errors and zero heterozygous errors. The archived executable reproduced all 55 published calls byte-for-byte. Default settings produced one call. With 128-marker slices, a minimum length of 3 and genotype extension, zero homozygous and heterozygous errors produced two calls. Allowing ten of each produced 122 calls.

| Map on the same released genotypes | cM calls | MB calls |
| --- | ---: | ---: |
| Published genetic coordinates | 55 | 0 |
| All cM values zero | 0 | 79 |
| One positive cM value and the remainder zero | 0 | 79 |
| Positive coordinates at every marker on a synthetic scale | 1,807 | 0 |
| First half of the published coordinates set to zero | 19 | 52 |

The map comparison uses the release's 50-marker settings. Each of 2,217 recorded calls across ten profiles had matching endpoint marker identities, physical positions, units and recalculated lengths to the printed precision. Synthetic map changes test how the executable handles coordinates. The number of calls is sensitive to the scale of the selected map.

The frozen OmicsMatic JAR ran both commands on all ten profiles. The adapter preserved the original result bytes in each run. The native Java caller matched all 15 fields and record multiplicities across all 2,217 calls, including the empty 1,000-length profile. The largest absolute difference between a released call length and the independently calculated unrounded map distance was 0.000498 in its reported unit. The release fixture checks software agreement; it does not provide independent biological IBD truth.

Restore the three author-release benchmark files using their immutable GCS generations. The validation script checks the two public commands against the original executable and verifies the physical/genetic map calculations independently. Prepare a fresh work directory for each run. [Reference recovery](ORIGINAL-REFERENCES.json) · [Per-profile verification](ORIGINAL-COMPARISON.json)

```sh
scripts=tools/literature/germline-ibd
python3 -B "$scripts/original_references.py" restore refs docs/literature/germline-ibd/ORIGINAL-REFERENCES.json
python3 -B "$scripts/qualify_original.py" --refs refs --germline "$HOME/germline-1.5.3/germline" \
    --jar omicsmatic-0.4.1.jar --stage run-ceu22 --out checked-ceu22.json
```
