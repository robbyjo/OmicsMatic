# SNPTracker 1.0 for GWAS rsIDs

The [R016 eBMD study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13364720/)
used SNPTracker 1.0 with dbSNP release 151 to update hg19 rsIDs and positions
to GRCh38. This native Java command implements the rsID lookup step of the
[SNPTracker method](https://pmc.ncbi.nlm.nih.gov/articles/PMC4704719/).
It looks up each resolved rsID on the target assembly. It does not use old
positions, lift coordinates without rsIDs, convert PLINK files, harmonize
alleles or adjust effect directions.

```sh
java -jar omicsmatic.jar snptracker update --input summary.tsv --id-column rsid \
  --merge RsMergeArch.bcp.gz --history SNPHistory.bcp.gz \
  --coordinates SNPChrPosOnRef_108.bcp.gz --out updated-run
```

**Check your references and alleles before reusing the results.** Supply
matched human b151 GRCh38 resources from a verified reference store. The
program records SHA-256 hashes of all four files in `manifest.yaml` and
checks for file changes during processing. The files have no assembly label
that the program can authenticate. A different assembly or incomplete
reference set can give plausible but incorrect results.

## Inputs

Use a TSV with a header. The selected column defaults to `rsid` and accepts
canonical positive integers or a lowercase `rs` prefix followed by the number.
IDs must fit in a signed 32-bit integer. Preserve the original statistical
fields in the input. Supply the three dbSNP reference tables as nonempty,
headerless, tab-separated files, optionally gzip-compressed with a `.gz`
suffix. Field numbers below start at one.

| Option | Required fields |
| --- | --- |
| `--merge` | Raw RsMergeArch with one row per source. Field 1 is the source rs number. Field 7 is the current rs number, falling back to field 2 when field 7 is empty. Include every link in each chain. |
| `--history` | SNPHistory with rs number in field 1 and comment in field 5. A row containing `Re-activated` in the comment is ignored. Other rows flag withdrawals. |
| `--coordinates` | SNPChrPosOnRef with rs number, chromosome and zero-based position in fields 1–3. Use dbSNP chromosome names. A blank position denotes a missing coordinate. |

The implementation sorts the full merge index in memory and follows chains
for requested IDs. Allow heap space for eight bytes per merge row plus
growth, sorting and maps of distinct input and terminal IDs. History and
coordinate tables are scanned once after pinning. Only relevant entries
are retained. A repeated target placement uses the last matching row and
produces a warning.

## Outputs and recovery

- `updated.tsv` adds `updated_chr`, `updated_rsid` and **one-based** `updated_bp`
  before the original fields. Original row order and repeated direct IDs are
  retained. Use these new columns explicitly when the input also contains old
  positions.
- `excluded.tsv` adds the one-based input data row, resolved rsID and reason.
  `Deleted` covers merged IDs pointing to a withdrawn target and unplaced
  direct IDs in the history table. As in the original program, a direct ID
  with a placement can still pass despite a history entry. `Invalid` indicates
  no matching placement or withdrawal. `NoCoord.` and `NoCoord` distinguish
  direct and merged IDs without positions. `chr_Un`, `chr_NotOn`,
  `chr_AltOnly` and `chr_Multi` identify special placements. `DuplicatedRs`
  excludes aliases if multiple distinct input IDs resolve to one target,
  even when none of those IDs is the target itself.
- **Inspect `WARNINGS.md` and `analysis-status.json`.** A completed run
  returns 0 even when every row was excluded. In that case `updated.tsv`
  contains only the header. Review the exclusion reasons and restore the
  correct references before downstream use.
- **SKIP3** means a required file is unavailable. Restore it and rerun with
  a new output directory. **FAIL2** covers malformed input, repeated merge
  sources, cycles reached from the queries, column collisions and numeric
  overflow. Correct the indicated input before retrying. Neither status
  admits partial analysis tables.

## Reproduce the offline comparison

The [authors' site](https://pmglab.top/snptracker/) labels the distribution
0.1. The [downloaded ZIP](https://pmglab.top/snptracker/download/snptracker.zip)
contains a JAR reporting v1.0. The verifier checks both hashes and the
runtime banner. The upstream [rsID lookup](https://github.com/limx54/SNPTracker/blob/66d2cdfe7cf16d25e441b3edd447bd536888b3ec/src/org/cobi/snptracker/SnpTracker.java)
and [merge preparation](https://github.com/limx54/SNPTracker/blob/66d2cdfe7cf16d25e441b3edd447bd536888b3ec/src/org/cobi/util/rsmergefile/CreateOwnMergeFile.java)
provide the implementation reference. The upstream runtime is needed only
for the comparison. Keep the ZIP in a private directory as `snptracker.zip`.

```sh
python docs/literature/snptracker/verify.py --java /path/to/java --jar omicsmatic.jar \
  --source /path/to/private-directory --work new-check --receipt new-receipt.json
```

The [verifier](snptracker/verify.py) runs the original with `--no-web` and
compares three synthetic human GWAS fixtures. Across 46 rows, 19 accepted
rows matched in order with identical fields after header renaming, and all
27 exclusions matched in order by reason and upstream-reported ID. The
verifier also checks that every original data row is accounted for and that
missing references and cyclic merges withhold partial products. The checks
cover the indicated subset. Full release-151 tables and the R016 cohort
were not run.
