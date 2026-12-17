# SVRare inversion screening for R029

[Pagnamenta et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179413/)
screened 33,924 families for rare inversions affecting 351 genes. This
Java command takes Manta inversion calls already on GRCh38 and a supplied
gene panel. It produces candidates for research review. It does not infer
inheritance, clinical significance or a diagnosis.

## Run

Replace `omicsmatic.jar` with your packaged JAR. Choose a new output directory.

```sh
java -jar omicsmatic.jar svrare inversions --calls cohort.tsv --targets coding.tsv --out result
```

Use UTF-8 TSV with these exact column names. In both inputs, chromosomes
1 through 22, X and Y accept an optional `chr` prefix. An optional
`assembly` field must say `GRCh38`. Convert older coordinates before
analysis and check that your cohort and panel use the same assembly.

**Supply the full comparison cohort.** Removing families, genes or
low-support records before clustering can make common events appear rare.
Each call needs the following fields.

| Columns | Meaning |
| --- | --- |
| `family`, `sample` | Family and participant IDs. Each sample belongs to one family. |
| `chrom`, `start`, `end` | Manta VCF chromosome, one-based POS and INFO/END. END must exceed POS. |
| `sv_id` | Manta identifier, unique per sample. Only `MantaINV` and `MantaINV:...` enter the screen. |
| `copies` | Supplied alternate allele count for this carrier, 1 or 2. Use 1 for a haploid carrier. Resolve unknown dosages first. |
| `filter` | Original Manta FILTER value, either PASS or semicolon-separated flags. Supply explicit values. |

The target table has one row per coding exon. Use `gene`, `chrom`, `start`,
`end`, `cds_start`, `cds_end` and `hi`. Supply consistent gene bounds for
all rows for the same gene, with one-based inclusive coding coordinates
inside those bounds. Only `hi` equal to `3` enters screening. R029 used
Ensembl release 105 and ClinGen's November 2022 haploinsufficiency list.
The command accepts user-supplied tables and does not ship those references.

## How the screen works

1. The [SVRare-GEL gene query](https://github.com/Oxford-Eye/SVRare-GEL/blob/c77d9e59b86c2b205fa2853f0315d29559386490/query/report_gene.py#L89-L98)
   groups calls by event type. For each chromosome this profile clusters
   distinct inversion coordinate pairs with the [upstream distance](https://github.com/Oxford-Eye/SVRare-GEL/blob/c77d9e59b86c2b205fa2853f0315d29559386490/lib/interval.py#L290-L296).
   Length is END minus POS. Two calls connect when their shared length is
   at least 80% of their combined span. At DBSCAN minimum size two, each
   neighboring pair consists of core points, so connected components give
   the clusters. Chained neighbors can connect events that do not directly
   meet the threshold. As in [Group.cluster](https://github.com/Oxford-Eye/SVRare-GEL/blob/c77d9e59b86c2b205fa2853f0315d29559386490/lib/interval.py#L213-L251),
   isolated coordinates form separate groups and duplicate coordinates
   retain all their calls.
2. R029 retained apparent allele counts **at most five**. This implementation
   sums the supplied copies once per participant per cluster, including
   relatives and calls carrying FILTER flags. Multiple calls from one
   carrier must agree on dosage. The article does not specify how repeat
   calls were reconciled. The output gives distinct participant and family
   counts separately so the assumption can be checked.
3. R029 used paired-read evidence without specifying a numerical cutoff.
   This profile excludes calls flagged `NoPairSupport` in
   [Manta 0.28.0](https://github.com/Illumina/manta/blob/a7c1364644ebb96be7537af4dfdc3f9fd357dcd4/src/c%2B%2B/lib/options/CallOptionsDiploid.hh).
   The [Manta header definition](https://github.com/Illumina/manta/blob/a7c1364644ebb96be7537af4dfdc3f9fd357dcd4/src/c%2B%2B/lib/format/VcfWriterDiploidSV.cpp#L73)
   limits that flag to sufficiently large events. Absence of the flag alone
   cannot establish paired-read support. Other flags remain visible for review.
4. Check each call's breakpoints against the panel. One breakpoint in a
   gene qualifies. With both inside that gene, the inversion must span
   an entire supplied coding segment, including its endpoints. An inversion
   enveloping a gene with both breakpoints outside does not qualify for
   that gene. A call may affect more than one gene.

## Review the result

* `clusters.tsv` gives the outer coordinates, call, participant and family
  counts, apparent allele count and rarity indicator. A cluster can be rare
  even if none of its calls meet the gene or support criteria.
* `screen.tsv` reports the first filtering reason or `prioritized` for each
  inversion. `prioritized.tsv` contains one row per qualifying call and gene.
  Review FILTER, repeated calls and supporting read evidence before follow-up.
  An empty candidate table can be a valid result.
* **SKIP3** means a required input is unavailable. Restore the named file.
  **FAIL2** indicates invalid input or options. Check coordinates, family
  membership, identifiers, dosage and assembly. Review the terminal message,
  `analysis-status.json` and any `WARNINGS.md`. A failed or skipped run
  publishes no result tables. Retry in a new directory.

## Verify against the original clustering method

Use Python 3.9 or later with NumPy, SciPy and scikit-learn for verification
only. Save the authors' unchanged [interval.py](https://raw.githubusercontent.com/Oxford-Eye/SVRare-GEL/c77d9e59b86c2b205fa2853f0315d29559386490/lib/interval.py)
under `sources/`. SHA-256 must equal
`86d47d6d831ed6cc8fb8d3ccbaed16a5eae0fabd587c6a0cac9737a428c92290`.
The verifier executes the pinned file on synthetic calls. Choose fresh
work and receipt paths.

```sh
python docs/literature/svrare/verify.py --java java --jar omicsmatic.jar --source sources --python python --work check-svrare --receipt check-svrare.json
```

The reference invokes the upstream DBSCAN routine at distance 0.2. An
independent implementation then checks all reported counts, exclusions
and call-gene pairs for 415 calls across 110 clusters, plus error handling.
This validates the supplied-cohort profile. The original database import,
SQL prefilters, clinical review, alternative SNV ascertainment and
restricted 100,000 Genomes Project data are outside the comparison.
