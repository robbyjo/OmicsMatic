# P008 donor peak preparation

The two published notebooks apply a chromosome-name conversion to UCSC hg38 sizes before making cell-type pseudobulks. They replace lowercase `v` with a period and use the second underscore-delimited part when present. The original fragment coordinates and barcodes are retained. The packaged consensus command accepts this same prepared sizes file. [Author notebooks](https://github.com/ventolab/Human-ReproductiveTract-Development-Atlas) · [Source lock](P008-REFERENCE-LOCK.json)

The historical preparation uses unmodified pycisTopic v1.0.2 because its pseudobulk API accepts the notebooks' explicit duplicate-removal option. The authors did not identify their exact software revision. The version used here reads fragments with Polars 0.16.18 and writes normalized coverage with pyBigWig 0.3.24. MACS2 2.2.9.1 supplies the peak caller. The newer pycisTopic 2.0a0 runs the packaged model-fitting, consensus and binarization comparisons. [Historical setup](../../../tools/literature/pycistopic/study_p008_setup.py) · [Original runtime](ORIGINAL.md)

## Restore the genome references

The GCS receipt gives the immutable generation, length and checksums for each public reference. Restore into a new directory with the approved host account. The following example uses the exact generation from the receipt for each object.

```sh
python - P008-REFERENCE-GCS.json reference <<'PY'
import json, pathlib, subprocess, sys
receipt = json.loads(pathlib.Path(sys.argv[1]).read_bytes())
out = pathlib.Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=False)
for name, record in receipt['files'].items():
    subprocess.run(['gcloud', 'storage', 'cp', record['uri']+'#'+record['generation'], str(out/name)], check=True)
PY
gzip -dc reference/hg38-blacklist.v2.bed.gz > reference/hg38-blacklist.v2.bed
```

To regenerate the renamed size table, use `tabix -l fragments.tsv.gz` to write the donor contig names to a text file, then pass it to `study_p008_refs.py --reference reference --donor-contigs contigs.txt`. The verifier checks the donor contigs against the independent UCSC alias table and checks for naming collisions. [Generation-specific reference receipt](P008-REFERENCE-GCS.json) · [Coordinate verifier](../../../tools/literature/pycistopic/study_p008_refs.py)

## Replay the study preparation

Use the selected E-MTAB-15479 donor archive, its accompanying annotations and the two barcode crosswalks produced by the source selection driver. The `subset` step streams the complete compressed fragment file once and retains all matching rows with their original read support. The `prepare` step takes each tissue separately, writes the normalized BigWigs and BEDs per annotated cell type, and calls the authors’ MACS2 and pycisTopic procedures. Integer fragment counts, ordered region coordinates and cell identities are written together for topic fitting. If BigWig creation reports a missing alternate contig, check the fragment index against the notebook's transformed sizes table. [Source selection](../../../tools/literature/pycistopic/study_select.py) · [Peak and matrix preparation](../../../tools/literature/pycistopic/study_p008_peaks.py)

```sh
scripts=tools/literature/pycistopic
"$python" "$scripts/study_p008_setup.py" --prefix "$private_overlay" --cache "$private_archive_cache" --accept-academic-terms
PYTHONPATH="$private_overlay" "$python" "$scripts/study_p008_peaks.py" subset \
  --fragments fragments.tsv.gz --selection p008-selected --out subsets
for tissue in epithelium mesenchyme; do
  PYTHONPATH="$private_overlay" "$python" "$scripts/study_p008_peaks.py" prepare \
    --selection p008-selected --subsets subsets --references reference \
    --tissue "$tissue" --out "$tissue-preparation" --macs "$macs2"
done
```

The comparison driver checks every coordinate and the full annotation tables returned by the historical and packaged consensus calls. Stored matrices and models use the complete selected donor cell sets. Recovering the full-cohort historical topic weights would also require the authors' sampled cell identities, their original model or compatible inputs and the historical runtime settings. [Consensus comparison driver](../../../tools/literature/pycistopic/study_consensus_compare.py)
