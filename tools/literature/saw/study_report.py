"""Assemble verified aggregate paper results without including expression records or cell IDs."""
import argparse
import hashlib
import json
from pathlib import Path

SAMPLES=("GSM8874476","GSM8874477","GSM8874478")


def report(a):
    def read(name):
        return json.loads((a.results/name).read_text())
    with a.jar.open("rb") as stream:
        digest=hashlib.file_digest(stream,"sha256").hexdigest()
    prefix=digest[:8]

    def tissue(sample,source_name):
        source=read(source_name+"-tissue-oracle.json")
        original=read(source_name+"-official.json")
        packaged=read(sample+"-"+prefix+"-packaged-gef.json")
        native=read(sample+"-"+prefix+"-native-bins.json")
        assert original["passed"] and packaged["passed"]
        assert native["native"] and all(r["passed"] for r in native["native"])
        for k in ("occupied_gene_bins","occupied_bins","genes","bin_size"):
            assert source[k]==original[k]==packaged[k]==native[k]
        return dict(accession=sample,source=source,original_gef=original,packaged_gef=packaged,
                    native=native["native"])

    controls=[tissue(s,s) for s in SAMPLES]
    cells=[read(s+"-cells-"+prefix+".json") for s in SAMPLES]
    for c in cells:
        assert c["native"]["passed"] and c["independent_atlas"]["different_counts"]==0
        assert c["independent_atlas"]["coordinates_matching_packed_cell_ids"]==c["independent_atlas"]["atlas_cells"]
        assert c["independent_atlas"]["atlas_display_coordinates_matching_transformed_centres"]==c["independent_atlas"]["atlas_cells"]
        assert not any(c["source_count_qc"].values())
    assert cells[-1]["native"]["complete_sparse_export"]["passed"]
    image=read("segmentation/census-"+prefix+".json")
    assert image["packaged_vs_original"]["exact"] and image["packaged_vs_original"]["equal_dtype"]
    face=tissue("C01939A4","face")
    inversion=read("face-inverse.json")
    assert inversion["retained_molecules"]==face["source"]["umi"]
    totals={k:sum(c["source"][k] for c in controls) for k in ("source_rows","occupied_gene_bins","occupied_bins","umi","exon")}
    totals.update(cells=sum(c["shape"][0] for c in cells),atlas_cells=sum(c["independent_atlas"]["atlas_cells"] for c in cells),
        matrix_entries_compared=sum(c["independent_atlas"]["matrix_entries_including_zeros"] for c in cells))
    return dict(schema_version=1,status="PASS",jar_sha256=digest,original_runtime="SAW 07.0.1",
        P094=dict(face_inversion=inversion,source_tissue_oracle=face["source"],original_gef=face["original_gef"],
                  packaged_gef=face["packaged_gef"],native_tissue=face["native"],original_subbin_available=False,
                  historical_raw_mapping_replayed=False,historical_segmentation_replayed=False),
        P117=dict(tissue_cases=controls,cell_cases=cells,registered_image=image,totals=totals,
                  historical_saw_version="7.0.0",historical_raw_mapping_replayed=False,
                  historical_binary_mask_available=False))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ("results","jar","out"):
        ap.add_argument("--"+key,type=Path,required=True)
    a=ap.parse_args()
    with a.out.open("x") as output:
        json.dump(report(a),output,indent=2);output.write("\n")
