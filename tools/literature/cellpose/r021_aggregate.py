"""Collect verifiable section-level R021 results, including a fixed 128-pixel border sensitivity."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import tifffile
from r021_compare import compare


def aggregate(cases):
    output={}
    for model in ("cyto2","cyto3","nuclei"):
        for mode in ("raw","expanded10"):
            rows=[v for k,v in cases.items() if k.startswith(model+"/") and k.endswith("/"+mode)]
            assert len(rows)==8
            out={"deposited":sum(r["deposited_labels"] for r in rows),
                 "predicted":sum(r["predicted_labels"] for r in rows),
                 "mean_field_foreground_dice":float(np.mean([r["foreground_dice"] for r in rows]))}
            for t in ("0.5","0.75"):
                n={x:sum(v[t][x] for v in rows) for x in ("tp","fp","fn")}
                n["pooled_ap"]=n["tp"]/sum(n.values())
                out[t]=n
            output[model+"/"+mode]=out
    return output


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage",required=True,type=Path)
    p=ap.parse_args().stage
    def load(name):return json.loads((p/name).read_text())
    package=load("package-results.json")
    final=load("package-final-results.json")
    cases,inside={},{}
    for key,observed in package.items():
        model,field=key.split("/")
        d=load("direct/"+model+"/scores.json")
        truth=tifffile.imread(str(p/"fields"/field/"label.tif"))[128:-128,128:-128]
        for mode in ("raw","expanded10"):
            r=d[field+"-"+mode]
            assert r==observed["scores"][mode]
            cases[key+"/"+mode]=r
            im=tifffile.imread(str(p/"direct"/model/field/(mode+".tif")))[128:-128,128:-128]
            inside[key+"/"+mode]=compare(truth,im)
    assert len(package)==len(final["cases"])==24
    assert all(v["source_mask_differences"]==v["skimage_expansion_pixel_differences"]==0 for v in package.values())
    assert all(v["skimage_pixel_differences"]==0 and v["expanded_tiff_identical"] for v in final["cases"].values())
    totals=load("transcript-counts.json")
    result={"paper":"R021","doi":"10.1038/s41586-024-08189-z","pmid":"39567793",
            "runtime":"Cellpose 3.0 CPU","initial_jar_sha256":"1219c2f4e6bb143b7f6a9b31242b7fe8988dbd5cf414d59a1556d73248bc1786",
            "final_jar_sha256":final["jar_sha256"],"sites":4,"independent_fields":8,"field_shape":[1024,1024],
            "unique_field_pixels":8*1024*1024,"selection":load("selection.json"),
            "source_weights_sha256":{"cyto2":"0c2ff54f8cf38aeccceb119b72ae82285bbda2efb15cc493dde43de917d95d81",
              "cyto3":"2dc3087a8abd7da46d1ab0ddd5824639933cc3ff63b382af3fa1939a392db93c",
              "nuclei":"89ca45e4a45048d5010d29621466b1274b91b3dcb9714dce9f9e90a9a8671303"},
            "direct_genuine_fits":24,"initial_packaged_genuine_fits":24,"pixel_identical_initial_inferences":24,
            "final_packaged_genuine_fits":1,"final_genuine_inference_control":final["original_case"],
            "initial_and_final_radius10_tiffs_byte_identical":24,"skimage_expanded_pixel_checks":24*1024*1024,
            "genuine_metric_threshold_rows":96,"initial_java_metric_threshold_rows":96,"final_java_metric_threshold_rows":96,
            "byte_identical_final_metric_tables":sum(v["identical_metric_tables"] for v in final["cases"].values()),
            "full_fields":aggregate(cases),"full_field_observations":cases,
            "central_768px_sensitivity":aggregate(inside),"public_cell_counts":totals,
            "observed_cell_count_total":sum(x["cells"] for x in totals.values()),
            "counts_greater_than_four":sum(x["more_than_four"] for x in totals.values()),
            "counts_exactly_four":sum(x["exactly_four"] for x in totals.values()),
            "counts_below_four":sum(x["below_four"] for x in totals.values()),
            "historic_exact_model_weights_recovered":False,"released_label_expansion_stage_confirmed":False,
            "historical_whole_slide_reproduced":False}
    (p/"R021-RESULTS.json").write_text(json.dumps(result,sort_keys=True,indent=2)+"\n")


if __name__=="__main__":
    main()
