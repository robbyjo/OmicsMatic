"""Compare complete direct and packaged Allen mappings and P018's saved per-nucleus labels."""
import argparse
import csv
from collections import Counter
import gc
import hashlib
import json
from pathlib import Path


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle,"sha256").hexdigest()


def canonical(data):
    return json.dumps(data,sort_keys=True,separators=(",",":"),ensure_ascii=False,allow_nan=False).encode("utf-8")


def inventory(data):
    cell_rows = data["results"]
    per_cell = {r["cell_id"]:hashlib.sha256(canonical(r)).digest() for r in cell_rows}
    if len(per_cell) != len(cell_rows):
        raise ValueError("Repeated upstream cell IDs")
    return per_cell, {k:hashlib.sha256(canonical(data[k])).hexdigest() for k in ("taxonomy_tree","marker_genes")}


def rows(path, delimiter="\t", comments=False):
    with path.open("r",encoding="utf-8",newline="") as f:
        stream = (line for line in f if not line.startswith("#")) if comments else f
        yield from csv.DictReader(stream, delimiter=delimiter)


def compare(root, paper, query, historical, package_suffix="package"):
    direct = root / f"{paper}-original"
    package = root / f"{paper}-{package_suffix}"
    prep = json.loads((root/query/"PREPARATION.json").read_bytes())
    direct_doc = json.loads((direct/"mapping.json").read_bytes())
    index, annotations = inventory(direct_doc)
    tree = direct_doc["taxonomy_tree"]
    levels = tree["hierarchy"]
    readable = tree.get("hierarchy_mapper",{})
    # Retain the first original command's complete per-cell fingerprint without keeping both JSON files in memory.
    del direct_doc
    gc.collect()
    packed = json.loads((package/"mapping.json").read_bytes())
    paired, ann2 = inventory(packed)
    if paired != index or ann2 != annotations or len(index) != prep["query_cells"]:
        raise ValueError(f"{paper}: original and package disagree on a cell, confidence field, reference tree or used markers")
    packed_by_id = {c["cell_id"]:c for c in packed["results"]}
    num_runners = 0
    for c in packed["results"]:
        for level in levels:
            num_runners += len(c[level].get("runner_up_assignment",[]))
    seen = set()
    for r in rows(package / "assignments.tsv"):
        cell, level = r["cell_id"], r["level"]
        k = (cell,level)
        if k in seen or level not in levels: raise ValueError(f"Unexpected native row {k}")
        seen.add(k)
        upstream = packed_by_id[cell][level]
        names = tree.get("name_mapper",{}).get(level,{}).get(upstream["assignment"],{})
        if (r["level_name"] != readable.get(level,level) or r["name"] != names.get("name","")
                or r["alias"] != str(names.get("alias","")) or r["assignment"] != upstream["assignment"]
                or r["directly_assigned"] != str(upstream["directly_assigned"]).lower()
                or any(float(r[n]) != upstream[n] for n in ["bootstrapping_probability","aggregate_probability","avg_correlation"])):
            raise ValueError(f"Changed scientific field for {k}")
    if len(seen) != len(index)*len(levels): raise ValueError("Incomplete native assignments")
    runner_keys = set()
    runner_n = 0
    for r in rows(package/"runners-up.tsv"):
        a = packed_by_id[r["cell_id"]][r["level"]]
        i = int(r["rank"])-1
        k = (r["cell_id"], r["level"], i)
        if k in runner_keys or i < 0: raise ValueError("Duplicate or invalid runner rank")
        runner_keys.add(k)
        if (a["runner_up_assignment"][i] != r["assignment"] or a["runner_up_probability"][i] != float(r["probability"])
                or a["runner_up_correlation"][i] != float(r["correlation"])):
            raise ValueError("Changed native runner-up")
        runner_n += 1
    if runner_n != num_runners: raise ValueError("Incomplete native runners-up")
    perlevel = {}
    for level in levels:
        vals = [c[level] for c in packed["results"]]
        perlevel[readable.get(level,level)] = {"distinct_assignments":len({r["assignment"] for r in vals}),
                                               "directly_assigned_cells":sum(r["directly_assigned"] for r in vals)}
    answer = {"paper":paper,"prepared_input":prep,"direct_vs_packaged":{
        "status":"PASS","cells":len(index),"hierarchy":levels,"level_records":len(seen),
        "runner_up_records":num_runners,"equal_per_cell_full_json_records":len(index),
        "native_assignments_and_confidence_fields_equal":True,"node_and_marker_set_sha256":annotations,
        "direct_mapping_sha256":digest(direct/"mapping.json"),"packaged_mapping_sha256":digest(package/"mapping.json"),
        "cell_identifier_digest":(package/"cell-id-digest.txt").read_text().strip(),
        "distinct_taxa_and_assignment_mode":perlevel}}
    if historical:
        truth = {c["cell_id"]:c for c in rows(historical)}
        if truth.keys() != index.keys(): raise ValueError("Historical and current query barcodes differ")
        author = {}
        for level in levels:
            readable_name = readable.get(level,level)
            name_column = readable_name+"_name"
            original_counts, current_counts, differs = Counter(),Counter(),Counter()
            for cell,record in packed_by_id.items():
                prior = truth[cell][name_column]
                label = record[level]["assignment"]
                new = tree["name_mapper"][level][label]["name"]
                original_counts[prior] += 1
                current_counts[new] += 1
                if prior != new: differs[prior,new] += 1
            wrong = sum(differs.values())
            author[readable_name] = {"matched_ids":len(index),"equal_names":len(index)-wrong,
                                     "different_names":wrong,"fraction_equal":(len(index)-wrong)/len(index),
                                     "author_unique_names":len(original_counts),"replay_unique_names":len(current_counts),
                                     "most_frequent_name_disagreements":[{"author":a,"replay":b,"count":c}
                                         for (a,b),c in differs.most_common(8)]}
        answer["comparison_to_deposited_names"]=author
    return answer


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--package-suffix",default="package",help="suffix of the packaged run directories")
    a=p.parse_args()
    if a.out.exists(): raise ValueError("Choose a new output path")
    cases={"P018":compare(a.work,"P018","P018-query",a.work/"p018-export-verified/author-labels.tsv",a.package_suffix),
           "P158-RNA":compare(a.work,"P158","P158-query-verified",None,a.package_suffix)}
    receipt={"package_sha256":digest(a.jar),"package_bytes":a.jar.stat().st_size,"mapper_version":"1.5.5",
             "software_commit":"d79f2a5a0780170be392da3ba0e7d0eb86a36238","reference":"CCN20230722; WMB release 230821",
             "paper_cases":cases,
             "interpretation":"P018 uses exact deposited barcodes and literal author-provided taxonomic names. The historical hosted mapper build and seed were not supplied. P158-RNA measures equivalence on an independent raw-count query across ten deposited biological samples. The article reports nine. The archived P158 code specifies strict QC and SCTransform-corrected counts for the hosted CCN20230722 hierarchical mapping. The reviewed RNA releases omit its historical per-cell outputs."}
    a.out.write_bytes((json.dumps(receipt,indent=2)+"\n").encode("utf-8"))
    for k,v in cases.items(): print(k,v["direct_vs_packaged"]["cells"],v["direct_vs_packaged"]["level_records"])
    print("P018 name matches", {k:v["equal_names"] for k,v in cases["P018"]["comparison_to_deposited_names"].items()})


if __name__ == "__main__":
    main()
