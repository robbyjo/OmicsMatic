"""Compare native MCC summaries with R/ape, both original execution paths and the deposited author consensus."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import dendropy

CASES = ("dembo", "flores", "naledi", "sediba")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def taxon_key(raw):
    return tuple(sorted(json.loads(raw)))


def tree_nodes(path, schema="nexus"):
    tree = dendropy.Tree.get(path=str(path), schema=schema, extract_comment_metadata=True, preserve_underscores=True)
    depth = {}
    leaves = {}
    for node in tree.preorder_node_iter():
        depth[node] = depth[node.parent_node] + node.edge_length if node.parent_node else 0.0
    maximum = max(depth[n] for n in tree.leaf_node_iter())
    result = {}
    for node in tree.postorder_node_iter():
        key = (node.taxon.label,) if node.is_leaf() else tuple(sorted(v for child in node.child_node_iter() for v in leaves[child]))
        if key in result:
            raise ValueError("Repeated clade in " + str(path))
        leaves[node] = key
        result[key] = (maximum - depth[node], node.annotations.values_as_dict())
    return result


def compare(case, work, results):
    native = results/"native"/case
    ape = work/"ape"/case
    original = work/"direct260"/(case+".tree")
    wrapped = results/"wrapped260"/case/"annotated.tree"
    direct, wrapped_tree = tree_nodes(original), tree_nodes(wrapped)
    assert direct == wrapped_tree
    source = {tuple(r["taxa"].split("|")): r for r in rows(ape/"clades.tsv")}
    clades = {taxon_key(r["taxa_json"]): r for r in rows(native/"clades.tsv")}
    assert source.keys() == clades.keys()
    height_fields = dict(mean="mean", median="median", hpd95_low="hpd_lo", hpd95_high="hpd_hi", minimum="minimum", maximum="maximum")
    clade_errors = {f: 0.0 for f in height_fields}
    support_error = 0.0
    for key, n in clades.items():
        ref = source[key]
        assert int(n["occurrences"]) == int(ref["count"]) and len(key) == int(n["taxon_count"])
        support_error = max(support_error, abs(float(n["posterior"]) - float(ref["posterior"])))
        for label, other in height_fields.items():
            clade_errors[label] = max(clade_errors[label], abs(float(n[label]) - float(ref[other])))
    ref_scores = rows(ape/"scores.tsv")
    java_scores = rows(native/"tree-scores.tsv")
    assert len(ref_scores) == len(java_scores) == 9002
    score_error = 0.0
    for index, (r, j) in enumerate(zip(ref_scores, java_scores), 1):
        assert int(r["input_tree"]) == int(j["input_tree"]) == index and j["tree_name"] == "STATE_"+str(index-1)
        score_error = max(score_error, abs(float(r["score"]) - float(j["log_clade_credibility"])))
    java_tree = tree_nodes(native/"target.nwk", "newick")
    target_rows = {taxon_key(r["taxa_json"]):r for r in rows(native/"target-nodes.tsv")}
    assert java_tree.keys() == direct.keys() == target_rows.keys()
    original_errors = dict(height_mean=0.0, height_median=0.0, posterior=0.0, output_height=0.0, edge_based_target_height=0.0)
    for key, (height, ann) in direct.items():
        n = target_rows[key]
        original_errors["output_height"] = max(original_errors["output_height"], abs(float(n["output_height"])-height))
        original_errors["edge_based_target_height"] = max(original_errors["edge_based_target_height"], abs(java_tree[key][0]-height))
        for original_field, native_field in [("height", "mean"), ("height_median","median"), ("posterior","posterior")]:
            if original_field in ann:
                k = "height_mean" if original_field == "height" else original_field
                original_errors[k] = max(original_errors[k], abs(float(ann[original_field])-float(n[native_field])))
    author_tree = tree_nodes(work/"trees"/(case+".con.tre"))
    author_ape = {tuple(r["taxa"].split("|")):r for r in rows(ape/"author-consensus.tsv")}
    assert author_tree.keys() == author_ape.keys()
    published = []
    for key, (_, ann) in author_tree.items():
        if len(key)<2: continue
        frequency = float(author_ape[key]["support"])
        published.append((frequency,float(ann["prob"])))
    root = max(author_tree, key=len)
    common = tuple(sorted(set(root)-{"Gorilla_gorilla"}))
    f = source[common]
    maximum_score = max(float(r["score"]) for r in ref_scores)
    result = dict(trees=len(java_scores), taxa=len(root), distinct_clades_including_tips=len(clades),
                  clade_count_matches=len(clades), height_statistics_compared=6*len(clades), comparison_tolerance_ma=1e-6,
                  max_clade_height_errors_ma=clade_errors, max_support_error=support_error, max_log_score_error=score_error,
                  original_target_nodes=len(direct), original_target_equals_packaged_original=True,
                  native_and_original_target_clade_sets_equal=True, original_errors=original_errors,
                  direct_original_sha256=digest(original), packaged_original_sha256=digest(wrapped),
                  maximum_log_clade_credibility=maximum_score, source_order_near_maximum=sum(abs(float(r["score"])-maximum_score)<1e-12 for r in ref_scores),
                  published_consensus_internal_nodes=len(published), published_internal_clades_present=sum(v[0]>0 for v in published),
                  max_deposited_subset_vs_published_consensus_support_difference=max(abs(a-b) for a,b in published),
                  pan_hominin_clade=dict(support=float(f["posterior"]), mean_ma=float(f["mean"]), shortest95_ma=[float(f["hpd_lo"]),float(f["hpd_hi"])]))
    if support_error>1e-12 or score_error>1e-10 or max(clade_errors.values())>1e-6 or max(original_errors.values())>1e-6:
        raise ValueError("Scientific comparisons exceed tolerance: " + json.dumps({case:result}))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("jar",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--producer-outputs", type=Path, help="Directory containing native/ and wrapped260/ (default: work)")
    args = parser.parse_args()
    cases = {case:compare(case,args.work,args.producer_outputs or args.work) for case in CASES}
    versions = {(args.work/"ape"/case/"version.txt").read_text().strip() for case in CASES}
    assert versions == {"ape 5.8.1"} and dendropy.__version__ == "5.0.8"
    report = dict(status="PASS", jar_sha256=digest(args.jar), original_release="2.6.0", ape_version="5.8.1", dendropy_version=dendropy.__version__,
                  trees=sum(c["trees"] for c in cases.values()), cases=cases, study_doi="10.1038/s41559-021-01431-1", source_doi="10.5281/zenodo.4537445",
                  preparation=json.loads((args.work/"trees/preparation.json").read_bytes()), burnin_percent=0, heights="median",
                  scientific_scope="Independent analysis of the four public, already post-burn-in and thinned hominin posterior samples. The authors produced their consensus with MrBayes. The TreeAnnotator results here are new summaries and are separate from the fixed-cohort P041 and P002 studies.")
    args.output.write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
