"""Run and compare the production OmniPath commands with the original capture and Squidpy preparation."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path):
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        return next(reader), list(reader)


def run(args):
    p = subprocess.run(args, capture_output=True, text=True)
    if p.returncode:
        raise RuntimeError(p.stderr.strip() or p.stdout.strip())
    return p


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pooled", required=True, type=Path, help="p010_pooled.py output")
    p.add_argument("--capture", nargs=2, action="append", required=True, metavar=("NAME", "CAPTURE_DIR"))
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--python", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True, help="New directory for normal-entry JAR outputs")
    args = p.parse_args()
    original = json.loads((args.pooled/"ORIGINAL.json").read_text())
    doc = {"status":"PASS", "jar_sha256":sha(args.jar), "matrix":original["matrix"],
           "original_squidpy":"1.6.1", "comparison_client":"omnipath 1.0.12", "captures":[]}
    args.out.mkdir()
    command = ["java", "-jar", str(args.jar.resolve()), "omnipath"]
    for name, src in args.capture:
        capture = Path(src)
        before = json.loads((capture/"CAPTURE.json").read_text())
        network_dir = args.out/(name+"-network")
        inputs = []
        for key in ("interactions","transmitters","receivers"):
            member = capture/(key+".tsv")
            assert sha(member) == before["providers"][key]["sha256"]
            inputs.extend(["--"+key, str(member.resolve())])
        run(command+["intercell","--python",str(args.python.absolute()),*inputs,"--out",str(network_dir)])
        frozen = capture/"live-original.tsv"
        assert before["original_network"]["sha256"] == sha(frozen) == sha(network_dir/"intercell.tsv")
        header, network = table(frozen)
        assert len(network) == before["original_network"]["rows"] and len(header) == len(set(header))
        edge_header, edges = table(capture/"interactions.tsv")
        direction = edge_header.index("is_directed")
        by_dir = {v: sum(row[direction] == v for row in edges) for v in ("True","False")}
        assert sum(by_dir.values()) == len(edges)
        stage = {"name":name, "resource_filter":before["resource_filter"], "license_request":before["license_request"],
                 "effective_parameters":before["effective_parameters"], "input_directed":by_dir["True"],
                 "input_undirected":by_dir["False"],
                 "providers":{k:{f:v[f] for f in ("rows","bytes","sha256")} for k,v in before["providers"].items()},
                 "original_network":{"rows":len(network),"columns":len(header),"bytes":frozen.stat().st_size,"sha256":sha(frozen)},
                 "packaged_network_bytes_equal":True,"controls":[]}
        for policy in ("min","all"):
            destination = args.out/(name+"-"+policy)
            run(command+["ligrec","--network",str(network_dir/"intercell.tsv"),"--gene-means",
                         str(args.pooled/"gene-means.tsv"),"--complex-policy",policy,"--out",str(destination)])
            exp_header, expected = table(args.pooled/name/(policy+".tsv"))
            assert exp_header == ["source","target","upstream_origin_row"]
            pair_header, pairs = table(destination/"pairs.tsv")
            assert pair_header == ["source","target"] and pairs == [line[:2] for line in expected]
            trace_header, trace = table(destination/"pair-evidence.tsv")
            assert trace_header == ["source","target","network_row"]+["network_"+col for col in header]
            assert len(trace) == len(expected) and all(x == y+network[int(y[2])-1] for x,y in zip(trace,expected))
            downstream = json.loads((destination/"squidpy-interactions.json").read_text())
            assert downstream["columns"] == pair_header and downstream["rows"] == pairs
            assert downstream["provenance"]["complex_policy"] == policy
            stage["controls"].append({"complex_policy":policy,"pairs":len(pairs),"pair_order_equal":True,
                                      "all_evidence_fields_equal":True,"downstream_json_equal":True,
                                      "evidence_cells_checked":len(pairs)*len(header),"pairs_sha256":sha(destination/"pairs.tsv"),
                                      "independent_origin_table_sha256":sha(args.pooled/name/(policy+".tsv"))})
        doc["captures"].append(stage)
    doc["limits"] = [
        "The source notebooks use Squidpy 1.6.1 with all eligible reference resources, generic ligand/receptor annotations, use_raw=False, and 1000 permutations per Cell_type analysis. This verification covers reference assembly and pooled assay preparation.",
        "The historical OmniPath client and database snapshot are unspecified. The comparison uses original client 1.0.12 and separate dated human-reference captures against the authors' mouse gene symbols (uppercased without orthology remapping).",
        "The original client's mixed-direction network construction loses directed records before joining. The outputs reproduce that behavior; they cannot establish biological communication."
    ]
    (args.out/"P010.json").write_text(json.dumps(doc,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
