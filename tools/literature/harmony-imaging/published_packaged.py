"""Compare the five journal-supplied P113 nuclear intensity projections with packaged OmicsMatic."""
import argparse
import csv
import json
from pathlib import Path
from published_measurements import PANELS, sha256
from verify_export import verify


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--java", type=Path, required=True)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--raw", type=Path, required=True)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--inputs", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    if args.out.exists():
        raise FileExistsError(args.out)
    args.work.mkdir()
    manifest = {r["name"]: r for r in json.loads(args.inputs.read_bytes())}
    summaries, sources = {}, {}
    for panel, (number, groups, metric, n) in PANELS.items():
        path = args.raw / f"P113-MOESM{number}.txt"
        if sha256(path.read_bytes()) != manifest[path.name]["sha256"]:
            raise ValueError(f"Unknown source bytes for {panel}")
        metrics = args.work / (panel + "-metric.txt")
        metrics.write_text(metric + "\n", encoding="utf-8")
        work = args.work / panel
        params = argparse.Namespace(java=args.java, jar=args.jar, input=path, work=work, metrics=metrics,
                                    layout="table", delimiter="tab", group_by=",".join(groups), positive_at_least=None)
        verify(params)
        reference = json.loads((work / "comparison.json").read_bytes())
        observations = work / "packaged" / "observations.tsv"
        with observations.open(encoding="utf-8", newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            if reader.fieldnames != ["source_record", *groups, metric]:
                raise ValueError("Unexpected projected columns")
            positions = [int(r["source_record"]) for r in reader]
            if positions != list(range(2, n + 2)) or reference["source_rows_matched"] != n:
                raise ValueError("Unexpected record provenance or row count")
        reference.update(input=path.name, observations_sha256=sha256(observations.read_bytes()), source_records_in_order=n)
        with (work / "packaged" / "summary.tsv").open(encoding="utf-8", newline="") as f:
            reference["group_measurements"] = list(csv.DictReader(f, delimiter="\t"))
        summaries[panel] = reference
        sources[path.name] = n
    result = dict(status="PASS", jar_sha256=sha256(args.jar.read_bytes()), inputs_sha256=sha256(args.inputs.read_bytes()),
                  distinct_input_rows=sum(sources.values()), compared_numeric_observations=sum(v["source_metric_cells_matched"] for v in summaries.values()),
                  compared_group_summaries=sum(v["metric_summaries_matched"] for v in summaries.values()), panels=summaries,
                  source_scope="Original P113 deposited per-nucleus measurements. No raw image pixels or re-segmentation.")
    with args.out.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(result, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
