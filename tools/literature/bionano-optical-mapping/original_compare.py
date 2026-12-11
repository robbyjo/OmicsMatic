"""Compare the original Bionano converter's VCF to the GIAB deposited control by stable SMAP ID."""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path


def file_sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            digest.update(block)
    return digest.hexdigest()


def read_vcf(path):
    headers, records, types = [], {}, Counter()
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("#"):
            headers.append(line)
            continue
        fields = line.split("\t")
        if len(fields) != 10 or fields[2] in records:
            raise ValueError(f"Expected unique ID and ten columns in {path}: {line}")
        info = dict(item.split("=", 1) for item in fields[7].split(";") if "=" in item)
        records[fields[2]] = fields
        types[info["SVTYPE"]] += 1
    return headers, records, types


def describe(path, headers, records, types):
    body = "\n".join("\t".join(row) for row in records.values()) + "\n"
    return {
        "bytes": path.stat().st_size,
        "sha256": file_sha256(path),
        "body_utf8_lf_sha256": hashlib.sha256(body.encode("utf-8")).hexdigest(),
        "records": len(records),
        "types": dict(sorted(types.items())),
        "recorded_reference": next(line.split("=", 1)[1] for line in headers if line.startswith("##reference=")),
        "sample": headers[-1].split("\t")[-1],
    }


def compare(direct, deposited, log):
    dh, dr, dt = read_vcf(direct)
    ph, pr, pt = read_vcf(deposited)
    common = dr.keys() & pr.keys()
    columns = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE"]
    disagree = dict.fromkeys(columns, 0)
    differing_info_keys, transitions = Counter(), Counter()
    exact = 0
    for name in common:
        a, b = dr[name], pr[name]
        exact += a == b
        for col, av, bv in zip(columns, a, b):
            disagree[col] += av != bv
        av = dict(x.partition("=")[::2] for x in a[7].split(";"))
        bv = dict(x.partition("=")[::2] for x in b[7].split(";"))
        for key in av.keys() | bv.keys():
            differing_info_keys[key] += av.get(key) != bv.get(key)
        if av["SVTYPE"] != bv["SVTYPE"]:
            transitions[(av["SVTYPE"], bv["SVTYPE"])] += 1
    warnings = [line for line in log.read_text(encoding="utf-8").splitlines() if line.upper().startswith("WARNING")]
    direct_shared = [name for name in dr if name in common]
    deposited_shared = [name for name in pr if name in common]
    return {
        "original": describe(direct, dh, dr, dt),
        "deposited": describe(deposited, ph, pr, pt),
        "common_ids": len(common), "identical_ten_column_records": exact,
        "shared_ids_same_order": direct_shared == deposited_shared,
        "direct_only": [dr[name] for name in dr if name not in pr],
        "deposited_only": [pr[name] for name in pr if name not in dr],
        "different_columns_on_common_ids": disagree,
        "different_info_on_common_ids": {k: v for k, v in sorted(differing_info_keys.items()) if v},
        "types_changed_direct_to_deposited": [
            {"original": a, "deposited": b, "records": n} for (a, b), n in sorted(transitions.items())
        ],
        "converter_log": {"bytes": log.stat().st_size, "sha256": file_sha256(log), "warning_lines": len(warnings)},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("direct_vcf", "deposited_vcf", "converter_log", "output_json"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    result = compare(args.direct_vcf, args.deposited_vcf, args.converter_log)
    args.output_json.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
