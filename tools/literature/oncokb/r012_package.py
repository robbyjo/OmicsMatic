"""Run the packaged annotated-export filter on measured CUP calls and verify every data cell."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import subprocess

from r012_tables import KEEP, KEYS, LABEL, complete_key, write_tsv


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        parser = csv.DictReader(stream, delimiter="\t")
        rows = list(parser)
        return parser.fieldnames, rows


def molecular_key(row):
    return tuple(row[k] for k in KEYS)


def case(jar, output, name, records, file, lookup=None, authority=None):
    work = output / name
    options = ["java", "-jar", str(jar), "oncokb", "select-annotated", "--input", str(file), "--out", str(work),
               "--label-column", LABEL, "--sample-column", "Sample", "--event-keys", ",".join(KEYS),
               "--no-config", "--no-log"]
    if lookup is not None:
        options += ["--annotations", str(lookup), "--keys", ",".join(KEYS)]
    subprocess.run(options, check=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    original_header, inputs_read = read(file)
    assert len(records) == len(inputs_read)
    audit, expected_selected, by_sample = [], [], defaultdict(list)
    summary = Counter()
    for i, (r, input_row) in enumerate(zip(records, inputs_read), 1):
        key = molecular_key(r)
        complete = complete_key(r)
        present = authority is None or (complete and key in authority)
        matched = "DIRECT" if authority is None else ("MATCHED" if present else ("UNMATCHED" if complete else "INCOMPLETE_KEY"))
        label = r[LABEL] if present else ""
        if authority is not None and present:
            assert authority[key] == {r[LABEL]}, "independent held-out label disagreeing for a seen key"
        decision = matched if not present else ("NO_LABEL" if not label else ("RETAINED" if label in KEEP else "OTHER_LABEL"))
        audit.append(dict(input_row=str(i), match_status=matched, annotation_rows=str(int(present)), source_label=label, decision=decision))
        if decision == "RETAINED":
            expected_selected.append(input_row if authority is None else {**input_row,"ONCOKB_MATCHED_LABEL":label})
        by_sample[r["Sample"]].append((key if complete else None, label, decision))
        summary[(decision, label)] += 1
    assert read(work / "rows.tsv")[1] == audit, "per-event provenance or disposition mismatch"
    expected_header = original_header + (["ONCOKB_MATCHED_LABEL"] if authority is not None else [])
    assert read(work / "selected.tsv") == (expected_header, expected_selected), "selected field value/order mismatch"
    counts = read(work / "counts.tsv")[1]
    assert {(r["decision"],r["source_label"]):int(r["input_rows"]) for r in counts} == summary
    burdens = read(work / "burden.tsv")[1]
    assert set(by_sample) == {r["sample"] for r in burdens}
    assert len(by_sample) == len(burdens)
    zero = total = unresolved = incomplete = recognized = 0
    for b in burdens:
        e = by_sample[b["sample"]]
        identified = [(k,label,d) for k,label,d in e if k is not None]
        assert len({k for k, _, _ in identified}) == len(identified), "duplicate complete event within specimen"
        n = sum(d == "RETAINED" for _, _, d in identified)
        unresolved_n = sum(d in ("NO_LABEL","UNMATCHED") or label in ("Unknown","Inconclusive") for _,label,d in identified)
        assert b["coverage"] == "OBSERVED"
        verify = {"input_rows":len(e),"distinct_complete_events":len(identified),"observed_driver_events":n,
                  "other_events":len(identified)-n-unresolved_n,"unresolved_events":unresolved_n,
                  "discordant_events":0,"incomplete_event_rows":len(e)-len(identified)}
        assert all(int(b[k]) == v for k,v in verify.items()), "per-specimen burden mismatch"
        zero += n == 0
        total += n
        unresolved += unresolved_n
        incomplete += len(e)-len(identified)
        recognized += len(identified)
    return {"input_rows":len(audit),"matched_status":dict(Counter(r["match_status"] for r in audit)),
            "decisions":dict(Counter(r["decision"] for r in audit)),"all_audit_fields_equal":True,
            "returned_rows":len(expected_selected),"retained_fields_checked":len(expected_header)*len(expected_selected),
            "all_retained_fields_and_order_equal":True,"all_aggregate_classes_equal":True,
            "all_specimen_burdens_equal":True,"specimens":len(burdens),"zero_observed_driver_specimens":zero,
            "observed_driver_events":total,"unresolved_events":unresolved,"incomplete_event_rows":incomplete,
            "identified_events":recognized}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("jar",type=Path)
    p.add_argument("inputs",type=Path,help="Output of r012_tables.py --export-private")
    p.add_argument("output",type=Path,help="New private results directory")
    a = p.parse_args()
    a.output.mkdir(mode=0o700)
    reported = a.inputs / "reported.tsv"
    _, rows = read(reported)
    lookup = defaultdict(set)
    for r in rows:
        if complete_key(r):
            lookup[molecular_key(r)].add(r[LABEL])
    assert all(len(x)==1 for x in lookup.values())
    fixed = {"literal_table":case(a.jar,a.output,"literal",rows,reported),
             "full_lookup":case(a.jar,a.output,"joined",rows,a.inputs / "events.tsv",a.inputs / "lookup.tsv",lookup)}
    # Withhold all labels from the latter 21 distinct specimen IDs in original source order.
    # Restrict lookup keys to actually observed training calls and keep every held-out call.
    train_samples = set(list(dict.fromkeys(r["Sample"] for r in rows))[:20])
    train = defaultdict(set)
    hold = []
    fields = [k for k in rows[0] if k != LABEL]
    for r in rows:
        if r["Sample"] in train_samples:
            if complete_key(r):
                train[molecular_key(r)].add(r[LABEL])
        else:
            hold.append(r)
    hold_input, train_lookup = a.output / "held-input.tsv", a.output / "measured-training-lookup.tsv"
    write_tsv(hold_input, fields, ({k:r[k] for k in fields} for r in hold))
    write_tsv(train_lookup,[*KEYS,LABEL],(dict(zip(KEYS,k),**{LABEL:next(iter(v))}) for k,v in train.items()))
    fixed["independent_specimen_holdout"] = case(a.jar,a.output,"held-out",hold,hold_input,train_lookup,train)
    with a.jar.open("rb") as source:
        digest = hashlib.file_digest(source,"sha256").hexdigest()
    print(json.dumps({"jar_sha256":digest,"cases":fixed,
                      "training_specimens":len(train_samples),"training_distinct_keys":len(train)},indent=2))


if __name__ == "__main__":
    main()
