"""Quantify MosCoverY exon-selection sensitivity to the copy-number count threshold."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()


def coordinate(row):
    return row["CHR"], int(row["start"]), int(row["end"])


def prepare(data, counts, output):
    counts_by_exon = {}
    for row in rows(counts):
        key = coordinate(row)
        if key in counts_by_exon:
            raise ValueError("Duplicate copy-number count record: "+str(key))
        counts_by_exon[key] = (row["n_gain"], row["n_loss"])
    eligible, excluded = [], Counter()
    for exon in rows(data):
        if exon["chrY"]=="1":
            eligible.append(exon)
            continue
        gain, loss = map(int, counts_by_exon[coordinate(exon)])
        if max(gain,loss)>10:
            raise ValueError("Inclusive reference contains a control above either cutoff")
        if max(gain,loss)<10:
            eligible.append(exon)
        else:
            excluded[(gain==10,loss==10)] += 1
    if len(eligible)!=41_149+184 or sum(excluded.values())!=4_836:
        raise ValueError("Candidate inventory differs from the author release")
    with output.open("x",encoding="utf-8",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(eligible[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(eligible)
    return dict(inclusive_sha256=digest(data),count_file_sha256=digest(counts),strict_sha256=digest(output),
                distinct_count_records=len(counts_by_exon),unchanged_y_exons=184,
                candidate_autosomal_inclusive=45_985,candidate_autosomal_strict=41_149,
                gain_only_at_10=excluded[(True,False)],loss_only_at_10=excluded[(False,True)],
                both_at_10=excluded[(True,True)])


def selections(path):
    assignments, slots, sets = set(), set(), {}
    for row in rows(path):
        t,c = row["treated_id"],row["control_id"]
        assignments.add((t,c))
        slots.add((t,c,int(row["round"])))
        sets.setdefault(t,set()).add(c)
    controls = {c for _,c in assignments}
    if not len(slots)==len(assignments)==len(controls):
        raise ValueError("Duplicate slots, assignments or control reuse in "+str(path))
    return assignments, slots, sets, controls


def compare(inclusive, strict, strict_candidates):
    first, first_slots, first_sets, first_controls=selections(inclusive)
    second, second_slots, second_sets, second_controls=selections(strict)
    eligible={row["id"] for row in rows(strict_candidates) if row["chrY"]=="0"}
    if not second_controls <= eligible:
        raise ValueError("Strict fit selected a control outside the specified threshold")
    return dict(inclusive_pair_file_sha256=digest(inclusive),strict_pair_file_sha256=digest(strict),
                strict_candidate_table_sha256=digest(strict_candidates),
                inclusive_controls=len(first_controls),strict_controls=len(second_controls),
                inclusive_controls_ineligible_under_strict_rule=len(first_controls-eligible),
                eligible_inclusive_controls_no_longer_selected=len((first_controls & eligible)-second_controls),
                controls_selected_only_by_strict_rule=len(second_controls-first_controls),
                shared_controls=len(first_controls & second_controls),
                shared_control_jaccard=len(first_controls & second_controls)/len(first_controls | second_controls),
                same_y_control_assignments=len(first & second),same_slots=len(first_slots & second_slots),
                unchanged_y_control_sets=sum(first_sets.get(t,set())==second_sets.get(t,set()) for t in first_sets),
                matched_y_inclusive=len(first_sets),matched_y_strict=len(second_sets),
                y_with_100_inclusive=sum(len(v)==100 for v in first_sets.values()),
                y_with_100_strict=sum(len(v)==100 for v in second_sets.values()))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="operation",required=True)
    make=sub.add_parser("prepare")
    for k in ("data","counts","out"):
        make.add_argument("--"+k,type=Path,required=True)
    comp=sub.add_parser("compare")
    for k in ("inclusive-pairs","strict-pairs","strict-data"):
        comp.add_argument("--"+k,type=Path,required=True)
    args=p.parse_args()
    if args.operation=="prepare":
        result=prepare(args.data,args.counts,args.out)
    else:
        result=compare(args.inclusive_pairs,args.strict_pairs,args.strict_data)
    print(json.dumps(result,indent=2,sort_keys=True))
