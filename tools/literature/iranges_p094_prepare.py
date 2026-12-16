"""Recreate coordinate inputs and independent closed-interval overlap expectations from P094 Tables 2 and 7."""
import argparse
from bisect import bisect_right
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path

from emmax_study_tables import Workbook

WORKBOOK_SHA = "cc5101918e2377eedac6ad9bc73a0ce7aaccf441ec0ffa6412efb97675e6c689"
RANGE_HEADER = ["id", "seqnames", "start", "end", "strand"]
SERIES = ("cage-adjusted", "cage-unadjusted", "snp", "h3k27ac", "cs17")


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def write(path, header, rows):
    with path.open("x",encoding="utf8",newline="") as stream:
        writer = csv.writer(stream, delimiter="\t",lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def read_sheet(book, name):
    rows = iter(book.rows(name))
    _, header = next(rows)
    for index, values in rows:
        yield index, {v:values.get(k,"") for k,v in header.items()}


def key(chrom, start, end):
    return f"{chrom}-{start}-{end}"


def members(cell):
    return set() if cell in ("", "NA") else set(cell.split(","))


def point_ids(chrom, cell):
    return set() if cell in ("", "NA") else {key(chrom,int(p),int(p)) for p in cell.split(";")}


def ranges(identifiers):
    result = []
    for identifier in sorted(identifiers):
        chrom, start, end = identifier.rsplit("-", 2)
        result.append((identifier,chrom,int(start),int(end),"*"))
    return result


def overlap_index(subject):
    """A prefix maximum of right endpoints makes the backward query complete for nested intervals."""
    by_chrom = defaultdict(list)
    for i, (_,chrom,start,end,_) in enumerate(subject,1):
        by_chrom[chrom].append((start,end,i))
    indexed = {}
    for chrom, intervals in by_chrom.items():
        intervals.sort()
        starts, prefix = [], []
        for start,end,_ in intervals:
            starts.append(start)
            prefix.append(max(prefix[-1],end) if prefix else end)
        indexed[chrom] = intervals,starts,prefix
    return indexed


def compare(out, name, query, subject, annotations):
    indexed = overlap_index(subject)
    hits = []
    expected_members = set()
    counts, extras, absent = [], [], []
    for i, (label,chrom,start,end,_) in enumerate(query,1):
        matched = []
        if chrom in indexed:
            intervals,starts,prefix = indexed[chrom]
            j = bisect_right(starts,end)-1
            while j >= 0 and prefix[j] >= start:
                a,b,k = intervals[j]
                if b >= start:
                    matched.append((k,min(end,b)-max(start,a)+1))
                j -= 1
        matched.sort()
        hits.extend((i,k,w) for k,w in matched)
        expected_members.update(k for k,_ in matched)
        counts.append(len(matched))
        actual = {subject[k-1][0] for k,_ in matched}
        for v in sorted(actual-annotations[i-1]):
            extras.append((label,v))
        for v in sorted(annotations[i-1]-actual):
            absent.append((label,v))
    write(out/(name+"-expected.tsv"),["query","subject","width"],hits)
    write(out/(name+"-extra.tsv"),["peak","subject"],extras)
    write(out/(name+"-absent.tsv"),["peak","subject"],absent)
    write(out/(name+"-subject.tsv"),RANGE_HEADER,subject)
    return dict(query_rows=len(query),subject_rows=len(subject),hit_pairs=len(hits),
                query_rows_with_hits=sum(n>0 for n in counts),distinct_hit_subjects=len(expected_members),
                workbook_annotated_queries=sum(bool(v) for v in annotations),
                workbook_annotated_subjects=len(set().union(*annotations)),
                calculated_pairs_absent_in_workbook=len(extras),workbook_pairs_absent_in_calculated=len(absent),
                expected_sha256=sha(out/(name+"-expected.tsv")))


def prepare(workbook, out):
    if sha(workbook) != WORKBOOK_SHA:
        raise ValueError("Expected the published P094 supplementary workbook")
    out.mkdir(parents=True)
    book = Workbook(workbook)
    try:
        query, annotation = [], {n:[] for n in SERIES}
        for _,r in read_sheet(book,"2_SuppTable2_LINKED"):
            chrom, a, b = r["chr"], int(r["Link_start"]), int(r["Link_end"])
            query.append((key(chrom,a,b),chrom,a,b,"*"))
            annotation["cage-adjusted"].append(members(r["CAGE"]))
            annotation["snp"].append(point_ids(chrom,r["SNPhg38"]))
            annotation["h3k27ac"].append(members(r["H3K27ac_AV"]))
            annotation["cs17"].append(members(r["ChIP_CS17"]))
        annotation["cage-unadjusted"] = annotation["cage-adjusted"]
        if len({r[0] for r in query}) != len(query):
            raise ValueError("Repeated peak coordinates in the link dictionary")
        write(out/"query.tsv",RANGE_HEADER,query)
        adjusted, unadjusted, seen = [], [], set()
        total = duplicates = missing_chrom = 0
        for _,r in read_sheet(book,"7_supp_TABLE_CAGE_data"):
            total += 1
            if not r["chromosome"]:
                missing_chrom += 1
                continue
            chrom = "chr"+r["chromosome"]
            a,b = int(r["start"]),int(r["end"])
            lo,hi = int(r["start_adj"]),int(r["end_adj"])
            ident = key(chrom,lo,hi)
            if (lo,hi) != (a-100,b+100):
                raise ValueError("Unexpected CAGE extension")
            if ident in seen:
                duplicates += 1
                continue
            seen.add(ident)
            adjusted.append((ident,chrom,lo,hi,"*"))
            # Keep the published adjusted label so the sensitivity check compares the same subject identities.
            unadjusted.append((ident,chrom,a,b,"*"))
    finally:
        book.zip.close()
    result = {}
    for name in SERIES:
        if name == "cage-adjusted":
            data = adjusted
        elif name == "cage-unadjusted":
            data = unadjusted
        else:
            data = ranges(set().union(*annotation[name]))
        result[name] = compare(out,name,query,data,annotation[name])
    record = dict(workbook_sha256=WORKBOOK_SHA, verifier_sha256=sha(Path(__file__)),query_sha256=sha(out/"query.tsv"),
                  table7_rows=total,table7_missing_chromosome=missing_chrom,table7_duplicate_named_intervals=duplicates,
                  named_cage_subjects=len(adjusted),literal_chr23=sum(r[1]=="chr23" for r in adjusted),
                  series=result)
    (out/"PREPARE.json").write_text(json.dumps(record,indent=2)+"\n",encoding="utf8")
    return record


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workbook",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    print(json.dumps(prepare(args.workbook,args.out),indent=2))
