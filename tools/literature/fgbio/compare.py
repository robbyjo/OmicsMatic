"""Compare all alignments, molecular families, numeric metrics, QC plots, and actual indexed queries."""
import argparse
import array
import collections
import csv
from contextlib import closing
import hashlib
import json
from itertools import zip_longest
from pathlib import Path

import pysam
import pypdfium2 as pdf


def sha(path):
    with path.open("rb") as f:
        h=hashlib.sha256()
        for b in iter(lambda:f.read(4<<20),b""):h.update(b)
    return h.hexdigest()


def alignment(r):
    tags=[]
    for name,value,kind in r.get_tags(with_value_type=True):
        if isinstance(value,array.array):
            value=(value.typecode,value.tobytes())
        tags.append((name,kind,value))
    return (r.query_name,r.flag,r.reference_id,r.reference_start,r.mapping_quality,r.cigartuples,r.next_reference_id,
            r.next_reference_start,r.template_length,r.query_sequence,bytes(r.query_qualities or ()),sorted(tags))


def compare_bam(left,right):
    total=0
    expected_windows=set()
    molecules=set()
    with pysam.AlignmentFile(left,"rb",check_sq=False) as a,pysam.AlignmentFile(right,"rb",check_sq=False) as b:
        ha=a.header.to_dict();hb=b.header.to_dict()
        # Separate invoked command lines from the scientific header, retaining every other PG field.
        for h in (ha,hb):
            for pg in h.get("PG",[]):pg.pop("CL",None)
        assert ha==hb,(left,"headers")
        for x,y in zip_longest(a.fetch(until_eof=True),b.fetch(until_eof=True)):
            assert x is not None and y is not None and alignment(x)==alignment(y),(left,"record",total)
            total+=1
            if x.has_tag("MI"):molecules.add(x.get_tag("MI"))
            if x.reference_id>=0:
                expected_windows.update((x.reference_name,j) for j in range(x.reference_start//16384, max(x.reference_start,(x.reference_end or x.reference_start+1)-1)//16384+1))
    out={"records":total,"all_record_fields_equal":True,"record_order_equal":True,
         "all_header_fields_except_program_command_lines_equal":True,"molecular_ids":len(molecules)}
    la=left.with_suffix(".bai"); rb=right.with_suffix(".bai")
    assert la.is_file()==rb.is_file(),(left,"BAM index presence")
    if la.is_file():
        with pysam.AlignmentFile(left,"rb") as a,pysam.AlignmentFile(right,"rb") as b:
            assert a.has_index() and b.has_index()
            expected_windows.add((a.references[0],0))
            hits=0
            for contig,j in sorted(expected_windows):
                x=[alignment(r) for r in a.fetch(contig,j*16384,(j+1)*16384)]
                y=[alignment(r) for r in b.fetch(contig,j*16384,(j+1)*16384)]
                assert x==y,(left,contig,j)
                hits+=len(x)
        out["index"]={"original_bytes":la.stat().st_size,"packaged_bytes":rb.stat().st_size,"bytes_equal":sha(la)==sha(rb),
                      "all_occupied_16kb_windows_and_leading_window_equal":True,"windows":len(expected_windows),"alignment_hits":hits}
    return out


def metrics(left,right):
    txt=sorted(x.name for x in left.glob("*.txt"))
    assert txt==sorted(x.name for x in right.glob("*.txt")) and len(txt)==5
    tables=[]
    for name in txt:
        a,b=left/name,right/name
        assert sha(a)==sha(b),(name,"metrics")
        with a.open() as stream:
            r=csv.reader(stream,delimiter="\t");header=next(r);rows=sum(1 for _ in r)
        assert rows>0
        tables.append({"name":name,"rows":rows,"columns":len(header),"bytes_equal":True,"sha256":sha(a)})
    plots=[]
    with closing(pdf.PdfDocument(left/"metrics.duplex_qc.pdf")) as direct,closing(pdf.PdfDocument(right/"metrics.duplex_qc.pdf")) as package:
        assert len(direct)==len(package)==8
        for i in range(len(direct)):
            a=direct[i].render(scale=1);b=package[i].render(scale=1)
            aa=hashlib.sha256(a.buffer).hexdigest();bb=hashlib.sha256(b.buffer).hexdigest()
            assert aa==bb and a.width==b.width and a.height==b.height,(i,"PDF")
            plots.append({"page":i+1,"width":a.width,"height":a.height,"pixels_equal":True,"rgb_sha256":aa})
    return {"tables":tables,"pdf_pages":plots,"renderer":"pypdfium2 4.30.1, scale 1.0"}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--jar-dir",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();w=a.work
    original={k:sha(a.jar_dir/v/("fgbio-"+v+".jar")) for k,v in (("P036","2.2.1"),("P137","1.3.0"))}
    assert original=={"P036":"bb875e9a9218b841f39bdd007492b56be25b4d112ef7c22311c554b7b60fcd2c",
                      "P137":"f35f0287848516d6ac40eb248cccba9fc39c516aa1cfa05e71a86e67bb3dfd42"}
    result={"status":"PASS","jar_sha256":sha(a.jar),"original_jar_sha256":original,"controls":[],"native_controls":[]}
    for name in ("P036-designed","P036-observed","P137-simplex","P137-observed"):
        left=w/("direct-"+name);right=w/("final-"+name)
        profile=name.split("-")[0]
        stage_names=["reads","raw-zip","group","called","consensus-zip","filtered"]+(["clipped"] if profile=="P036" else [])
        stages=[]
        for op in stage_names:
            comp=compare_bam(left/op/"output.bam",right/op/"output.bam")
            assert comp["records"]>0
            stages.append(dict(label=op,stage_is_packaged=profile=="P036" or op not in ("raw-zip","consensus-zip"),**comp))
        hleft=left/"group/family-size-histogram.txt";hright=right/"group/family-size-histogram.txt"
        assert sha(hleft)==sha(hright)
        control={"label":name,"profile":profile,"source":("External public paired human SRR6109255 tiny test data" if name.endswith("observed")
                 else "Deterministic human-reference templates with known molecular families"),"stages":stages,"grouped_histogram_equal":True,
                 "histogram_sha256":sha(hleft)}
        if profile=="P036": control["metrics"]=metrics(left/"metrics",right/"metrics")
        result["controls"].append(control)
    for n,f,h in (("fixture-p137","originals/adjacency.bam","originals/adjacency-histogram.txt"),
                  ("direct-P137-simplex","direct-P137-simplex/group/output.bam","direct-P137-simplex/group/family-size-histogram.txt"),
                  ("direct-P137-observed","direct-P137-observed/group/output.bam","direct-P137-observed/group/family-size-histogram.txt"),
                  ("empty","empty/group.bam","empty/hist.tsv"),("filtered","filtered/group.bam","filtered/hist.tsv")):
        dest=w/("final-native-"+n)
        data=compare_bam(w/f,dest/"output.bam")
        assert sha(w/h)==sha(dest/"family-size-histogram.txt")
        result["native_controls"].append(dict(label=n,grouped_histogram_equal=True,histogram_sha256=sha(w/h),**data))
    direct=w/"originals/adjacency.bam"
    extra=compare_bam(direct,w/"final-adjacency/output.bam")
    groups=collections.defaultdict(lambda:collections.defaultdict(set))
    with pysam.AlignmentFile(direct,"rb") as bam:
        for r in bam:
            groups[r.query_name.rsplit("-",1)[0]][r.get_tag("MI")].add(r.get_tag("RX"))
    exp=json.loads((w/"fixture-p137/group-expectations.json").read_text())
    for n,f in exp["expected_umi_families"].items():
        assert sorted(sorted(g) for g in groups[n].values())==sorted(f)
    assert sorted(sorted(g) for g in groups["tied-child"].values())==[["AAAA","AAAT"],["AATT"]]
    result["tagged_upstream_group_tests"]={"release":"1.3.0","source":exp["upstream"],"expectation_sets_checked":len(exp["expected_umi_families"]),
                                           "tied_shared_child_checked":True,"packaged_original":extra}
    result["limits"]=["P036 and P137 historical cohort replays require controlled EGA input. The observed SRR6109255 software control comes from a different study.",
                      "The P036 known template uses 8M1S142T twice; the external test data use their original 10M1S+T twice. P137 positive index control uses a third read (8M). The historical P137 extraction structure and caller minimum are unreported.",
                      "P137 uses 1 as a declared calling minimum and the reported filtering minimum of 2. Its control bridges use 2.2.1 ZipperBams for tag-preserving alignment; those bridges are excluded from P137 adapter coverage. BWA/SAMtools are run independently of the fgbio adapter."]
    with a.out.open("x",encoding="utf-8") as stream:
        json.dump(result,stream,indent=2);stream.write("\n")


if __name__=="__main__":
    main()
