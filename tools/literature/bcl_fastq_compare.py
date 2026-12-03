"""Compare complete public instrument outputs with nf-core's bcl2fastq digest and Picard FASTQs."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import struct
from contextlib import ExitStack
from pathlib import Path


def record(stream):
    header = stream.readline()
    if not header:
        return None
    bases, plus, qualities = stream.readline(), stream.readline(), stream.readline()
    if not header.startswith(b"@") or plus != b"+\n" or len(bases) != len(qualities) or not bases.endswith(b"\n"):
        raise ValueError("Malformed FASTQ record")
    return header.rstrip(b"\n"), bases, qualities


def native_file(out, sample, read):
    matches = list(out.glob(f"{sample}_S*_L001_R{read}_001.fastq.gz"))
    if len(matches) > 1:
        raise ValueError(f"Duplicate output for {sample}, read {read}")
    return matches[0] if matches else None


def position_pairs(root):
    layout=next((root/"nova-run").glob("*/Data/Intensities/s.locs"))
    flags=next((root/"nova-run").glob("*/Data/Intensities/BaseCalls/L001/*.filter")).read_bytes()[12:]
    data=layout.read_bytes()
    assert struct.unpack_from("<IfI",data)==(1,1.0,len(flags))
    def f32(x):
        return struct.unpack("<f",struct.pack("<f",x))[0]
    for passed,(x,y) in zip(flags,struct.iter_unpack("<ff",data[12:]),strict=True):
        if passed:
            vendor=tuple(math.floor(v*10.0+1000.5) for v in (x,y))
            picard=tuple(math.floor(f32(f32(v*10.0)+1000.0)+0.5) for v in (x,y))
            yield vendor,picard


def compare_group(out, direct, sample, template_reads, index_reads, rounding):
    # Picard's header may substitute the assigned sample index or omit the read number.
    # Its separate index FASTQs retain the observed calls for every cluster.
    count = rounded = 0
    with ExitStack() as stack:
        reads = [stack.enter_context(gzip.open(direct/f"{sample}.{r}.fastq.gz","rb")) for r in range(1,template_reads+1)]
        indexes = [stack.enter_context(gzip.open(direct/f"{sample}.barcode_{r}.fastq.gz","rb")) for r in range(1,index_reads+1)]
        paths = [native_file(out,sample,r) for r in range(1,template_reads+1)]
        native = [stack.enter_context(gzip.open(p,"rb")) if p else None for p in paths]
        while True:
            records = [record(s) for s in reads]
            tags = [record(s) for s in indexes]
            actual = [record(s) if s else None for s in native]
            if records[0] is None:
                assert all(v is None for v in records+tags+actual)
                break
            assert all(v is not None for v in records+tags+actual)
            cluster = records[0][0].split(b" ",1)[0]
            assert all(v[0].split(b" ",1)[0] == cluster for v in records+tags)
            tag = b"+".join(r[1].strip() for r in tags)
            for ordinal, (ref, obs) in enumerate(zip(records,actual),1):
                observed,tail=obs[0].split(b" ",1)
                assert tail==str(ordinal).encode()+b":N:0:"+tag
                if observed!=cluster:
                    op,ox,oy=observed.rsplit(b":",2)
                    rp,rx,ry=cluster.rsplit(b":",2)
                    assert op==rp and ((int(ox),int(oy)),(int(rx),int(ry))) in rounding, (sample,ordinal,count,obs[0],cluster)
                    rounded+=1
                assert ref[1:] == obs[1:], (sample,ordinal,count)
            count += 1
    return count,rounded


def mismatch_control(root, out):
    with (root/"hiseq-groups.csv").open() as sheet:
        expected={r["index"].encode():r["Sample_ID"] for r in csv.DictReader(line for line in sheet if not line.startswith("["))}
    # Independently enumerate the accepted Hamming balls, including N as a differing base.
    lookup = {}
    for index,name in expected.items():
        candidates = {index}
        for i in range(len(index)):
            candidates.update(index[:i]+bytes([b])+index[i+1:] for b in b"ACGTN")
        for key in candidates:
            assert lookup.setdefault(key,name)==name
    counts={name:0 for name in [*expected.values(),"Undetermined"]}
    with ExitStack() as stack:
        templates=[stack.enter_context(gzip.open(root/"picard-hiseq-stream-raw"/f"all.{r}.fastq.gz","rb")) for r in (1,2)]
        idx=stack.enter_context(gzip.open(root/"picard-hiseq-stream-raw/all.barcode_1.fastq.gz","rb"))
        handles={}
        for name in counts:
            paths=[native_file(out,name,r) for r in (1,2)]
            handles[name]=[stack.enter_context(gzip.open(p,"rb")) if p else None for p in paths]
        while (tag:=record(idx)) is not None:
            index=tag[1].strip()
            name=lookup.get(index,"Undetermined")
            counts[name]+=1
            cluster=tag[0].split(b" ",1)[0]
            for r,stream in enumerate(templates,1):
                ref=record(stream)
                actual=record(handles[name][r-1])
                assert ref[0].split(b" ",1)[0]==cluster
                assert actual==(cluster+b" "+str(r).encode()+b":N:0:"+index,ref[1],ref[2]),(name,r,counts[name])
        assert all(record(f) is None for f in templates)
        assert all(record(f) is None for group in handles.values() for f in group if f)
    return counts


def main(root,case):
    out=root/("final-"+case)/"results"
    if case=="miseq":
        with gzip.open(next(out.glob("*.fastq.gz")),"rb") as f: digest=hashlib.file_digest(f,"md5").hexdigest()
        snap=json.loads((root/"vendor-snapshot.json").read_bytes())
        reference=snap["homo sapiens illumina [bcl]"]["content"][0]["0"][0][1].split(":md5,")[1]
        assert digest==reference
        return dict(complete_decompressed_fastq_md5=digest,reference_digest_equal=True)
    rounded=0
    if case=="hiseq-one":
        counts=mismatch_control(root,out)
    else:
        direct,templates,indexes={"hiseq-exact":("picard-hiseq-groups-raw",2,1),
                                 "nova-pairs":("picard-nova-control",1,2),"nova-sheet":("picard-nova-out",1,2)}[case]
        rounding={pair for pair in position_pairs(root) if pair[0]!=pair[1]} if case.startswith("nova-") else set()
        counts={}
        for p in sorted((root/direct).glob("*.1.fastq.gz")):
            sample=p.name.removesuffix(".1.fastq.gz")
            counts[sample],diff=compare_group(out,root/direct,sample,templates,indexes,rounding)
            rounded+=diff
        if case=="nova-sheet":
            assert counts["Undetermined"]==sum(counts.values())
            with gzip.open(native_file(out,"Undetermined",1),"rb") as stream:
                for xy,_ in position_pairs(root):
                    header=record(stream)[0].split(b" ",1)[0].rsplit(b":",2)
                    assert (int(header[1]),int(header[2]))==xy
                assert record(stream) is None
    with (out/"samples.tsv").open() as stream:
        summary={r["sample_id"]:int(r["passing_clusters"]) for r in csv.DictReader(stream,delimiter="\t")}
    assert counts==summary,(counts,summary)
    return dict(clusters=sum(counts.values()),sample_counts=counts,bases_qualities_observed_indexes_and_order_equal=True,
                unexplained_coordinate_differences=0,picard_coordinate_rounding_differences=rounded,
                all_native_coordinates_checked_against_original_locs=(case=="nova-sheet"))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("case",choices=["miseq","hiseq-exact","hiseq-one","nova-pairs","nova-sheet"])
    a=p.parse_args()
    print(json.dumps(main(a.root,a.case),indent=2))
