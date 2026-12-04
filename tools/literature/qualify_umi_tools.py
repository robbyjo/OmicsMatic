"""Compare the packaged CLI with UMI-tools 1.0.1 on the authors' test inputs and known barcode groups."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess as sp
import sys

import pysam
from umi_tools.network import UMIClusterer


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(cmd, cwd, expect=0):
    env=dict(os.environ,PYTHONHASHSEED="0")
    result=sp.run(list(map(str,cmd)),cwd=cwd,env=env,stdout=sp.PIPE,stderr=sp.STDOUT,timeout=300)
    if result.returncode!=expect:
        raise RuntimeError(f"Unexpected exit {result.returncode} for {cmd}: {result.stdout[-1700:]!r}")


def groups(path):
    with path.open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    by_group=defaultdict(set)
    for r in rows: by_group[r["representative"]].add(r["barcode"])
    if sum(len(s) for s in by_group.values())!=len(rows): raise ValueError("Repeated barcode row")
    return rows, {frozenset(x) for x in by_group.values()}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ["jar","reference","out"]:p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args();work=a.out.resolve();work.mkdir(parents=True,exist_ok=False)
    ref=a.reference.resolve();jar=a.jar.resolve()
    cmd=["java","-jar",str(jar),"umi-tools"]
    def packaged(name,method,opts,status=0):
        dest=work/name
        run(cmd+["--method",method,*opts,"--out",dest,"--no-config"],work,status)
        return dest
    observed={}
    for name,bam,method,cli,extra,gold in [
        ("single","chr19.bam","dedup",[],[],None),
        ("tags","chr19_tag.bam","dedup",["--umi-source","tag","--umi-tag","RX"],["--extract-umi-method=tag","--umi-tag=RX"],None),
        ("pairs","paired.bam","dedup",["--paired","true"],["--paired"],None),
        ("filtered-pairs","paired.bam","dedup",["--paired","true","--unpaired-reads","discard","--chimeric-pairs","discard","--unmapped-reads","discard"],
             ["--paired","--unpaired-reads=discard","--chimeric-pairs=discard","--unmapped-reads=discard"],None),
        ("gene","chr19_gene_tags.bam","count",["--umi-source","umis","--gene-tag","XF","--skip-tags-regex","^[__|Unassigned]"],
             ["--extract-umi-method=umis","--gene-tag=XF","--skip-tags-regex=^[__|Unassigned]"],"count_single_gene_tag.tsv"),
        ("cell","chr19_gene_tags.bam","count",["--umi-source","umis","--gene-tag","XF","--skip-tags-regex","^[__|Unassigned]","--per-cell","true"],
             ["--extract-umi-method=umis","--gene-tag=XF","--skip-tags-regex=^[__|Unassigned]","--per-cell"],"count_single_cells_gene_tag.tsv")]:
        direct=work/("direct-"+name);direct.mkdir()
        file="counts.tsv" if gold else "deduplicated.bam"
        args=["--stdin="+str(ref/bam),"--stdout="+file,"--log=original.log","--random-seed=123456789","--method=directional","--edit-distance-threshold=1"]
        run([sys.executable,"-s","-m","umi_tools.umi_tools",method,*args,*extra],direct)
        dest=packaged(name,method,["--bam",ref/bam,"--python",sys.executable,"--seed","123456789",*cli])
        if gold:
            assert (dest/file).read_bytes()==(direct/file).read_bytes()==(ref/gold).read_bytes()
            record_hash=sha(direct/file)
            n=len((dest/file).read_text().splitlines())-1
        else:
            def records(path):
                with pysam.AlignmentFile(str(path)) as handle:return [r.to_string() for r in handle]
            original=records(direct/file)
            assert original==records(dest/file)
            record_hash=hashlib.sha256(("\n".join(original)+"\n").encode()).hexdigest()
            n=len(original)
        observed[name]=dict(records_or_count_rows=n,record_stream_sha256=record_hash,source_table_exact=bool(gold),direct_records_exact=True,summary=json.loads((dest/"summary.json").read_bytes()))
        observed[name]["summary"].pop("argv",None)
        if name=="pairs":
            assert observed[name]["summary"]["output_mates"]==dict(first_mate_records=114,second_mate_records=43,other_records=0)
            warning=(dest/"WARNINGS.md").read_text()
            assert "114 first mates and 43 second mates" in warning and "Chimeric read pairs" in warning
    assert observed["pairs"]["record_stream_sha256"] != observed["filtered-pairs"]["record_stream_sha256"]
    with pysam.AlignmentFile(str(ref/"chr19.bam")) as f:
        real=Counter(r.query_name.rsplit("_",1)[-1] for r in f if not r.is_unmapped)
    controls={"AAAAAAAAAAAA":120,"CCCAAAAAAAAA":34,"CCCCCCAAAAAA":7,"GGGGGGGGGGGG":3,
              "TTTTTTTTTTTT":8,"TTTTTTTTTCCC":8,"ACGTACGTACGT":40,"TGCAACGTACGT":2}
    collapse={}
    for label,data,d in [("planted",controls,3),("chr19",real,1),("exact",controls,0),("connected",controls,12)]:
        table=work/(label+".tsv")
        table.write_text("barcode\tcount\n"+"".join(f"{k}\t{v}\n" for k,v in data.items()))
        for net in (["cluster","directional","adjacency"] if label in ("planted","chr19") else ["cluster"]):
            upstream=UMIClusterer(cluster_method=net)({k.encode():v for k,v in data.items()},d)
            expected={frozenset(k.decode() for k in group) for group in upstream}
            if label=="planted" and net=="cluster":
                assert expected=={frozenset(list(controls)[:3]), frozenset([list(controls)[3]]),frozenset(list(controls)[4:6]),frozenset([list(controls)[6]]),frozenset([list(controls)[7]])}
            for engine in (["native","upstream"] if net=="cluster" else ["upstream"]):
                name=f"{label}-{net}-{engine}"
                options=["--counts",table,"--distance",str(d),"--network",net,"--engine",engine]
                if engine=="upstream": options+=["--python",sys.executable]
                dest=packaged(name,"collapse",options);rows,actual=groups(dest/"groups.tsv")
                assert actual==expected and len(rows)==len(data)
                membership={k:g for g in expected for k in g}
                for row in rows:
                    k=row["barcode"];group=membership[k];high=max(data[x] for x in group)
                    assert int(row["count"])==data[k] and int(row["group_count"])==sum(data[x] for x in group)
                    assert int(row["tied_maxima"])==sum(data[x]==high for x in group) and data[row["representative"]]==high
                collapse[name]=dict(barcodes=len(rows),groups=len(actual),reads=sum(data.values()),distance=d,
                                    partition_and_counts_exact=True,tied_groups=sum(sum(data[k]==max(data[x] for x in g) for k in g)>1 for g in expected))
    failure={}
    bad=work/"invalid.tsv";bad.write_text("barcode\tcount\nAAA\t1\nAA\t2\n")
    for name,method,opts,status in [
        ("missing","dedup",["--bam",ref/"chr19.bam","--python",work/"no-python"],3),
        ("invalid","collapse",["--counts",bad,"--network","cluster","--distance","3"],2),
        ("untagged","dedup",["--bam",ref/"chr19.bam","--umi-source","tag","--umi-tag","RX","--python",sys.executable],2)]:
        dest=packaged(name,method,opts,status)
        assert (dest/"WARNINGS.md").is_file() and not any((dest/n).exists() for n in ["groups.tsv","deduplicated.bam","counts.tsv"])
        failure[name]=status
    q=dict(jar_sha256=sha(jar),alignments=observed,collapse=collapse,failure_controls=failure)
    (work/"qualification.json").write_text(json.dumps(q,indent=2)+"\n")
    print(json.dumps({k:v["records_or_count_rows"] for k,v in observed.items()}),len(collapse),"barcode comparisons",flush=True)


if __name__=="__main__":
    main()
