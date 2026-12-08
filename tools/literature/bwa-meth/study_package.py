"""Compare native and original reference conversion on public P174 GRCh38 DMR windows and historical view flags."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def run(root,jar,bin,legacy=None,expect_colon_rejection=False):
    w=json.loads(gzip.decompress((root/"GRCh38-S8-windows.json.gz").read_bytes()))
    source=root/"S8-reference.fa"
    names={k:k.replace(":","_") for k in w} if legacy else {k:k for k in w}
    assert len(set(names.values()))==len(w)
    crosswalk="".join(k+"\t"+names[k]+"\n" for k in sorted(w))
    (root/"window-crosswalk.tsv").write_text(crosswalk)
    with source.open("x") as f:
        for name,seq in sorted(w.items()):
            f.write(">"+names[name]+"\n")
            for pos in range(0,len(seq),60):f.write(seq[pos:pos+60]+"\n")
    env=dict(os.environ,PATH=str(bin)+":"+os.environ["PATH"])
    original=bin/"bwameth.py";st=bin/"samtools"
    with (root/"index-comparison.log").open("x") as log:
        def cmd(args):
            subprocess.run(list(map(str,args)),check=True,stdout=log,stderr=subprocess.STDOUT,env=env)
        cmd([original,"index",source])
        cmd(["java","-Xmx512m","-jar",jar,"bwa-meth","prepare-reference","--reference",source,"--out",root/"native-reference"])
        try:
            cmd(["java","-Xmx512m","-jar",jar,"bwa-meth","index","--reference",source,"--bwameth",original,"--out",root/"packaged-index"])
        except subprocess.CalledProcessError as exc:
            if not expect_colon_rejection or exc.returncode!=2:raise
            warning=(root/"packaged-index/WARNINGS.md").read_text()
            assert "FAIL2" in warning and "colon" in warning.lower()
            return
        if expect_colon_rejection:raise AssertionError("Expected final package to reject original coordinate names")
    conv=Path(str(source)+".bwameth.c2t")
    native=root/"native-reference/reference.fa.bwameth.c2t"
    adapter=next((root/"packaged-index").rglob("reference.fa.bwameth.c2t"))
    assert conv.read_bytes()==native.read_bytes()==adapter.read_bytes()
    idxs=[]
    for typ in ["amb","ann","bwt","pac","sa"]:
        a=Path(str(conv)+"."+typ);b=Path(str(adapter)+"."+typ);assert a.read_bytes()==b.read_bytes()
        idxs.append(dict(extension=typ,bytes=a.stat().st_size,sha256=sha(a)))
    sam="@HD\tVN:1.6\n@SQ\tSN:TEST\tLN:2000\n"
    for name,cigar,n in [("one","1M",1),("three","3M",3),("four","4M",4),("five","5M",5),("paired_length","150M",150),("three_plus_softclip","3M1S",4),("three_plus_deletion","3M8D",3)]:
        sam+=f"{name}\t0\tTEST\t1\t60\t{cigar}\t*\t0\t0\t{'A'*n}\t{'I'*n}\n"
    mins={}
    for arg in ["4G","4","5"]:
        proc=subprocess.run([str(st),"view","-@","6","-m",arg,"-b","-"],input=sam.encode(),env=env,check=True,stdout=subprocess.PIPE)
        text=subprocess.run([str(st),"view","-"],input=proc.stdout,check=True,env=env,stdout=subprocess.PIPE).stdout.decode()
        mins[arg]=[line.split()[0] for line in text.splitlines()]
    assert mins["4G"]==mins["4"]==["four","five","paired_length","three_plus_softclip"] and mins["5"]==["five","paired_length"]
    version=subprocess.check_output([str(st),"--version"],env=env).decode(errors="replace").splitlines()[0];assert version=="samtools 1.11"
    result=dict(status="PASS",jar_sha256=sha(jar),original_version="0.2.2",original_bwameth_sha256=sha(original),
                public_reference_windows=len(w),input_bases=sum(map(len,w.values())),converted_records=sum(line.startswith(b">") for line in conv.read_bytes().splitlines()),
                converted_reference_bytes=conv.stat().st_size,converted_sha256=sha(conv),native_original_and_adapter_byte_identical=True,
                original_and_packaged_index_comparison=idxs,samtools_version=version,release_view_minimum_records=mins,
                historical_samtools_interpretation="samtools view 1.11 parses -m with atoi. In the linked workflow view -m 4G retains query-consuming lengths of at least four, while sort -m 4G sets sort memory.")
    if legacy:
        guarded=legacy/"packaged-index"
        warning=(guarded/"WARNINGS.md").read_text()
        assert "FAIL2" in warning and "colon" in warning.lower()
        assert not list(guarded.rglob("*.bwt"))
        older=legacy/"S8-reference.fa.bwameth.c2t"
        assert older.read_bytes()==(legacy/"native-reference/reference.fa.bwameth.c2t").read_bytes()
        def sequences(f):return b"".join(x for x in f.read_bytes().splitlines() if not x.startswith(b">"))
        assert sequences(older)==sequences(conv)
        result["colon_guard"]=dict(original_coordinate_names=len(w),final_native_direct_conversion_equal=True,converted_sha256=sha(older),
                                   packaged_index_status="FAIL2",warning_mentions_colon=True,usable_index_published=False,
                                   safe_aliases=len(set(names.values())),crosswalk_sha256=hashlib.sha256(crosswalk.encode()).hexdigest(),
                                   converted_sequences_identical_after_relabel=True)
    (root/"STUDY-NATIVE.json").write_text(json.dumps(result,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("jar",type=Path);p.add_argument("bin",type=Path)
    p.add_argument("--legacy-guard",type=Path,help="Completed original coordinate-name final-JAR attempt, including the rejected index output.")
    a=p.parse_args();root=a.root.resolve();jar=a.jar.resolve();bin=a.bin.resolve()
    if a.legacy_guard:
        run(root,jar,bin,a.legacy_guard.resolve())
    else:
        diagnostic=root/"coordinate-headers";safe=root/"safe-headers"
        for folder in (diagnostic,safe):
            folder.mkdir();(folder/"GRCh38-S8-windows.json.gz").hardlink_to(root/"GRCh38-S8-windows.json.gz")
        run(diagnostic,jar,bin,expect_colon_rejection=True)
        run(safe,jar,bin,legacy=diagnostic)
        (root/"STUDY-NATIVE.json").write_bytes((safe/"STUDY-NATIVE.json").read_bytes())
