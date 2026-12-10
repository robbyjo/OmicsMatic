#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Replay the original Biobambam2 releases on two pinned public human library controls."""
import argparse, csv, gzip, hashlib, json, struct, subprocess
from pathlib import Path

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def run(args, cwd, inp=None, out=None):
    with (open(inp,"rb") if inp else open("/dev/null","rb")) as src:
        with (open(out,"wb") if out else open("/dev/null","wb")) as dst:
            p=subprocess.run([str(x) for x in args],cwd=cwd,stdin=src,stdout=dst,stderr=subprocess.PIPE)
    if p.returncode:raise RuntimeError((list(map(str,args)),p.stderr.decode(errors="replace")[-800:]))
    return p.stderr

def tables(path):
    return [line.split(b"\t") for line in subprocess.check_output(["samtools","view","--no-PG",str(path)]).splitlines()]

PROGRAMS={b"bamadapterfind",b"bamadapterclip",b"bamreset",b"bam12auxmerge",b"bammarkduplicates",b"bamsormadup",b"bamstreamingmarkduplicates"}
def bam_hash(path):
    # Compare every byte in the on-disk BAM reference dictionary and alignment records.
    # Only newly executed program command lines can contain environment-specific paths.
    with gzip.open(path,"rb") as stream:
        assert stream.read(4)==b"BAM\1"
        length=struct.unpack("<i",stream.read(4))[0]
        text=stream.read(length).splitlines()
        header=[]
        for line in text:
            fields=line.split(b"\t")
            if fields[0]==b"@PG" and any(f.startswith(b"PN:") and f[3:] in PROGRAMS for f in fields):
                fields=[f for f in fields if not f.startswith(b"CL:")]
            header.append(b"\t".join(fields))
        h=hashlib.sha256()
        for block in iter(lambda:stream.read(1048576),b""):h.update(block)
    return dict(reference_dictionary_and_records_sha256=h.hexdigest(),normalized_header_sha256=hashlib.sha256(b"\n".join(header)).hexdigest())

def ranked(src,dst,limit=None):
    records=subprocess.check_output(["samtools","view","--no-PG","-h",src]).splitlines()
    head=[l for l in records if l.startswith(b"@")]
    seq=[l.split(b"\t") for l in records if not l.startswith(b"@")][:limit]
    for i,row in enumerate(seq):
        row[0]=str(i).encode()+b"_"+row[0]
        del row[11:]
    subprocess.run(["samtools","view","--no-PG","-bo",dst,"-"],input=b"\n".join(head+[b"\t".join(r) for r in seq])+b"\n",check=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","altai","hg","direct-v79","direct-v76","package-v79","package-v76","out"):
        p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args()
    jar,alt,hg=(x.resolve() for x in (a.jar,a.altai,a.hg))
    assert digest(alt)=="98032f02dfede800ff6b4a3f9b10b7f257710c28a615049cef11f7cc29aafd4b"
    assert digest(hg)=="4418dc48185a349428982c42e6666485a8cb7cd99bcb8647e045f156a417de36"
    direct_bins={"2.0.79":a.direct_v79.resolve(),"2.0.76":a.direct_v76.resolve()}
    pkg_bins={"2.0.79":a.package_v79.resolve(),"2.0.76":a.package_v76.resolve()}
    root=a.out.resolve();root.mkdir(parents=True,exist_ok=False)
    results={};errors={}
    def cli(name,op,flags,version="2.0.79",code=0,bins=None):
        out=root/("pack-"+name)
        cmd=["java","-jar",jar,"biobambam2",op,"--version",version,"--bin-dir",bins or pkg_bins[version],*flags,"--out",out]
        r=subprocess.run([str(f) for f in cmd],cwd=root,text=True,capture_output=True)
        assert r.returncode==code,(name,r.returncode,r.stderr[-1000:])
        if code:
            warning=(out/"WARNINGS.md").read_text()
            assert ("SKIP3" if code==3 else "FAIL2") in warning and not (out/"reads.bam").exists()
            errors[name]=dict(code=code,warning=warning.strip())
        return out
    def case(name,op,inp,binary,opts,flags=(),version="2.0.79",named_io=False,source=None):
        direct=root/("direct-"+name);direct.mkdir()
        output=direct/"reads.bam"
        args=[direct_bins[version]/binary,"level=0","verbose=0",*opts]
        if named_io:
            args+=["I="+str(inp),"O="+str(output),"M=metrics.txt","tmpfile=tmp"]
            run(args,direct)
        else:
            if source:args.append(str(source))
            run(args,direct,inp,output)
        pack=cli(name,op,["--bam",inp,"--level","0",*flags],version)
        check(name,direct,pack)
        return direct,pack
    def metrics(path):
        return [l for l in path.read_bytes().splitlines() if l.strip() and not (l.startswith(b"# ") or l.startswith(b"#\t"))]
    def check(name,direct,pack):
        raw=bam_hash(direct/"reads.bam")
        assert raw==bam_hash(pack/"reads.bam"),name
        with (pack/"records.tsv").open() as f:
            counts=[{k:int(v) if k!="stage" else v for k,v in row.items()} for row in csv.DictReader(f,delimiter="\t")]
        result=dict(**raw,record_summary=counts)
        for filename in ["metrics.txt","sort-metrics.txt"]:
            if (direct/filename).exists():
                ref=metrics(direct/filename)
                assert ref and ref==metrics(pack/filename),(name,filename)
                result[filename]=hashlib.sha256(b"\n".join(ref)).hexdigest()
        results[name]=result
    tag,_=case("find","find-original",alt,"bamadapterfind",["threads=1","clip=0"],["--threads","1"])
    cut,_=case("clip","clip-original",tag/"reads.bam","bamadapterclip",[])
    inline,_=case("find-clip","find-original",alt,"bamadapterfind",["threads=1","clip=1"],["--threads","1","--clip"])
    assert bam_hash(cut/"reads.bam")["reference_dictionary_and_records_sha256"]==bam_hash(inline/"reads.bam")["reference_dictionary_and_records_sha256"]
    reset,_=case("reset","reset-original",hg,"bamreset",["resetaux=0"])
    for label,original,pre,limit in [("hg",hg,reset/"reads.bam",None),("altai",cut/"reads.bam",cut/"reads.bam",2048)]:
        modified=root/(label+"-ranked.bam");ranked(original,modified,limit)
        restored,_=case(label+"-auxmerge","auxmerge-original",modified,"bam12auxmerge",
            ["rankstrip=1","ranksplit=0","zztoname=0","clipreinsert=1","sanity=1"],["--source-bam",pre],source=pre)
        observed=tables(restored/"reads.bam")
        if label=="hg":
            reference=tables(hg)
            assert len(observed)==len(reference)==2324 and all(x[:11]==y[:11] for x,y in zip(reference,observed))
            assert all(len(x)>11 for x in observed)
            results[label+"-auxmerge"]["original_mapped_core_fields_preserved"]=2324
        else:
            initial=tables(alt)[:limit];short=tables(cut/"reads.bam")[:limit]
            changes=sum(x[9:11]!=y[9:11] for x,y in zip(initial,short))
            assert len(initial)==len(observed)==limit and changes==160 and all(x[9:11]==y[9:11] for x,y in zip(initial,observed))
            results[label+"-auxmerge"].update(clipped_reads_in_subset=changes,restored_sequence_and_quality=limit)
    coord=root/"coordinate.bam"
    run(["samtools","sort","--no-PG","-o",coord,hg],root)
    for version in ["2.0.79","2.0.76"]:
        direct,_=case("markers-"+version,"mark-original",coord,"bammarkduplicates",["markthreads=1"],
                    ["--engine","bammarkduplicates","--threads","1"],version,True)
        assert sum(bool(int(x[1])&1024) for x in tables(direct/"reads.bam"))==34
    # The submitted HG00096 slice already contains original duplicate flags.
    # Clear that one bit to require each release to make the calls from the real alignments.
    clear=root/"cleared.bam"
    run(["samtools","view","--no-PG","--remove-flags","1024","-bo",clear,coord],root)
    assert not any(int(x[1])&1024 for x in tables(clear))
    def marked_keys(path):
        return {(r[0],r[1],r[2],r[3]) for r in tables(path) if int(r[1])&1024}
    known_marks=marked_keys(coord)
    assert len(known_marks)==34
    for version in ("2.0.79","2.0.76"):
        label="rediscover-"+version
        direct,wrapped=case(label,"mark-original",clear,"bammarkduplicates",
            ["markthreads=2","index=1","indexfilename=reads.bam.bai","rmdup=0"],
            ["--engine","bammarkduplicates","--threads","2","--index"],version,True)
        assert marked_keys(direct/"reads.bam")==known_marks
        results[label]["rediscovered_published_duplicate_flags"]=34
        for path in [direct/"reads.bam.bai", wrapped/"reads.bam.bai"]:
            assert path.read_bytes()[:4]==b"BAI\1"
        def sam(command,path,region=None):
            return subprocess.check_output(["samtools",command,path/"reads.bam",*([region] if region else [])])
        assert sam("idxstats",direct)==sam("idxstats",wrapped)
        hits={}
        for region in ["20:10000000-10050000","20:10000100-10000400","20:10024900-10025100","20:20000000-20000100"]:
            records=sam("view",direct,region)
            assert records==sam("view",wrapped,region)
            hits[region]=len(records.splitlines())
        assert hits["20:10000000-10050000"]==2324 and hits["20:20000000-20000100"]==0
        results[label]["original_bai_indexed_queries"]=hits
        results[label]["indexed_reference_statistics_match"]=True
    sort_opts=["threads=2","SO=coordinate","fixmate=1","adddupmarksupport=1","tmpfile=tmp"]
    sort,_=case("sort-mark","mark-original",hg,"bamsormadup",[*sort_opts,"M=metrics.txt"],
                ["--engine","bamsormadup","--threads","2"])
    chain=root/"direct-chain";chain.mkdir()
    run([direct_bins["2.0.79"]/"bamsormadup","level=0","verbose=0",*sort_opts,"M=sort-metrics.txt"],chain,hg,chain/"sorted.bam")
    run([direct_bins["2.0.79"]/"bamstreamingmarkduplicates","level=0","verbose=0","M=metrics.txt","tmpfile=stream"],chain,chain/"sorted.bam",chain/"reads.bam")
    pack=cli("chain","mark-original",["--bam",hg,"--level","0","--engine","study-stream","--threads","2"])
    check("chain",chain,pack)
    assert bam_hash(chain/"sorted.bam")==bam_hash(pack/"sorted.bam")
    assert len(tables(pack/"reads.bam"))==2324
    results["chain"]["intermediate"]=bam_hash(pack/"sorted.bam")
    cases=[("absent","find-original",["--bam",root/"missing.bam"],3),("unranked","auxmerge-original",["--bam",hg,"--source-bam",hg],2),
           ("unsupported-edition-mode","mark-original",["--bam",hg,"--engine","study-stream"],2),
           ("missing-executable","clip-original",["--bam",hg],3)]
    for name,op,flags,code in cases:
        cli(name,op,flags,version="2.0.76" if name=="unsupported-edition-mode" else "2.0.79",code=code,
            bins=root/"missing" if name=="missing-executable" else None)
    cli("wrong-version","mark-original",["--bam",coord],"2.0.76",3,bins=pkg_bins["2.0.79"])
    corrupt=root/"damaged.bam";corrupt.write_bytes(hg.read_bytes()[:1400])
    cli("truncated-bam","find-original",["--bam",corrupt],code=2)
    out=dict(jar_sha256=digest(jar),qualifier_sha256=digest(Path(__file__)),status="PASS",scientific=results,diagnostics=errors,
        comparison="Exact decompressed BAM reference dictionary and every alignment byte compared; all input @PG CL and output flags, sequence, qualities, CIGAR and typed auxiliary fields retained. For output header comparison only tested biobambam2 @PG.CL text with private paths is normalized. Original metric rows compare after ignoring # command-line comments.",
        source_scope="Public human Altai library and 1000 Genomes HG00096 data. The 2,048-read reconstruction uses the measured unaligned library; HG00096 supplies genuine aligned coordinates, with numerical rank prefixes and deliberately omitted aux tags added as a test of recovery. Separate P056 target mouse and P082 human paper evidence have their own scope.")
    (root/"ORIGINAL-QUALIFICATION.json").write_text(json.dumps(out,indent=2)+"\n")
    print("PASS",len(results),"original comparisons,",len(errors),"failure controls")
if __name__=="__main__":main()
