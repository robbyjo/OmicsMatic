"""Replay native read/reference transformations and original index/alignment on the release JAR."""
import collections, concurrent.futures, hashlib, json, os, subprocess, sys
from pathlib import Path
from original_direct import ENV,PREFIX,REFS,READS,PROFILES,flags
from original_install import sha

def sam(path):
    if path.suffix==".bam":
        proc=subprocess.Popen([str(PREFIX/"samtools"),"view","-h",str(path)],stdout=subprocess.PIPE,text=True,env=ENV)
        stream=proc.stdout
    else:
        proc=None;stream=path.open()
    headers=[];rows=collections.Counter();phase=hashlib.sha256()
    with stream:
        for line in stream:
            if line.startswith("@"):
                if not line.startswith("@PG\t"):headers.append(line.rstrip())
                continue
            parts=line.rstrip("\n").split("\t")
            norm="\t".join(parts[:11]+sorted(parts[11:]))+"\n"
            digest=hashlib.sha256(norm.encode()).digest()
            rows[digest]+=1;phase.update(digest)
    if proc: assert proc.wait()==0
    return sorted(headers),rows,phase.hexdigest()
def main(work,jar,tag):
    base=work/tag;base.mkdir()
    def cli(name,op,flags):
        out=base/name
        with (base/(name+".log")).open("w") as log:
            p=subprocess.run(["java","-Xmx2g","-jar",str(jar),"bwa-meth",op,*map(str,flags),"--out",str(out)],stdout=log,stderr=subprocess.STDOUT,env=ENV)
        assert p.returncode==0,(name,op,out)
        return out
    def index(item):
        ref,path=item;s=work/path;original=work/"direct"/(ref+"-index")
        native=cli("prepare-"+ref,"prepare-reference",["--reference",s])
        converted="reference.fa.bwameth.c2t"
        result={"native_converted_reference_bytes":(native/converted).stat().st_size}
        assert sha(native/converted)==sha(original/converted)
        indexed=cli("index-"+ref,"index",["--reference",s,"--bwameth",PREFIX/"bwameth.py"])
        files=["reference.fa",converted]+[converted+"."+tag for tag in ("amb","ann","bwt","pac","sa")]
        assert all(sha(indexed/f)==sha(original/f) for f in files)
        result["unchanged_original_index_files"]=files
        return ref,result
    def convert(item):
        name,inputs=item
        opts=["--read1",work/inputs[0]]
        if len(inputs)==2:opts+=["--read2",work/inputs[1]]
        if name.endswith("interleaved"):opts+=["--interleaved","true"]
        out=cli("convert-"+name,"convert-reads",opts)
        source=work/"direct"/("c2t-"+name)/"converted.fastq"
        assert sha(source)==sha(out/"converted.fastq"),name
        return name,{"bytes":source.stat().st_size,"converted_fastq_sha256":sha(source)}
    final_warnings=tag.startswith("release-")
    def align(item):
        name,(ref,read,opts,threads)=item
        args=["--bwameth",PREFIX/"bwameth.py","--index",base/("index-"+ref),"--read1",work/READS[read][0],"--threads",threads,"--sort-bam","true"]
        if len(READS[read])==2:args.extend(["--read2",work/READS[read][1]])
        for i,flag in enumerate(opts):
            if flag=="-p":args+=["--interleaved","true"]
            if flag in ("--read-group","--set-as-failed"):args.extend([flag,opts[i+1]])
        out=cli("align-"+name,"align",args);direct=work/"direct"/name
        result={}
        for product in ("alignment.sam","alignment.bam"):
            ha,ra,da=sam(direct/product);hb,rb,db=sam(out/product)
            assert ha==hb,(name,product,"header",ha,hb)
            assert ra==rb,(name,product,"alignment fields/tags",len(ra-rb),len(rb-ra))
            result[product]={"records":sum(ra.values()),"fields_and_optional_tags":"identical","scientific_headers":"identical","same_row_order":da==db}
        if final_warnings:
            expected=0
            with (direct/"alignment.sam").open() as samfile:
                for line in samfile:
                    if not line.startswith("@") and (int(line.split("\t",2)[1]) & 20)==20:expected+=1
            warning=(out/"WARNINGS.md").read_text() if (out/"WARNINGS.md").is_file() else ""
            emitted=f"emitted {expected} unmapped alignments with the reverse flag"
            assert (emitted in warning)==bool(expected),(name,expected,warning)
            result["unmapped_reverse_records_and_warning_checked"]=expected
        result["scientific_flags"]=flags(out/"alignment.sam")
        return name,result
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        idx_futures=[pool.submit(index,item) for item in REFS.items()]
        cv_futures=[pool.submit(convert,item) for item in READS.items()]
        conversions=dict(f.result() for f in cv_futures);indexed=dict(f.result() for f in idx_futures)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:aln=dict(pool.map(align,PROFILES.items()))
    report={"status":"PASS","jar_sha256":sha(jar),"historical_runtime":"0.2.2/0.7.17-r1188/1.11","index":indexed,"read_conversion":conversions,"alignments":aln,
            "scope":"All references and six index sidecars and converted FASTQ bytes checked in full. All SAM and coordinate-sorted BAM records compared as complete field/tag multisets; @PG command lines contain run-specific paths and are omitted from header equality."}
    (work/"ORIGINAL-COMPARISON.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve(),sys.argv[3])
