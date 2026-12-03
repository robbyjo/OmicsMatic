"""Repeat or audit the two chromosome 19 SyRI 1.6.3 comparisons on Linux."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import subprocess


def run(args, cwd, expected=0, **kwargs):
    p=subprocess.run([str(a) for a in args],cwd=cwd,**kwargs)
    if p.returncode!=expected: raise RuntimeError(f"{args[0]} returned {p.returncode}, expected {expected}")
    return p.returncode


def direct(label, root, runtime, threads):
    work=root/(label+"-direct")
    work.mkdir()
    bins=runtime/"bin"
    env=dict(os.environ,PATH=str(bins)+os.pathsep+os.environ["PATH"],OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    ref,query=[root/(label+"-"+s+".fa") for s in ("ref","query")]
    with (work/"minimap.log").open("wb") as log, subprocess.Popen(
            [bins/"minimap2","-t",str(threads),"-a","--eqx","-x","asm5","--cs","-r2k",ref,query],
            stdout=subprocess.PIPE,stderr=log,cwd=work,env=env) as aligner:
        try:
            run([bins/"samtools","sort","-@",threads,"-o","alignment.bam","-"],work,env=env,stdin=aligner.stdout)
        finally:
            aligner.stdout.close()
        if aligner.wait()!=0: raise RuntimeError("Direct minimap2 failed")
    run([bins/"samtools","index","alignment.bam"],work,env=env)
    run([bins/"syri","-c","alignment.bam","-r",ref,"-q",query,"-F","B","--cigar","--seed",1],work,env=env)


def digest(path,vcf=False):
    h=hashlib.sha256()
    with path.open("rb") as f:
        if vcf:
            for line in f:
                if not line.startswith(b"##fileDate="): h.update(line)
        else:
            for piece in iter(lambda:f.read(4<<20),b""): h.update(piece)
    return h.hexdigest()


def multichromosome_control(root, jar, runtime):
    """Two random contigs with a prespecified inversion and interchromosomal transfer."""
    rng=random.Random(752901)
    a,b=("".join(rng.choices("ACGT",k=800000)) for _ in range(2))
    inverted=a[100000:160000].translate(str.maketrans("ACGT","TGCA"))[::-1]
    qry_a=a[:100000]+inverted+a[160000:450000]+a[515000:]
    qry_b=b[:400000]+a[450000:515000]+b[400000:]
    for label,seqs in (("ref",(a,b)),("query",(qry_a,qry_b))):
        with (root/f"truth-{label}.fa").open("w",newline="\n") as f:
            for contig,seq in zip(("chrA","chrB"),seqs):
                f.write(">"+contig+"\n")
                for i in range(0,len(seq),80): f.write(seq[i:i+80]+"\n")
    direct("truth",root,runtime,2)
    output=root/"truth-package"
    run(["java","-jar",jar,"syri","--method","call","--home",runtime,"--threads",2,"--out",output,
         "--reference",root/"truth-ref.fa","--query",root/"truth-query.fa"],root)
    assert digest(root/"truth-direct/syri.out")==digest(output/"results/syri.out")
    mapped_counts=Counter()
    with (output/"results/syri.out").open() as f:
        for row in csv.reader(f,delimiter="\t"): mapped_counts[row[10]]+=1
    # Minimap2 can bridge or omit true blocks here. Exercise the caller separately
    # with exact-match blocks whose sequence and strand are checked against both FASTAs.
    blocks=[("chrA",0,"chrA",0,100000,False),("chrA",100000,"chrA",100000,60000,True),
            ("chrA",160000,"chrA",160000,290000,False),("chrA",450000,"chrB",400000,65000,False),
            ("chrA",515000,"chrA",450000,285000,False),("chrB",0,"chrB",0,400000,False),
            ("chrB",400000,"chrB",465000,400000,False)]
    sam=root/"truth-blocks.sam";refs={"chrA":a,"chrB":b};queries={"chrA":qry_a,"chrB":qry_b}
    with sam.open("w") as f:
        f.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrA\tLN:800000\n@SQ\tSN:chrB\tLN:800000\n")
        for r,r0,q,q0,length,reverse in blocks:
            bases=queries[q][q0:q0+length]
            if reverse: bases=bases.translate(str.maketrans("ACGT","TGCA"))[::-1]
            assert bases==refs[r][r0:r0+length]
            left,right=q0,len(queries[q])-q0-length
            if reverse:left,right=right,left
            cigar=(f"{left}H" if left else "")+f"{length}="+(f"{right}H" if right else "")
            flag=(0 if q0==0 else 2048)+(16 if reverse else 0)
            f.write(f"{q}\t{flag}\t{r}\t{r0+1}\t60\t{cigar}\t*\t0\t0\t{bases}\t*\n")
    known=root/"truth-prealigned"
    run(["java","-jar",jar,"syri","--method","call","--home",runtime,"--threads",2,"--out",known,
         "--reference",root/"truth-ref.fa","--query",root/"truth-query.fa","--alignment",sam],root)
    events={}
    with (known/"results/syri.out").open() as f:
        for row in csv.reader(f,delimiter="\t"):
            if row[10] not in ("INV","TRANS"):continue
            key=row[10]
            s,e=sorted((int(row[1]),int(row[2])))
            q0,q1=sorted((int(row[6]),int(row[7])))
            rs,re,chrom,qs,qe=(100001,160000,"chrA",100001,160000) if key=="INV" else (450001,515000,"chrB",400001,465000)
            if row[0]=="chrA" and row[5]==chrom and max(abs(s-rs),abs(e-re),abs(q0-qs),abs(q1-qe))<=10:
                events[key]=dict(reference=[row[0],s,e],query=[row[5],q0,q1])
    assert set(events)=={"INV","TRANS"}, events
    assert "No inverted alignment blocks reached SyRI" in (output/"WARNINGS.md").read_text()
    return dict(exact_block_input_events=events,max_breakpoint_tolerance_bp=10,direct_table_equal=True,
                mapper_input_events={k:mapped_counts[k] for k in ("INV","TRANS")})


def audit(root, jar, runtime, existing):
    fasta_hashes={
        "mouse-ref.fa":"2ab298864fb063a7b1853ee3c69b10ca9b8cd33347f8d02f53b52ec394a7dd94",
        "mouse-query.fa":"d67843a123a1a53f9f32c9c378125a090accff091cb8cc390bfdb445436ace6b",
        "grape-ref.fa":"89767378e381b3f8b1af9f2f74407d0fff75c1e7cd197acfe454aeac454e688d",
        "grape-query.fa":"3202083c40b13c1e4fbb1e9169e56909bf68c5ed5cd0be520bc33d644181bf97",
    }
    for name, expected in fasta_hashes.items():
        if digest(root/name)!=expected: raise ValueError("Reference FASTA differs: "+name)
    caller=["java","-jar",jar,"syri"]
    def call(label,out,alignment=None):
        args=caller+["--method","call","--home",runtime,"--threads",3,"--reference",root/(label+"-ref.fa"),
                     "--query",root/(label+"-query.fa"),"--out",root/out]
        if alignment:args+=["--alignment",alignment]
        run(args,root)
    if not existing:
        for label in ("grape","mouse"): direct(label,root,runtime,3)
        call("grape","grape-final")
        call("mouse","mouse-final",root/"mouse-direct/alignment.bam")
        sam=root/"grape-direct/alignment.sam"
        run([runtime/"bin/samtools","view","-h",root/"grape-direct/alignment.bam","-o",sam],root)
        call("grape","grape-sam",sam)
    original={}
    for key,label,folder in (("grape","grape","grape-final"),("grape-sam","grape","grape-sam"),("mouse","mouse","mouse-final")):
        d=root/(label+"-direct")
        output=root/folder/"results"
        matched={}
        for name,tag in (("syri.out","table_equal"),("syri.vcf","vcf_records_equal"),("syri.summary","summary_equal")):
            h=digest(d/name,name.endswith("vcf"))
            assert h==digest(output/name,name.endswith("vcf")), f"{key}: {name} differs"
            matched[tag]=True
            matched[name+"_sha256"]=h
        with (output/"syri.out").open() as stream: tally=Counter(row[10] for row in csv.reader(stream,delimiter="\t"))
        matched.update(rows=sum(tally.values()),variant_types=dict(tally))
        original[key]=matched

    filtered=root/"mouse-filter"
    run(caller+["--method","inversions","--calls",root/"mouse-final/results/syri.out","--l1-bed",root/"mouse-L1.bed","--out",filtered],root)
    with (filtered/"results/inversions.tsv").open() as f: audit_rows=list(csv.DictReader(f,delimiter="\t"))
    raw=[]
    with (root/"mouse-direct/syri.out").open() as f:
        for row in csv.reader(f,delimiter="\t"):
            if row[10]=="INV": raw.append((row[0],int(row[1])-1,int(row[2]),row[8]))
    assert len(raw)==len(audit_rows) and raw
    all_bed=root/"all-inversions.bed"
    with all_bed.open("w") as out:
        for chrom,start,end,ident in raw:out.write(f"{chrom}\t{start}\t{end}\t{ident}\n")
    coverage=subprocess.check_output(["bedtools","coverage","-a",str(all_bed),"-b",str(root/"mouse-L1.bed")],cwd=root,text=True).splitlines()
    matched_bed=[]; retained=set(); reason_counts=Counter()
    assert len(coverage)==len(raw)
    for original_row,a,line in zip(raw,audit_rows,coverage):
        c,start,end,ident=original_row;v=line.split("\t");covered=int(v[-3]);length=end-start
        assert (v[0],int(v[1]),int(v[2]),v[3])==original_row
        assert (a["reference"],int(a["start0"]),int(a["end0"]),a["id"])==original_row
        assert covered==int(a["l1_covered_bp"]) and length==int(a["length_bp"])
        reasons=[]
        if length<=1000:reasons.append("length")
        if 100*covered>=95*length:reasons.append("L1")
        decision=",".join(reasons) or "keep"
        assert decision==a["decision"]
        reason_counts[decision]+=1
        if not reasons:
            matched_bed.append("\t".join(v[:4]))
            retained.add((start+1,end))
    assert matched_bed==(filtered/"results/retained.bed").read_text().splitlines()
    with (root/"mouse-ST19.tsv").open() as f: reported=list(csv.DictReader(f,delimiter="\t"))
    assert len(reported)==133 and len({tuple(v.values()) for v in reported})==133
    named=[(int(v["start_as_reported"]),int(v["end_as_reported"])) for v in reported if v["chromosome"]=="chr19"]
    assert len(named)==4
    concordance=[]
    for start,end in named:
        overlap=[]
        raw_overlaps=[]
        for c,s0,e,ident in raw:
            common=max(0,min(e,end)-max(s0+1,start)+1)
            if common:
                raw_overlaps.append(dict(id=ident,start=s0+1,end=e,retained=(s0+1,e) in retained,
                    fraction_of_call=common/(e-s0),fraction_of_reported=common/(end-start+1)))
        for s,e in sorted(retained):
            common=max(0,min(e,end)-max(s,start)+1)
            if min(common/(e-s+1),common/(end-start+1))>=.95:overlap.append([s,e])
        concordance.append(dict(start=start,end=end,exact_as_printed=(start,end) in retained,
                                matches_if_reported_start_is_bed=(start+1,end) in retained,reciprocal_95_percent=overlap,
                                overlapping_raw_calls=raw_overlaps))
    controls={}
    for label,code in (("missing",3),("invalid_alignment",2)):
        out=root/("check-"+label)
        args=caller+["--method","call","--home",root/"absent" if label=="missing" else runtime,"--out",out]
        if label=="invalid_alignment":
            bad=root/"invalid.bam";bad.write_bytes(b"invalid BAM\n")
            args+=["--reference",root/"grape-ref.fa","--query",root/"grape-query.fa","--alignment",bad]
        controls[label]=run(args,root,code)
        assert (out/"WARNINGS.md").is_file() and not (out/"results").exists()
    truth=multichromosome_control(root,jar,runtime)
    result=dict(original=original,controls=controls,synthetic_multichromosome=truth,mouse_filter=dict(bedtools_exact=True,raw_inversions=len(raw),
                decisions=dict(reason_counts),repeat_intervals=len((root/"mouse-L1.bed").read_text().splitlines())),
                mouse_table=dict(deposited_genomewide_rows=len(reported),deposited_chr19_rows=len(named),
                                 reported_text_count=131,coordinate_comparison=concordance))
    (root/"comparison.json").write_text(json.dumps(result,indent=2)+"\n")
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("root","jar","runtime"): p.add_argument(name,type=Path)
    p.add_argument("--existing-calls",action="store_true",help="Audit completed direct and packaged calls in root.")
    a=p.parse_args()
    print(json.dumps(audit(a.root.resolve(),a.jar.resolve(),a.runtime.resolve(),a.existing_calls),indent=2))
